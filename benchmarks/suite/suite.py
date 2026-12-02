"""The benchmark suite, run inside the dev container. Start it with run_suite.sh, not directly.

run_suite.sh, on the host, records the machine and the host's load, then calls this inside the
container. This builds pvc, runs every selected benchmark's steps in order (skipping finished
ones), and writes the results table and the summary for the current pvc commit.
"""

import argparse
import os
import subprocess
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

from bench import BENCHMARKS  # noqa: E402
from lib.context import Context  # noqa: E402
from lib.results import build_table, write_summary  # noqa: E402
from lib.steps import Runner, SkipStep, StopRequested, SuiteError  # noqa: E402
from lib.measure import CommandFailed  # noqa: E402


def parse_args():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--only", help="comma-separated benchmarks: " + ",".join(BENCHMARKS))
    p.add_argument("--depth", help="comma-separated depths, e.g. 10x,30x")
    p.add_argument("--caller", help="comma-separated callers: pvc,gatk,freebayes,hipstr")
    p.add_argument("--threads", type=int, default=6)
    p.add_argument("--slice", action="store_true", help="the small test configuration")
    p.add_argument("--rerun-competitors", action="store_true")
    p.add_argument("--rescore", action="store_true", help="redo every scoring step")
    p.add_argument("--score-only", action="store_true",
                   help="score the stored calls and run no caller: every pvc and competitor step "
                        "is passed over, done or not, and a scoring step whose calls are not on "
                        "disk is skipped; pvc is not built. With --pvc-commit, rescores an earlier "
                        "commit's stored calls")
    p.add_argument("--redo-step", action="append", help="redo this step (its name), any kind")
    p.add_argument("--external-config", help="configuration file of an external benchmark")
    p.add_argument("--tomato-crams", help="directory of tomato CRAMs (a machine profile sets it)")
    p.add_argument("--tomato-reference", help="SL4.0 FASTA (a machine profile sets it)")
    p.add_argument("--tomato-sizes", help="comma-separated sample counts for the speed benchmark")
    p.add_argument("--tomato-regions", help="BED of the tomato regions (a machine profile sets it)")
    p.add_argument("--giab-alignments",
                   help="local copies of GIAB's 300x alignments, a path with {sample} in it, read "
                        "instead of fetching from GIAB (a machine profile sets it)")
    p.add_argument("--giab-downsampled",
                   help="local whole-genome GIAB alignments already downsampled, a path with "
                        "{sample} and {depth} in it, for giab_genome (a machine profile sets it)")
    p.add_argument("--no-wait", action="store_true",
                   help="start timed steps even when the machine is busy (their times are marked)")
    p.add_argument("--quiet-cores", type=float, default=2.0)
    p.add_argument("--quiet-minutes", type=float, default=2.0)
    p.add_argument("--stop-at-epoch", type=float, default=None, help="set by run_suite.sh --stop-at")
    p.add_argument("--redo-busy", action="store_true",
                   help="rerun pvc and competitor steps whose times were taken on a busy machine")
    p.add_argument("--summary-only", action="store_true")
    p.add_argument("--mark-unfinished", metavar="NAME",
                   help="record this failed or stopped step as done but not finished, with the "
                        "time it ran (lib/steps.py); needs --note; then rebuild the summary")
    p.add_argument("--note", help="why the step did not finish, for --mark-unfinished")
    p.add_argument("--status", action="store_true")
    p.add_argument("--no-build", action="store_true")
    p.add_argument("--data-root", required=True)
    p.add_argument("--pvc-commit", required=True)
    p.add_argument("--pvc-eval", help="pvc_eval checkout, the second scorer (set by run_suite.sh)")
    p.add_argument("--pvc-eval-commit", help="its commit (set by run_suite.sh)")
    p.add_argument("--machine", required=True)
    return p.parse_args()


def selected_benchmarks(ctx):
    names = list(BENCHMARKS)
    if ctx.only:
        unknown = ctx.only - set(names)
        if unknown:
            sys.exit(f"unknown benchmark(s): {', '.join(sorted(unknown))}; known: {', '.join(names)}")
        names = [n for n in names if n in ctx.only]
    else:
        names = [n for n in names if getattr(BENCHMARKS[n], "IN_FULL_RUN", True)]
    return names


def build_pvc(ctx):
    ctx.log("building pvc (release)")
    # The stuttering benchmark's simulator and typing check are examples of this crate. They need
    # the bench-fixtures feature (the simulator's random draws live behind it), which pvc must not
    # get, so they build in a call of their own, before pvc: pvc is linked last, from the library
    # without the feature.
    examples = ["ng_str_stutter_benchmark", "ng_typed_region_dump"]
    cmd = ["cargo", "build", "--release", "--quiet", "--features", "bench-fixtures"]
    for e in examples:
        cmd += ["--example", e]
    for c in (cmd, ["cargo", "build", "--release", "--quiet", "--bin", "pvc"]):
        out = subprocess.run(c, cwd=ctx.project_dir, capture_output=True, text=True)
        if out.returncode != 0:
            sys.exit("pvc did not build:\n" + out.stderr[-4000:])


def _steps(ctx, name):
    try:
        return BENCHMARKS[name].steps(ctx)
    except SuiteError:
        raise
    except FileNotFoundError as err:
        raise SuiteError(f"{name}: {err}")


def _scorable(runner, step):
    """With --score-only: whether to run `step`. Never a caller (pvc or competitor); a scoring step
    only when the calls it scores are on disk, so a call set never made is passed over, not failed."""
    if step.kind in ("pvc", "competitor"):
        return False
    if step.kind == "score":
        calls = runner.fingerprint(step).get("calls")
        if isinstance(calls, dict) and calls.get("missing"):
            runner.ctx.log(f"no calls on disk, not scored: {step.name}")
            return False
    return True


def status(ctx, names):
    runner = Runner(ctx)
    for name in names:
        steps = [s for s in BENCHMARKS[name].steps(ctx) if ctx.selected(s)]
        done = [s for s in steps if runner.is_done(s)]
        seconds = sum((runner.load_done(s).get("measurement") or {}).get("wall_s", 0) for s in done)
        print(f"{name:20s} {len(done):4d} of {len(steps):4d} steps done "
              f"({seconds / 3600:.1f} h of measured work so far)")
        for s in steps:
            if not runner.is_done(s):
                print(f"    next: {s.name}")
                break


def main():
    args = parse_args()
    ctx = Context(args)
    names = selected_benchmarks(ctx)
    if args.status:
        status(ctx, names)
        return 0
    code = 0
    if args.mark_unfinished:
        if not args.note:
            sys.exit("--mark-unfinished needs --note: why the step did not finish")
        found = [s for name in names for s in _steps(ctx, name) if s.name == args.mark_unfinished]
        if not found:
            sys.exit(f"no step named {args.mark_unfinished} in {', '.join(names)}")
        try:
            Runner(ctx).mark_unfinished(found[0], args.note)
        except SuiteError as err:
            sys.exit(f"error: {err}")
    elif not args.summary_only:
        if not (args.no_build or args.score_only):
            build_pvc(ctx)
        runner = Runner(ctx)
        failures = []
        skipped = []
        try:
            # A failed step is logged and the run goes on, so one broken step does not cost the
            # rest of a night's quiet hours; steps that need its output fail in turn and are
            # listed too. Everything finished is kept, and the failed steps rerun next time.
            for name in names:
                ctx.log(f"== {name}")
                try:
                    steps = _steps(ctx, name)
                except SuiteError as err:
                    ctx.log(f"error: {err}")
                    failures.append((name, str(err)))
                    continue
                for step in steps:
                    if not ctx.selected(step):
                        continue
                    if ctx.score_only and not _scorable(runner, step):
                        continue
                    try:
                        runner.run(step)
                    except SkipStep as why:
                        ctx.log(f"skipped: {step.name}: {why}")
                        skipped.append((step.name, str(why)))
                    except (SuiteError, CommandFailed, FileNotFoundError) as err:
                        ctx.log(f"error: {step.name}: {err}")
                        failures.append((step.name, str(err)))
            if skipped:
                reasons = sorted({why for _, why in skipped})
                ctx.log(f"{len(skipped)} step(s) skipped, this machine cannot run them: "
                        + "; ".join(reasons))
            if failures:
                ctx.log(f"{len(failures)} step(s) failed; they rerun next time:")
                for name, why in failures:
                    ctx.log(f"    {name}: {why[:300]}")
                code = 2
        except StopRequested as why:
            ctx.log(f"{why}; run the same command to resume")
            code = 3
        except (SuiteError, CommandFailed) as err:
            ctx.log(f"error: {err}")
            code = 2
        except Exception:
            import traceback
            ctx.log("error:\n" + traceback.format_exc())
            code = 2
        except KeyboardInterrupt:
            ctx.log("interrupted; the step that was running will be redone next time")
            code = 130
        ctx.log(f"{runner.done_count} steps run, {runner.skipped_count} already done")
    rows = build_table(ctx)
    latest = os.path.join(ctx.results_root, "latest")
    if os.path.islink(latest):
        os.remove(latest)
    if not os.path.exists(latest):
        os.symlink(os.path.relpath(ctx.pvc_root(), ctx.results_root), latest)
    path = write_summary(ctx, rows, BENCHMARKS)
    ctx.log(f"{len(rows)} rows in {os.path.join(ctx.pvc_root(), 'results.tsv')}; summary {path}")
    return code


if __name__ == "__main__":
    sys.exit(main())
