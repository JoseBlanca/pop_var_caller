"""The whole grid, before and after a change: SNP genotypes wrong / true variants left uncalled
without reads, per cohort, for gap_run.sh's `base` and `prod` runs and the grid's Beagle and
STITCH, plus each run's time and peak memory from its log.

usage: gap_grid.py ROOT   (ROOT/gap/runs/<cohort>/{base,prod}/, ROOT/cohort/<cohort>/score2.*.tsv)
"""
import os
import re
import sys

sys.path.insert(0, os.path.dirname(__file__))
from gap_summary import summary  # noqa: E402

root = sys.argv[1]
order = ["out", "self50", "self90", "lines", "lines_hyb", "f2"]
depths = ["1x", "2x", "5x", "15x"]


def cell(path):
    if not os.path.exists(path):
        return "—"
    b = summary(path)
    return f"{b['w_with'] + b['w_without']:,} / {b['u_wo']:,}"


def cost(log):
    if not os.path.exists(log):
        return None, None, None
    text = open(log).read()
    m = re.search(r"finished: exit status 0, after (?:(\d+)m)?(\d+)s, peak memory (\d+) MiB", text)
    total = int(m.group(1) or 0) * 60 + int(m.group(2)) if m else None
    refine = sum(float(x) for x in re.findall(r"refinement window: .*?, ([\d.]+) s\n", text))
    return total, refine, int(m.group(3)) if m else None


print("| cohort | main | branch | Beagle | STITCH | refinement s, main → branch | run s | peak MiB |")
print("|---|---|---|---|---|---|---|---|")
for pop in order:
    for d in depths:
        c = f"{pop}_{d}"
        runs = os.path.join(root, "gap", "runs", c)
        co = os.path.join(root, "cohort", c)
        tb, rb, mb = cost(os.path.join(runs, "base", "run.log"))
        tp, rp, mp = cost(os.path.join(runs, "prod", "run.log"))
        print(f"| {c} | {cell(os.path.join(runs, 'base', 'score.tsv'))} | {cell(os.path.join(runs, 'prod', 'score.tsv'))} "
              f"| {cell(os.path.join(co, 'score2.beagle_phased.tsv'))} | {cell(os.path.join(co, 'score2.stitch_calls.tsv'))} "
              f"| {rb if rb is None else round(rb)} → {rp if rp is None else round(rp)} | {tb} → {tp} | {mb} → {mp} |")
