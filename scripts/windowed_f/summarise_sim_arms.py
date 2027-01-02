"""The simulation's genotypes and states under four arms, per cohort, depth, group and class.

    uv run --no-project python summarise_sim_arms.py <worktree tmp> <new tag> > table.md

Arms: base (genome-wide F, tmp/sim/runs/<c>/<d>/base), previous (the stray-read build of
2026-12-07, tmp/ab/sim_sm/<c>/<d>/az), new (tmp/<tag>/sim_<c>_<d>/az), truth (the true per-site
coefficient, tmp/sim/runs/<c>/<d>/truth). Genotype cells: true hets found, false hets, true
hom-alt found. State: share of 10 kb positions where the coefficient is on the truth's side of
0.5 (previous / new).
"""

import os
import sys
from collections import defaultdict

COHORTS = ["c10", "c50", "one_inbred_01", "one_hybrid_01", "one_outbred_01"]
DEPTHS = ["3x", "10x", "30x"]


def group_of(sample):
    return sample.split("_")[0]


def tally(path):
    t = defaultdict(lambda: defaultdict(int))
    if not os.path.exists(path):
        return None
    with open(path) as fh:
        next(fh)
        for line in fh:
            s, cl, truth, call, n = line.rstrip("\n").split("\t")
            n = int(n)
            d = t[(group_of(s), cl)]
            if truth == "het":
                d["true_het"] += n
                d["het_found"] += n * (call == "het")
            else:
                d["false_het"] += n * (call == "het")
                if truth == "homalt":
                    d["true_homalt"] += n
                    d["homalt_found"] += n * (call == "homalt")
    return t


def states(path):
    acc = defaultdict(lambda: [0, 0])
    if not os.path.exists(path):
        return None
    with open(path) as fh:
        next(fh)
        for line in fh:
            s, _c, _p, cl, tf, f = line.rstrip("\n").split("\t")
            a = acc[(group_of(s), cl)]
            a[0] += 1
            a[1] += (float(f) > 0.5) == (float(tf) > 0.5)
    return acc


def main():
    tmp, tag = sys.argv[1], sys.argv[2]
    print("| cohort | depth | group | class | true hets | found: base / previous / new / truth "
          "| false hets: base / previous / new / truth | true hom-alt | found: base / previous / new / truth "
          "| state right, previous / new |")
    print("|---|---|---|---|---|---|---|---|---|---|")
    for c in COHORTS:
        for d in DEPTHS:
            arms = {
                "base": tally(f"{tmp}/sim/runs/{c}/{d}/base/score.genotypes.tsv"),
                "previous": tally(f"{tmp}/ab/sim_sm/{c}/{d}/az/score.genotypes.tsv"),
                "new": tally(f"{tmp}/{tag}/sim_{c}_{d}/az/score.genotypes.tsv"),
                "truth": tally(f"{tmp}/sim/runs/{c}/{d}/truth/score.genotypes.tsv"),
            }
            st_prev = states(f"{tmp}/ab/sim_sm/{c}/{d}/az/score.windows.tsv")
            st_new = states(f"{tmp}/{tag}/sim_{c}_{d}/az/score.windows.tsv")
            if arms["new"] is None:
                continue
            for key in sorted(arms["new"]):
                def col(name):
                    return " / ".join(
                        str(arms[a][key][name]) if arms[a] is not None else "-"
                        for a in ("base", "previous", "new", "truth"))
                ref = arms["new"][key]

                def st(acc):
                    if acc is None or key not in acc:
                        return "-"
                    return f"{acc[key][1] / acc[key][0]:.3f}"
                print(f"| {c} | {d} | {key[0]} | {key[1]} | {ref['true_het']} | {col('het_found')} "
                      f"| {col('false_het')} | {ref['true_homalt']} | {col('homalt_found')} "
                      f"| {st(st_prev)} / {st(st_new)} |")


if __name__ == "__main__":
    main()
