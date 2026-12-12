"""Summarise the simulation's scores across cohorts, depths and arms.

    uv run --no-project python summarise_sim.py <sim dir> > summary.md

Reads runs/<cohort>/<depth>/<arm>/score.*.tsv. Arms: base (genome-wide F, today's caller), az (the
per-site coefficient), truth (the true per-site coefficient: 0.99 autozygous, 0 elsewhere).
"""

import os
import sys
from collections import defaultdict

ARMS = ["base", "az", "truth"]


def group_of(sample):
    return sample.split("_")[0]


def read_genotypes(path):
    rows = []
    with open(path) as fh:
        next(fh)
        for line in fh:
            s, cl, t, c, n = line.rstrip("\n").split("\t")
            rows.append((s, cl, t, c, int(n)))
    return rows


def tally(rows):
    """Per (group, class): true hets, found; homozygotes (truth hom-alt or hom-ref at a truth record,
    or no record) called het; truth hom-alt called hom-alt."""
    t = defaultdict(lambda: defaultdict(int))
    for s, cl, truth, call, n in rows:
        for key in ((group_of(s), cl), ("all", cl)):
            d = t[key]
            if truth == "het":
                d["true_het"] += n
                if call == "het":
                    d["het_found"] += n
            elif truth in ("homref", "homalt", "none"):
                if call == "het":
                    d["false_het"] += n
                if truth == "homalt":
                    d["true_homalt"] += n
                    if call == "homalt":
                        d["homalt_found"] += n
    return t


def main():
    sim = sys.argv[1]
    runs = os.path.join(sim, "runs")
    print("## Genotypes\n")
    print("| cohort | depth | group | class | true hets | found: base / az / truth | false hets: base / az / truth | true hom-alt | found: base / az / truth |")
    print("|---|---|---|---|---|---|---|---|---|")
    window_rows, sample_rows = [], []
    for cohort in sorted(os.listdir(runs)):
        for depth in ["3x", "10x", "30x"]:
            d = os.path.join(runs, cohort, depth)
            tallies = {}
            for arm in ARMS:
                p = os.path.join(d, arm, "score.genotypes.tsv")
                if os.path.exists(p):
                    tallies[arm] = tally(read_genotypes(p))
            if not tallies:
                continue
            keys = sorted(set().union(*[set(t) for t in tallies.values()]))
            for key in keys:
                g, cl = key
                ref = tallies.get("base", next(iter(tallies.values())))[key]
                def col(name):
                    return " / ".join(str(tallies[a][key][name]) if a in tallies else "-" for a in ARMS)
                print(f"| {cohort} | {depth} | {g} | {cl} | {ref['true_het']} | {col('het_found')} | "
                      f"{col('false_het')} | {ref['true_homalt']} | {col('homalt_found')} |")
            # windows
            w = os.path.join(d, "az", "score.windows.tsv")
            smp = os.path.join(d, "az", "score.samples.tsv")
            gw = {}
            if os.path.exists(smp):
                with open(smp) as fh:
                    next(fh)
                    for line in fh:
                        f = line.rstrip("\n").split("\t")
                        gw[f[0]] = float(f[2])
                        sample_rows.append((cohort, depth, *f))
            if os.path.exists(w):
                acc = defaultdict(lambda: [0, 0.0, 0, 0.0, 0])
                with open(w) as fh:
                    next(fh)
                    for line in fh:
                        s, c, pos, cl, tf, f = line.rstrip("\n").split("\t")
                        tf, f = float(tf), float(f)
                        for key in ((group_of(s), cl), ("all", cl)):
                            a = acc[key]
                            a[0] += 1
                            a[1] += abs(f - tf)
                            a[2] += (f > 0.5) == (tf > 0.5)
                            a[3] += abs(gw.get(s, 0.0) - tf)
                            a[4] += (gw.get(s, 0.0) > 0.5) == (tf > 0.5)
                for (g, cl), a in sorted(acc.items()):
                    n = a[0]
                    window_rows.append((cohort, depth, g, cl, n, a[1] / n, a[2] / n, a[3] / n, a[4] / n))
    print("\n## Coefficient every 10 kb against the truth (0.99 autozygous, 0 elsewhere)\n")
    print("| cohort | depth | group | class | positions | mean abs error, per-site / genome-wide | right side of 0.5, per-site / genome-wide |")
    print("|---|---|---|---|---|---|---|")
    for c, dp, g, cl, n, e, r, ge, gr in window_rows:
        print(f"| {c} | {dp} | {g} | {cl} | {n} | {e:.3f} / {ge:.3f} | {r:.3f} / {gr:.3f} |")
    print("\n## Per sample\n")
    print("| cohort | depth | sample | true F | genome-wide F | autozygous share | F_naz | sites | segments |")
    print("|---|---|---|---|---|---|---|---|---|")
    for row in sample_rows:
        print("| " + " | ".join(row) + " |")


if __name__ == "__main__":
    main()
