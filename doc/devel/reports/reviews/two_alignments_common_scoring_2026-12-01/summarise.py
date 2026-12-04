"""The three scorers' tables for main, A, B and D at 5x-50x, from run_all.sh's outputs.

    uv run python summarise.py OUTDIR CASES.tsv

(a) the suite scorer's genotype tables: tracts right over the tract alone, and over the tract
    and 10 bases a side (`right_in_neighbourhood`);
(b) D's haplotype score over tract +-15: cases right + split, invented and missed haplotypes, by
    the case's first tract's period class (CASES.tsv is hg002_window_cases.py's);
(c) the atomised per-tract score over the same tracts the suite scorer counts (its verdicts
    table names them): length right, tract right, flank right, all right.
"""

import sys
from collections import Counter, defaultdict

O, CASES = sys.argv[1], sys.argv[2]
ARMS = ["main", "A", "B", "D"]
DEPTHS = ["5x", "10x", "30x", "50x"]
CLASSES = ["homopolymer", "period2plus"]


def rows(path):
    with open(path) as fh:
        head = next(fh).rstrip("\n").split("\t")
        for line in fh:
            yield dict(zip(head, line.rstrip("\n").split("\t")))


print("## (a) suite tract scorer: right over the tract alone / over the tract +-10")
print("depth\tclass\t" + "\t".join(ARMS))
for d in DEPTHS:
    for cls in CLASSES:
        cells = []
        for a in ARMS:
            r = next(x for x in rows(f"{O}/a_{a}_{d}.genotype.tsv") if x["period_class"] == cls)
            cells.append(f"{r['genotype_right']} / {r['right_in_neighbourhood']} (of {r['tracts_truth_calls']})")
        print(f"{d}\t{cls}\t" + "\t".join(cells))

kind = {r["case"]: r["shape"] for r in rows(CASES)}
print("\n## (b) haplotypes over tract +-15: right+split, invented, missed (cases)")
print("depth\tclass\t" + "\t".join(ARMS))
for d in DEPTHS:
    tot = {}
    for a in ARMS:
        t = defaultdict(Counter)
        for r in rows(f"{O}/b_{a}_{d}.score.tsv"):
            cls = "homopolymer" if kind[r["case"]].endswith("homopolymer") else "period2plus"
            for k in (cls, "all"):
                t[k]["cases"] += 1
                t[k]["rs"] += r["verdict"] in ("right", "split")
                t[k]["inv"] += int(r["invented"])
                t[k]["mis"] += int(r["missed"])
        tot[a] = t
    for cls in CLASSES + ["all"]:
        print(f"{d}\t{cls}\t" + "\t".join(
            f"{tot[a][cls]['rs']}, {tot[a][cls]['inv']}, {tot[a][cls]['mis']} (of {tot[a][cls]['cases']})" for a in ARMS))

print("\n## (c) atomised: length right / tract right / flank right / all right")
counted = {(r["contig"], r["start"], r["end"]): r["period_class"] for r in rows(f"{O}/a_main_30x.verdicts.tsv")}
print("depth\tclass\t" + "\t".join(ARMS))
for d in DEPTHS:
    tot = {}
    for a in ARMS:
        t = defaultdict(Counter)
        for r in rows(f"{O}/c_{a}_{d}.tracts.tsv"):
            cls = counted.get((r["contig"], r["start"], r["end"]))
            if cls not in CLASSES:
                continue
            t[cls]["n"] += 1
            for k in ("length_right", "tract_right", "flank_right", "all_right"):
                t[cls][k] += int(r[k])
            t[cls]["unbuildable"] += r["verdict"] == "truth_unbuildable"
        tot[a] = t
    for cls in CLASSES:
        print(f"{d}\t{cls}\t" + "\t".join(
            f"{tot[a][cls]['length_right']} / {tot[a][cls]['tract_right']} / {tot[a][cls]['flank_right']} / "
            f"{tot[a][cls]['all_right']} (of {tot[a][cls]['n']}, {tot[a][cls]['unbuildable']} truth too long)"
            for a in ARMS))
