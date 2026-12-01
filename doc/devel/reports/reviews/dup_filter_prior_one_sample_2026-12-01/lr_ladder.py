"""Prior-free view: how many calls of each verdict reach a PARALOG_LR threshold, and the chr7 cluster.

    uv run --with numpy python lr_ladder.py LABEL=CALLS.vcf.gz:CLASSIFIED.tsv ...
"""
import csv
import sys

import prior_model as pm

for arg in sys.argv[1:]:
    label, rest = arg.split("=", 1)
    calls, classified = rest.split(":")
    recs, _ = pm.read_records(calls)
    v = {}
    with open(classified) as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            v[(row["chrom"], int(row["pos"]))] = row["verdict"]
    print(f"# {label}: records with PARALOG_LR >= t, false_variant / wrong_genotype / true")
    for t in (0, 1, 2, 3, 4, 5):
        c = {"false_variant": 0, "wrong_genotype": 0, "true": 0}
        for r in recs:
            k = v.get((r[0], r[1]))
            if k and r[2] >= t:
                c[k] += 1
        print(f"{label}\tLR>={t}\t{c['false_variant']}\t{c['wrong_genotype']}\t{c['true']}")
    for r in recs:
        if r[0] == "chr7" and 97_900_000 <= r[1] <= 97_950_000:
            print(f"{label}\tchr7_window\t{r[1]}\tLR={r[2]}\tPOST={r[3]}\t{v.get((r[0], r[1]), '-')}")
