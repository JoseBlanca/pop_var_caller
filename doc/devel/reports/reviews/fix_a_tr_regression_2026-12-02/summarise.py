import csv, glob, os
rows = {}
for p in glob.glob("rescore/*/*/*/genotype.tsv"):
    _, arm, depth, mode, _ = p.split("/")
    for r in csv.DictReader(open(p), delimiter="\t"):
        if r["period_class"] == "flagged_truth_error":
            continue
        rows[(arm, depth, r["period_class"], mode)] = (int(r["genotype_right"]), int(r["tracts_both_call"]) - int(r["not_comparable"]))
arms = ["pvc_d589b239", "pvc_9486bc6f", "gatk", "deepvariant", "freebayes", "hipstr"]
for cls in ("homopolymer", "period2plus"):
    print(f"\n{cls}: right/compared, tract-only -> covering")
    print("depth\t" + "\t".join(arms))
    for d in ("5x", "10x", "30x", "50x"):
        cells = []
        for a in arms:
            t = rows.get((a, d, cls, "tract")); c = rows.get((a, d, cls, "covering"))
            cells.append(f"{t[0]}/{t[1]} -> {c[0]}/{c[1]}" if t and c else "-")
        print(d + "\t" + "\t".join(cells))
