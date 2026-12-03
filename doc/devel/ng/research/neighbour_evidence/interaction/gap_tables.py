"""Breakdowns of one gap_join.py table: wrong and uncalled genotypes of each call set by depth,
truth class and allele frequency, and where pvc is wrong while another tool is right.

usage: gap_tables.py rows.tsv.gz [callset ...]   (default: on beagle stitch)
"""
import sys

import pandas as pd

rows = pd.read_csv(sys.argv[1], sep="\t")
sets = sys.argv[2:] or ["on", "beagle", "stitch"]
rows["dbin"] = pd.cut(rows.depth, [-1, 0, 1, 2, 4, 1000], labels=["0", "1", "2", "3-4", "5+"])
rows["tclass"] = rows.truth.map({0: "ref", 1: "het", 2: "alt"})
maf = rows.alt_freq.where(rows.alt_freq <= 0.5, 1 - rows.alt_freq)
rows["fbin"] = pd.cut(maf, [0, 0.02, 0.05, 0.1, 0.2, 0.5], labels=["<2%", "2-5%", "5-10%", "10-20%", "20-50%"])
for s in sets:
    rows[s + "_w"] = (rows[s] >= 0) & (rows[s] != rows.truth)
    rows[s + "_u"] = rows[s] < 0


def table(by):
    agg = {}
    for s in sets:
        agg[s + "_w"] = (s + "_w", "sum")
        agg[s + "_u"] = (s + "_u", "sum")
    t = rows.groupby(by, observed=True).agg(n=("truth", "size"), **agg)
    print(t.to_string())
    print()


print("== by depth"); table("dbin")
print("== by depth x truth"); table(["dbin", "tclass"])
print("== by minor-allele frequency"); table("fbin")
print("== by frequency x truth, depth>0");
sub = rows
rows = sub[sub.depth > 0]; table(["fbin", "tclass"]); rows = sub
for other in sets[1:]:
    a = rows[rows.on_w & ~rows[other + "_w"] & ~rows[other + "_u"]]
    b = rows[rows[other + "_w"] & ~rows.on_w & ~rows.on_u]
    print(f"== pvc wrong, {other} right: {len(a)};  {other} wrong, pvc right: {len(b)}")
    print(a.groupby(["dbin", "tclass"], observed=True).size().unstack(fill_value=0).to_string())
    print("   what pvc called there:", a.on.value_counts().to_dict())
    print()
