"""Right and wrong calls of each call set at matched operating points, from a gap_join.py table.

usage: gap_curve.py rows.tsv.gz reference=on others=beagle+,stitch+ [reads=all|with|without]

Each call set's genotypes are ranked by its own confidence (GQ, or the GQ its GP implies). For the
reference call set, at each of a few GQ floors, its right and wrong calls are printed; for every
other call set, the number of right calls it makes when its own floor is set so that it makes
the same number of wrong calls (the most confident first), and its wrong calls at the same number
of right calls. Only genotypes at truth SNPs where every call set has a record count.
"""
import sys

import numpy as np
import pandas as pd

args = dict(a.split("=", 1) for a in sys.argv[2:])
rows = pd.read_csv(sys.argv[1], sep="\t")
ref = args.get("reference", "on")
others = args.get("others", "beagle+,stitch+").split(",")
reads = args.get("reads", "all")
sets = [ref] + others
# a site counts where every call set wrote a record: some genotype of the site is not -1
site = rows.chrom + ":" + rows.pos.astype(str)
present = None
for s in sets:
    has = (rows[s] >= 0).groupby(site).transform("any")
    present = has if present is None else present & has
rows = rows[present]
if reads == "with":
    rows = rows[rows.depth > 0]
elif reads == "without":
    rows = rows[rows.depth == 0]


def curve(s):
    called = rows[rows[s] >= 0]
    q = called[s + "_gq"].to_numpy()
    right = (called[s] == called.truth).to_numpy()
    order = np.argsort(-q, kind="stable")
    return q[order], np.cumsum(right[order]), np.cumsum(~right[order])


curves = {s: curve(s) for s in sets}
print(f"{len(rows)} genotypes at {site[rows.index].nunique()} sites, reads={reads}")
head = f"{ref + ' GQ>=':>10} {'right':>8} {'wrong':>7}"
for o in others:
    head += f" | {o + ' right@=wrong':>20} {o + ' wrong@=right':>20}"
print(head)
q, r, w = curves[ref]
for floor in (0, 5, 9, 13, 20, 30, 40):
    k = np.searchsorted(-q, -floor, side="right")
    if k == 0:
        continue
    line = f"{floor:>10} {r[k - 1]:>8} {w[k - 1]:>7}"
    for o in others:
        _, ro, wo = curves[o]
        i = np.searchsorted(wo, w[k - 1], side="right")  # calls made before the (w+1)-th wrong one
        right_at = ro[i - 1] if i > 0 else 0
        j = np.searchsorted(ro, r[k - 1], side="left")
        wrong_at = wo[j] if j < len(wo) else f">{wo[-1]}"
        line += f" | {right_at:>20} {str(wrong_at):>20}"
    print(line)
for o in others:
    _, ro, wo = curves[o]
    print(f"{o}: all calls {ro[-1]} right, {wo[-1]} wrong")
