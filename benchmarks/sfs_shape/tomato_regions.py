"""Per-region scores of the tomato evaluations, grouped by how much evidence each region has.

    uv run --no-project --with numpy python tomato_regions.py <eval.json> <in.npz> <region_bp>

Evidence per region: the positions in its training half kept whole (a non-reference base seen
often enough to be worth a full row; see dump_psps.py). Scores: nats on the region's held-out
half, relative to the genome-wide blend, totalled over the regions in each bin.
"""
import json, sys
import numpy as np

r = json.load(open(sys.argv[1])); z = np.load(sys.argv[2]); bp = int(sys.argv[3])
pos = z["position"].astype(np.int64); code = np.unique(z["contig"], return_inverse=True)[1]
w = z["weight"]; region = code * 10 ** 10 + pos // bp
train = ((pos // 20000 + code) % 2) == 0
ev_tr = {k: v for k, v in zip(*np.unique(region[(w == 1) & train], return_counts=True))}
ev_te = {k: v for k, v in zip(*np.unique(region[(w == 1) & ~train], return_counts=True))}
rows = r["regions"]
keys = ["region_theory", "region_pvc4", "region_empirical", "region_blend_to_genome"]
bins = [0, 250, 500, 1000, 2000, 4000, 10 ** 9]
print(f"{'evidence rows (train)':>22} {'regions':>7} {'test rows':>9} " + " ".join(f"{k[7:]:>17}" for k in keys) + "   wins(blend>0)")
for lo, hi in zip(bins[:-1], bins[1:]):
    sel = [x for x in rows if lo <= ev_tr.get(x["region"], 0) < hi]
    if not sel: continue
    nte = sum(ev_te.get(x["region"], 0) for x in sel)
    tot = {k: sum(x["scores"][k] - x["scores"]["genome_blend"] for x in sel) for k in keys}
    wins = sum((x["scores"]["region_blend_to_genome"] - x["scores"]["genome_blend"]) > 0 for x in sel)
    print(f"{lo:>10}-{hi if hi < 10**9 else 'max':<11} {len(sel):>7} {nte:>9} " +
          " ".join(f"{1000 * tot[k] / max(nte, 1):>17.1f}" for k in keys) + f"   {wins}/{len(sel)}")
print("per 1,000 held-out evidence rows; genome-wide blend = 0; genome pvc4 relative to it:",
      round(1000 * sum(-x["scores"]["genome_blend"] for x in rows) / sum(ev_te.get(x['region'], 0) for x in rows), 1))
