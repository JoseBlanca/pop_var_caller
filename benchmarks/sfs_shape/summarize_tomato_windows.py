"""Tables for tomato_window_calls.py's output.

    uv run --no-project --with numpy python summarize_tomato_windows.py <windows.json>

Totals over every region per arm, then the spread over regions of each region-level arm's difference
from the genome-wide blend. "Errors" are wrong genotypes at true non-reference genotypes plus false
non-reference calls, per 1,000 true non-reference genotypes.
"""
import json
import sys

import numpy as np

r = json.load(open(sys.argv[1]))
W = r["windows"]
arms = ["genome_theory", "genome_blend", "window_theory", "window_blend"]
print(f"{len(W)} regions, {r['samples']} samples; rows per region median "
      f"{int(np.median([w['rows'] for w in W]))}, variable rows per region median "
      f"{int(np.median([w['variable_rows'] for w in W]))} (range {min(w['variable_rows'] for w in W)}–"
      f"{max(w['variable_rows'] for w in W)}); window c: "
      f"{dict(zip(*np.unique([w['window_c'] for w in W], return_counts=True)))}")
tot = {a: {k: sum(w["calls"][a][k] for w in W) for k in W[0]["calls"][a]} for a in arms}
print("arm | true non-ref gt | wrong at non-ref /1000 | false non-ref /1000 | errors /1000 | "
      "conf99 wrong /10,000 called | −log p(true), non-ref gt | −log p(true), all scored gt")
for a in arms:
    t = tot[a]; v = t["true_variant_genotypes"]
    print(f"{a} | {v:.0f} | {1000 * t['wrong_true_variant'] / v:.1f} | {1000 * t['false_variant'] / v:.1f} | "
          f"{1000 * (t['wrong_true_variant'] + t['false_variant']) / v:.1f} | "
          f"{1e4 * t['conf99_wrong'] / t['conf99_called']:.2f} | {t['nll_true_variant'] / v:.4f} | "
          f"{t['nll_all'] / t['scored_genotypes']:.5f}")


def err(w, a):
    c = w["calls"][a]
    return 1000 * (c["wrong_true_variant"] + c["false_variant"]) / max(c["true_variant_genotypes"], 1)


for a in ("window_blend", "window_theory", "genome_theory"):
    d = np.array([err(w, a) - err(w, "genome_blend") for w in W])
    print(f"{a} − genome_blend, errors per 1,000 by region: mean {d.mean():+.2f}, median {np.median(d):+.2f}, "
          f"best {d.min():+.2f}, worst {d.max():+.2f}, regions better {int((d < 0).sum())}, worse "
          f"{int((d > 0).sum())}, equal {int((d == 0).sum())}")
