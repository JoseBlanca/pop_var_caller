"""Summarise peak.py's per-window models.

    uv run --no-project --with numpy python summarize_peak.py <peak.json>

Gains against the genome-wide blend, per 1,000 held-out positions with evidence, pooled over windows,
by evidence in each window's training half; and how many windows each model ties or beats the
window's own empirical spectrum in.
"""
import json, sys
import numpy as np

r = json.load(open(sys.argv[1]))["windows"]
keys = [k for k in r[0]["scores_vs_genome_blend"]]
bins = [0, 250, 500, 1000, 2000, 10 ** 9]
print("evidence | windows | " + " | ".join(keys))
for lo, hi in zip(bins[:-1], bins[1:]):
    s = [x for x in r if lo <= x["evidence_train"] < hi]
    if not s:
        continue
    n = sum(x["evidence_test"] for x in s)
    print(f"{lo}-{hi if hi < 10**9 else 'max'} | {len(s)} | " +
          " | ".join(f"{1000 * sum(x['scores_vs_genome_blend'][k] for x in s) / n:+.0f}" for k in keys))
n = sum(x["evidence_test"] for x in r)
print(f"all | {len(r)} | " + " | ".join(f"{1000 * sum(x['scores_vs_genome_blend'][k] for x in r) / n:+.0f}" for k in keys))
for k in keys:
    ge = sum(x["scores_vs_genome_blend"][k] >= x["scores_vs_genome_blend"]["region_empirical"] for x in r)
    neg = sum(x["scores_vs_genome_blend"][k] < 0 for x in r)
    print(f"{k}: >= window empirical in {ge}, below genome blend in {neg}")
for k in ("diversity_plus_peak", "visible_diversity_plus_peak"):
    if k in r[0]:
        a = np.array([x[k] for x in r])
        print(f"{k}: peak above f=0.05 in {(a[:, 2] > 0) & (a[:, 1] > 0.05)}".split(" in [")[0] +
              f" in {int(((a[:, 2] > 0) & (a[:, 1] > 0.05)).sum())} windows; scale quantiles "
              f"{np.quantile(a[:, 0], [0.1, 0.5, 0.9]).round(2)}")
