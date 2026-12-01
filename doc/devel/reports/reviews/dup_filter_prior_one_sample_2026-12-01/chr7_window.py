"""The chr7:97.92 Mb window at 30x: pvc's bin-rate iteration step by step, against the exact rate.

    uv run --with numpy python chr7_window.py CALLS_30x.vcf.gz
"""
import math
import sys

import numpy as np

import prior_model as pm

recs, _ = pm.read_records(sys.argv[1])
bin_ = 97_925_128 // pm.BIN_BASES
centre = bin_ * pm.BIN_BASES + pm.BIN_BASES // 2
win = [r for r in recs if r[0] == "chr7" and centre - 25_000 <= r[1] <= centre + 25_000]
lrs = np.array([r[2] for r in win])
print(f"bin {bin_}, window {centre - 25_000}..{centre + 25_000}: {len(win)} records, ratios {lrs}")
print(f"sum of e^ratio = {np.exp(lrs).sum():.1f} against records + pull = {len(win) + pm.SHRINK:.0f}")
anchor = pm.LOCAL_FLOOR  # pull_to on this run is below the floor, so it is clamped to 1e-9
rate = anchor
for k in range(3):
    nxt = (float(pm.sigmoid(lrs + pm.logit(rate)).sum()) + pm.SHRINK * anchor) / (len(lrs) + pm.SHRINK)
    print(f"round {k + 1}: {rate:.4g} -> {nxt:.4g}, moved {abs(nxt - rate):.3g} "
          f"({'stops: below 1e-7' if abs(nxt - rate) < pm.LOCAL_TOL else 'continues'})")
    rate = nxt
pvc_rate = pm.local_rate(lrs, anchor)
exact = pm.local_rate(lrs, anchor, solved=True)
print(f"pvc's bin rate {pvc_rate:.4g}; exact maximiser {exact:.4g}")
rounds, r = 0, anchor
while True:
    rounds += 1
    n = (float(pm.sigmoid(lrs + pm.logit(r)).sum()) + pm.SHRINK * anchor) / (len(lrs) + pm.SHRINK)
    if abs(n - r) < 1e-12 * max(r, 1e-300) or rounds > 10_000:
        break
    r = n
print(f"the same EM with a relative stop (1e-12 of the rate) reaches {r:.4g} in {rounds} rounds")
for rec in win:
    if rec[2] > 0:
        print(f"chr7:{rec[1]} ratio {rec[2]:+.2f}: posterior as run {rec[3]}, "
              f"at the exact bin rate {1 / (1 + math.exp(-(rec[2] + pm.logit(exact)))):.3f}")
need = 1 / (1 + math.exp(-(pm.logit(0.99) - max(lrs))))
print(f"rate a ratio of {max(lrs):.2f} needs to reach posterior 0.99: {need:.3f}")
