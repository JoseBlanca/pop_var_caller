"""Does an expected count of variable sites track the true count across depth and cohort size?

    uv run --no-project --with numpy --with scipy python expected_count.py <sim.npz> <eval.json>...

For each position, P(at least one sample carries a non-reference copy | reads) under the genome-wide blend fitted by evaluate.py (the
`weights.blend` of its json), with the planted inbreeding coefficients; summed with the row weights,
against the true number of variable sites, and against the count of positions with at least two
non-reference reads. Rows are processed 2,000 at a time. Also: the same ratio per 200 kb window (median, 5th and 95th centile).
"""
import json
import sys

import numpy as np

import sfslib as sl

grid = sl.make_grid()
print("cohort | true variable | >=2 non-ref reads / true | expected / true | expected among true variants / true")
for npz, js in zip(sys.argv[1::2], sys.argv[2::2]):
    d = np.load(npz)
    w = np.array(json.load(open(js))["weights"]["blend"])
    lw = np.log(np.maximum(w, 1e-300))
    gl, wt, nr = d["gl"], d["weight"], d["nonref_reads"]
    v = d["cohort_alt_true"] > 0
    F = d["F"].astype(float)
    gp = sl.genotype_probs(grid["nodes"], F)  # (N, K, 3)
    pv = np.empty(len(wt))
    for s0 in range(0, len(wt), 2000):
        g = gl[s0:s0 + 2000].astype(np.float64)
        g = g - g.max(axis=2, keepdims=True)
        L = sl.site_loglik(gl[s0:s0 + 2000], F, grid) + lw  # log P(reads, f_k)
        # log P(reads, every sample reference-homozygous, f_k)
        L0 = lw[None, :] + (g[:, :, 0][:, :, None] + np.log(np.maximum(gp[None, :, :, 0], 1e-300))).sum(axis=1)
        pv[s0:s0 + 2000] = 1 - np.exp(sl.logsumexp(L0, axis=1) - sl.logsumexp(L, axis=1))
    tv = wt[v].sum()
    print(npz.split("/")[-1][:-4], int(tv), round((wt * (nr >= 2)).sum() / tv, 2),
          round((wt * pv).sum() / tv, 2), round((wt * pv * v).sum() / tv, 2),
          "| P>=0.95 / true", round((wt * (pv >= 0.95)).sum() / tv, 2),
          "of which false", round((wt * ((pv >= 0.95) & ~v)).sum() / max((wt * (pv >= 0.95)).sum(), 1), 3), flush=True)
    win = d["position"] // 200_000
    tw = np.bincount(win, weights=wt * v)
    ew = np.bincount(win, weights=wt * pv)
    ok = tw >= 20
    r = ew[ok] / tw[ok]
    print("   per 200 kb window, expected / true: median", round(float(np.median(r)), 2),
          "5th-95th centile", np.round(np.percentile(r, [5, 95]), 2).tolist(), "windows", int(ok.sum()))
