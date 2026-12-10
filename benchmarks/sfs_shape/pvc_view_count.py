"""Windowed-spectrum spec §9, R3 (second part): with only what pvc's first pass can see, does the
expected count of variable sites still track the truth, and how far does the genome-wide spectrum's
seed move?

    uv run --no-project --with numpy --with scipy python pvc_view_count.py <sim.npz> <depth> <out.json>

Rows of the simulation fall in three groups, by what the first pass would do with them:

- `emitted`: the cohort holds at least half an expected non-reference copy (2N·p ≥ 0.5, p the cohort
  frequency at F = 0): written to the emission file today;
- `below`: at least one non-reference read in the cohort, but under half an expected copy: a candidate
  the emission file drops today, written by the spec's §5.2 change;
- `never`: no non-reference read in any sample: never a candidate, so the first pass never sees it.

Three views of the genome, each fitted with its own genome-wide blend (60,000 evenly spaced rows):

- `exact`: every row with its own likelihoods (the research's input until now);
- `spec`: `emitted` and `below` with their own likelihoods; `never` rows with the depth-distribution
  likelihood of spec §5.2 — for sample j at Poisson depth λ, L(1)/L(0) = E[2^(−D)] = e^(−λ/2) and
  L(2)/L(0) = E[ε^D] ≈ e^(−λ), the same for every such row;
- `emitted_only`: the emission file as it is today; the other rows absent.

Reported per view: the expected number of variable sites against the true number, genome-wide and per
200 kb window (median, 5th and 95th centile), and the blend's seed (spec §6). Also the share of true
variable sites in each group.
"""

import json
import sys

import numpy as np

import sfslib as sl
from sitewise_f import cohort_frequency

CHUNK = 2000


def expected_variable(gl, F, grid, w):
    lw = np.log(np.maximum(w, 1e-300))
    gp0 = np.log(np.maximum(sl.genotype_probs(grid["nodes"], F)[:, :, 0], 1e-300))  # (N, K)
    out = np.empty(len(gl))
    for s0 in range(0, len(gl), CHUNK):
        g = gl[s0:s0 + CHUNK].astype(np.float64)
        g = g - g.max(axis=2, keepdims=True)
        L = sl.site_loglik(g, F, grid) + lw
        L0 = lw[None, :] + (g[:, :, 0][:, :, None] + gp0[None]).sum(axis=1)
        out[s0:s0 + CHUNK] = 1 - np.exp(sl.logsumexp(L0, axis=1) - sl.logsumexp(L, axis=1))
    return out


def seed_of(w, grid):
    f = grid["nodes"]
    m, h = float((w * f).sum()), float((w * 2 * f * (1 - f)).sum())
    share = h / (2 * m * (1 - m))
    t = share / (1 - share)
    return [t * (1 - m), t * m, m, h]


def main():
    inp, depth, out = sys.argv[1], float(sys.argv[2]), sys.argv[3]
    d = np.load(inp)
    gl, wt, nr, pos = d["gl"], d["weight"].astype(np.float64), d["nonref_reads"], d["position"]
    F = d["F"].astype(np.float64)
    N = gl.shape[1]
    v = d["cohort_alt_true"] > 0
    grid = sl.make_grid()

    p = np.concatenate([cohort_frequency(gl[s0:s0 + CHUNK].astype(np.float64))[0]
                        for s0 in range(0, len(gl), CHUNK)])
    emitted = 2 * N * p >= 0.5
    below = ~emitted & (nr >= 1)
    never = ~emitted & ~below
    res = {"input": inp, "samples": N, "depth": depth,
           "true_variable_share": {k: float(wt[m & v].sum() / wt[v].sum())
                                   for k, m in (("emitted", emitted), ("below", below), ("never", never))},
           "views": {}}

    # the never-candidate likelihood of spec §5.2, the same for every such row
    lam = depth
    never_gl = np.array([0.0, -lam / 2, -lam], dtype=np.float32)
    gl_spec = gl.copy()
    gl_spec[never] = never_gl

    views = {"exact": (gl, np.ones(len(gl), bool)), "spec": (gl_spec, np.ones(len(gl), bool)),
             "emitted_only": (gl, emitted)}
    for name, (g, keep) in views.items():
        rows = np.flatnonzero(keep)
        gi = rows[np.unique(np.linspace(0, len(rows) - 1, min(len(rows), 60_000)).astype(int))]
        # each kept row stands for the rows of the view between it and the next: reweight to the view
        mult = wt[gi] * (wt[rows].sum() / wt[gi].sum())
        Lg = sl.site_loglik(g[gi], F, grid)
        th, _ = sl.fit_parametric("theory", Lg, mult, grid)
        blend = sl.fit_blend(Lg, mult, th, split="alternate")
        del Lg
        pv = np.zeros(len(gl))
        pv[rows] = expected_variable(g[rows], F, grid, blend)
        win = pos // 200_000
        tw = np.bincount(win, weights=wt * v)
        ew = np.bincount(win, weights=wt * pv)
        ok = tw >= 20
        r = ew[ok] / tw[ok]
        res["views"][name] = {
            "expected_over_true": float((wt * pv).sum() / wt[v].sum()),
            "window_ratio_median": float(np.median(r)),
            "window_ratio_5_95": np.percentile(r, [5, 95]).tolist(),
            "seed_alpha_ref_alt_meanf_het": seed_of(blend, grid),
        }
        print(name, json.dumps(res["views"][name]), flush=True)
    print("true variable sites by group:", json.dumps(res["true_variable_share"]))
    with open(out, "w") as fh:
        json.dump(res, fh)


if __name__ == "__main__":
    main()
