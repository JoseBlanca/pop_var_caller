"""How many variable sites a window needs before its fitted spectrum calls genotypes as well as a
spectrum fitted with plenty of data.

    uv run --no-project --with numpy --with scipy python fit_size.py <sim.npz> <out.json>

The simulated genome (simulate.py) is cut into contiguous windows, each holding 2n truly variable
positions, for n in N_SITES. Rows alternate between the fitting half and the calling half, so a
window's fitting half holds about n variable sites. In each window:

- `window_theory`: the 4-number theoretical curve (masses at f = 0 and f = 1, γ, ρ) fitted on the
  fitting half;
- `window_blend`: the window's free spectrum pulled toward the genome-wide blend (fit_blend);
- `genome_theory`, `genome_blend`: the same two forms fitted once on 60,000 rows spread evenly over
  the whole genome, the "plenty of data" reference.

Each spectrum calls genotypes at the calling half (most probable genotype, every other sample's
reads used, sfslib.genotype_posteriors), and the calls are compared with the truth. Up to
MAX_WINDOWS non-overlapping windows per n, spread evenly along the genome.

Memory: site log-likelihoods are computed per window, and for the genome-wide fit on every 4th row
only, so the job holds the cohort's genotype likelihoods plus one window's arrays.
"""

import json
import sys
import time

import numpy as np

import sfslib as sl

N_SITES = (50, 100, 250, 500, 1000, 2500, 5000)
MAX_WINDOWS = 20


def calls(gl, F, grid, w, truth, weight):
    post = sl.genotype_posteriors(gl, F, grid, w)
    call = post.argmax(axis=2)
    pmax = post.max(axis=2)
    wrong = call != truth
    var_true = truth > 0
    conf = pmax >= 0.99
    return {
        "wrong_true_variant": float((wrong & var_true).sum(axis=1) @ weight),
        "false_variant": float((wrong & ~var_true).sum(axis=1) @ weight),
        "true_variant_genotypes": float(var_true.sum(axis=1) @ weight),
        # calibration: genotypes called with at least 99% posterior, and how many of them are wrong
        "conf99_called_variant": float((conf & (call > 0)).sum(axis=1) @ weight),
        "conf99_wrong_variant": float((conf & (call > 0) & wrong).sum(axis=1) @ weight),
        "conf99_called": float(conf.sum(axis=1) @ weight),
        "conf99_wrong": float((conf & wrong).sum(axis=1) @ weight),
        # the largest weight among rows holding a false variant call: a weight near 100 means one
        # sampled invariant row stands for 100 positions, and the count is that coarse
        "max_weight_false": float(weight[(wrong & ~var_true).any(axis=1)].max(initial=0.0)),
    }


def main():
    inp, out = sys.argv[1], sys.argv[2]
    t0 = time.time()
    d = np.load(inp)
    gl = d["gl"]
    truth = d["truth"]
    weight = d["weight"].astype(np.float64)
    pos = d["position"]
    nonref = d["nonref_reads"]
    F = d["F"].astype(np.float64)
    N = gl.shape[1]
    grid = sl.make_grid()
    var = truth.sum(axis=1) > 0

    # 60,000 evenly spaced rows: each (rows × 122) float64 copy the optimiser makes stays near 60 MB
    gi = np.unique(np.linspace(0, len(pos) - 1, min(len(pos), 60_000)).astype(int))
    Lg = sl.site_loglik(gl[gi], F, grid)
    g_theory, g_x = sl.fit_parametric("theory", Lg, weight[gi], grid)
    g_blend, g_c = sl.fit_blend(Lg, weight[gi], g_theory, return_c=True)
    del Lg
    res = {"input": inp, "samples": N, "rows": int(len(pos)), "variable_sites": int(var.sum()),
           "genome_length": int(d["length"]), "genome_theory_params": g_x.tolist(), "genome_blend_c": g_c,
           "windows": []}
    print(f"genome fit done {time.time() - t0:.0f}s: theory {np.round(g_x, 3).tolist()}, blend c {g_c}",
          flush=True)

    cv = np.cumsum(var)
    for n in N_SITES:
        span = 2 * n
        k_avail = int(var.sum() // span)
        if k_avail < 3:
            print(f"n={n}: only {k_avail} windows, skipped", flush=True)
            continue
        picks = np.unique(np.linspace(0, k_avail - 1, min(MAX_WINDOWS, k_avail)).round().astype(int))
        for k in picks:
            r0 = int(np.searchsorted(cv, k * span + 1))
            r1 = int(np.searchsorted(cv, (k + 1) * span + 1))  # exclusive: first row past the window
            rows = np.arange(r0, r1)
            tr = rows[(rows - r0) % 2 == 0]
            te = rows[(rows - r0) % 2 == 1]
            Lt = sl.site_loglik(gl[tr], F, grid)
            w_t, x_t = sl.fit_parametric("theory", Lt, weight[tr], grid)
            w_b, c_b = sl.fit_blend(Lt, weight[tr], g_blend, return_c=True)
            row = {"n": n, "window": int(k), "start": int(pos[r0]), "end": int(pos[r1 - 1]) + 1,
                   "variable_train": int(var[tr].sum()),
                   "visible_train": float(weight[tr] @ (nonref[tr] > 0)),
                   "visible2_train": float(weight[tr] @ (nonref[tr] > 1)),
                   "theory_params": x_t.tolist(), "blend_c": c_b, "calls": {}}
            g_te, t_te, w_te = gl[te], truth[te], weight[te]
            for name, w in (("genome_theory", g_theory), ("genome_blend", g_blend),
                            ("window_theory", w_t), ("window_blend", w_b)):
                row["calls"][name] = calls(g_te, F, grid, w, t_te, w_te)
            res["windows"].append(row)
        print(f"n={n}: {len(picks)} windows, {time.time() - t0:.0f}s", flush=True)
        with open(out, "w") as fh:
            json.dump(res, fh)
    res["seconds"] = time.time() - t0
    with open(out, "w") as fh:
        json.dump(res, fh)


if __name__ == "__main__":
    main()
