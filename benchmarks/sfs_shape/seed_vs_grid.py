"""Windowed-spectrum spec §9, R1 and R2: does a two-number seed per window give the calls the whole
grid gives, and what does fitting a window on the sites it then calls cost?

    uv run --no-project --with numpy --with scipy python seed_vs_grid.py <sim.npz> <out.json> [n ...]

The genome is cut into windows of 2n truly variable positions (n = 500 by default), up to
MAX_WINDOWS per n spread evenly. Rows alternate between a fitting half and a calling half. In each
window, on the calling half, six priors call genotypes:

| arm | spectrum | fitted on | used as |
|---|---|---|---|
| genome_grid | genome-wide blend | 60,000 rows over the genome | the grid (exact leave-one-out posterior) |
| genome_seed | genome-wide blend | same | two-number seed, calling's Dirichlet loop |
| window_grid | window blend | the fitting half | the grid |
| window_seed | window blend | the fitting half | the seed |
| window_grid_in | window blend | every row of the window, calling half included | the grid |
| window_seed_in | window blend | every row of the window | the seed |
| genome_beta | genome-wide blend | 60,000 rows | the seed's Beta(α_alt, α_ref) as a spectrum, exact posterior |
| window_beta | window blend | the fitting half | the seed's Beta as a spectrum, exact posterior |

genome_beta and window_beta isolate the reduction to two moments; the seed arms add calling's loop.

The seed: the spectrum's E[f] and E[2f(1−f)] through seed_from_population_moments
(src/calling/genotype_prior/seed_generic.rs:251), then calling's loop (calling_priors.md §3, §6): a
flat first pass, then passes in which sample s's prior is the Dirichlet-multinomial with
α'_s = α_seed + max(0, cohort expected copies − s's own), mixed with the identical-by-descent branch
at the sample's F, until no posterior moves by more than 1e-6 (at most 50 passes). A window whose
moments break seed_from_population_moments' conditions takes the genome-wide seed (spec §6 guard),
and is counted.

Every blend uses the alternate-row split for choosing c (spec §3.4).
"""

import json
import sys
import time

import numpy as np

import sfslib as sl

MAX_WINDOWS = 20


def moments(w, grid):
    f = grid["nodes"]
    return float((w * f).sum()), float((w * 2 * f * (1 - f)).sum())


def seed_of(w, grid):
    """(alpha_ref, alpha_alt) or None where the moments break the Rust function's assertions."""
    mean_f, het = moments(w, grid)
    if not (0 < mean_f < 1) or not (0 < het <= 0.5):
        return None
    share = het / (2 * mean_f * (1 - mean_f))
    if share >= 1:
        return None
    total = share / (1 - share)
    return total * (1 - mean_f), total * mean_f


def dm_loop(gl, F, seed, tol=1e-6, max_passes=50):
    """Calling's frequency loop at a two-allele diploid site: (S, N, 3) log likelihoods → posteriors."""
    a_ref, a_alt = seed
    g = gl - gl.max(axis=2, keepdims=True)
    lik = np.exp(g)
    post = lik / lik.sum(axis=2, keepdims=True)
    Fb = F[None, :]
    for _ in range(max_passes):
        own_alt = post[:, :, 1] + 2 * post[:, :, 2]
        own_ref = 2 - own_alt
        ar = a_ref + np.maximum(0.0, own_ref.sum(axis=1, keepdims=True) - own_ref)
        aa = a_alt + np.maximum(0.0, own_alt.sum(axis=1, keepdims=True) - own_alt)
        A = ar + aa
        d = A * (A + 1)
        p0 = (1 - Fb) * ar * (ar + 1) / d + Fb * ar / A
        p1 = (1 - Fb) * 2 * ar * aa / d
        p2 = (1 - Fb) * aa * (aa + 1) / d + Fb * aa / A
        new = lik * np.stack([p0, p1, p2], axis=-1)
        new /= new.sum(axis=2, keepdims=True)
        moved = np.abs(new - post).max()
        post = new
        if moved < tol:
            break
    return post


def score(post, truth, weight, alt_count):
    call = post.argmax(axis=2)
    pmax = post.max(axis=2)
    wrong = call != truth
    var_true = truth > 0
    clean = weight < 50  # rows standing for ≤ 5 positions; weight-50/100 rows make counts coarse
    singleton = (alt_count == 1)[:, None] & var_true
    conf = pmax >= 0.99
    p_true = np.take_along_axis(post, truth[:, :, None], axis=2)[:, :, 0]
    w = weight[:, None]
    return {
        "true_variant_genotypes": float((var_true * w).sum()),
        "wrong_true_variant": float(((wrong & var_true) * w).sum()),
        "singleton_genotypes": float((singleton * w).sum()),
        "wrong_singleton": float(((wrong & singleton) * w).sum()),
        "false_variant_clean": float(((wrong & ~var_true & clean[:, None]) * w).sum()),
        "conf99_called": float((conf * w).sum()),
        "conf99_wrong": float(((conf & wrong) * w).sum()),
        # log score of the true genotype, at true variant genotypes (calibration-sensitive)
        "neg_log_true_variant": float((-np.log(np.maximum(p_true, 1e-300)) * (var_true * w)).sum()),
    }


def main():
    inp, out = sys.argv[1], sys.argv[2]
    sizes = [int(x) for x in sys.argv[3:]] or [500]
    t0 = time.time()
    d = np.load(inp)
    gl, truth, pos = d["gl"], d["truth"], d["position"]
    weight = d["weight"].astype(np.float64)
    F = d["F"].astype(np.float64)
    alt_count = truth.sum(axis=1)
    var = alt_count > 0
    grid = sl.make_grid()

    gi = np.unique(np.linspace(0, len(pos) - 1, min(len(pos), 60_000)).astype(int))
    Lg = sl.site_loglik(gl[gi], F, grid)
    g_theory, g_x = sl.fit_parametric("theory", Lg, weight[gi], grid)
    g_blend, g_c = sl.fit_blend(Lg, weight[gi], g_theory, return_c=True, split="alternate")
    del Lg
    g_seed = seed_of(g_blend, grid)
    assert g_seed is not None, "the genome-wide blend's moments break the seed's conditions"
    res = {"input": inp, "samples": int(gl.shape[1]), "genome_blend_c": g_c,
           "genome_seed": list(g_seed), "windows": []}
    print(f"genome fit {time.time() - t0:.0f}s: c {g_c}, seed {np.round(g_seed, 5).tolist()}", flush=True)

    cv = np.cumsum(var)
    for n in sizes:
        span = 2 * n
        k_avail = int(var.sum() // span)
        if k_avail < 3:
            print(f"n={n}: only {k_avail} windows, skipped", flush=True)
            continue
        picks = np.unique(np.linspace(0, k_avail - 1, min(MAX_WINDOWS, k_avail)).round().astype(int))
        for k in picks:
            r0 = int(np.searchsorted(cv, k * span + 1))
            r1 = int(np.searchsorted(cv, (k + 1) * span + 1))
            rows = np.arange(r0, r1)
            tr, te = rows[(rows - r0) % 2 == 0], rows[(rows - r0) % 2 == 1]
            L_all = sl.site_loglik(gl[rows], F, grid)
            L_tr = L_all[(rows - r0) % 2 == 0]
            w_held, c_held = sl.fit_blend(L_tr, weight[tr], g_blend, return_c=True, split="alternate")
            w_in, c_in = sl.fit_blend(L_all, weight[rows], g_blend, return_c=True, split="alternate")
            row = {"n": n, "window": int(k), "start": int(pos[r0]), "end": int(pos[r1 - 1]) + 1,
                   "c_held": c_held, "c_in": c_in, "guarded": [], "arms": {}}
            seeds = {}
            for name, w in (("window", w_held), ("window_in", w_in)):
                s = seed_of(w, grid)
                if s is None:
                    row["guarded"].append(name)
                    s = g_seed
                seeds[name] = s
            g_te, t_te, w_te, a_te = gl[te].astype(np.float64), truth[te], weight[te], alt_count[te]
            arms = {
                "genome_grid": sl.genotype_posteriors(g_te, F, grid, g_blend),
                "genome_seed": dm_loop(g_te, F, g_seed),
                "window_grid": sl.genotype_posteriors(g_te, F, grid, w_held),
                "window_seed": dm_loop(g_te, F, seeds["window"]),
                "window_grid_in": sl.genotype_posteriors(g_te, F, grid, w_in),
                "window_seed_in": dm_loop(g_te, F, seeds["window_in"]),
                # the two-moment reduction alone: the exact posterior, with the seed's Beta as the spectrum
                "genome_beta": sl.genotype_posteriors(g_te, F, grid, sl.weights_beta_seed(*g_seed, grid)),
                "window_beta": sl.genotype_posteriors(g_te, F, grid, sl.weights_beta_seed(*seeds["window"], grid)),
            }
            for name, post in arms.items():
                row["arms"][name] = score(post, t_te, w_te, a_te)
            res["windows"].append(row)
        print(f"n={n}: {len(picks)} windows, {time.time() - t0:.0f}s", flush=True)
        with open(out, "w") as fh:
            json.dump(res, fh)
    res["seconds"] = time.time() - t0
    with open(out, "w") as fh:
        json.dump(res, fh)


if __name__ == "__main__":
    main()
