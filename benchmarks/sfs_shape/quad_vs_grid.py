"""Gaussian quadrature against the fixed frequency grid, for calling's exact posterior.

    uv run --no-project --with numpy --with scipy python quad_vs_grid.py <sim.npz> <out.json> [rows]

The exact leave-one-out posterior (sfslib.genotype_posteriors) averages a sample's Hardy–Weinberg
genotype prior over the population frequency p, weighted by the spectrum times the other samples'
read probabilities. With the calling seed's Beta(α_alt, α_ref) as the spectrum, the integrand apart
from the Beta density is a polynomial in p of degree 2n for n samples: every sample contributes
Σ_g P(g | p, F)·L(g), a quadratic in p. Gauss–Jacobi quadrature with k nodes integrates a polynomial
of degree up to 2k − 1 against a Beta density exactly, so k = n + 1 nodes give the exact posterior.

Arms, each a set of (frequency, weight) pairs fed to the same genotype_posteriors:

- grid_K: pvc's research grid of K frequencies (point masses at 0 and 1, K − 2 cells evenly spaced on
  the logit scale over [1e-5, 1 − 1e-5]), weights the Beta's mass per cell (weights_beta_seed);
- gj_k: Gauss–Jacobi with k nodes for the same Beta;
- reference: Gauss–Jacobi with n + 1 nodes (exact); a second with n + 21 nodes checks it.

Every arm is compared with the reference on the same rows: called genotypes that differ (every
sample at every row, unweighted, as the frequency-loop report's grid-size count), the largest change
in any genotype probability, and the errors per 1,000 true variant genotypes (weighted, as the
report's Table 1).

The seed is the genome-wide blend's, through seed_of, as in seed_vs_grid.py.
"""

import json
import sys
import time

import numpy as np
from scipy.special import roots_jacobi

import sfslib as sl
from seed_vs_grid import seed_of

GRID_SIZES = (122, 40, 20, 10)
GJ_SIZES = (3, 4, 6, 8, 12, 20, 40)


def gauss_jacobi(k, alpha_ref, alpha_alt):
    """Nodes and weights for E over p ~ Beta(alpha_alt, alpha_ref). The Jacobi weight on [−1, 1] is
    (1 − x)^a (1 + x)^b; with p = (1 + x)/2, p^(α_alt − 1)(1 − p)^(α_ref − 1) gives a = α_ref − 1,
    b = α_alt − 1."""
    x, w = roots_jacobi(k, alpha_ref - 1, alpha_alt - 1)
    return {"nodes": (1 + x) / 2}, w / w.sum()


def errors_per_1000(post, truth, weight):
    call = post.argmax(axis=2)
    wrong = call != truth
    var_true = truth > 0
    w = weight[:, None]
    false_calls = ((wrong & ~var_true) * w).sum()
    wrong_var = ((wrong & var_true) * w).sum()
    return float(1000 * (false_calls + wrong_var) / (var_true * w).sum())


def compare(post, ref):
    diff_calls = int((post.argmax(axis=2) != ref.argmax(axis=2)).sum())
    dmax = float(np.abs(post - ref).max())
    d01 = int((np.abs(post - ref).max(axis=2) > 0.01).sum())
    return {"calls_differ": diff_calls, "max_prob_change": dmax, "genotypes_prob_change_over_0.01": d01}


def main():
    inp, out = sys.argv[1], sys.argv[2]
    max_rows = int(sys.argv[3]) if len(sys.argv) > 3 else 60_000
    t0 = time.time()
    d = np.load(inp)
    gl, truth = d["gl"], d["truth"]
    weight = d["weight"].astype(np.float64)
    F = d["F"].astype(np.float64)
    n = gl.shape[1]

    grid = sl.make_grid()
    gi = np.unique(np.linspace(0, len(gl) - 1, min(len(gl), 60_000)).astype(int))
    Lg = sl.site_loglik(gl[gi], F, grid)
    g_theory, _ = sl.fit_parametric("theory", Lg, weight[gi], grid)
    g_blend, _ = sl.fit_blend(Lg, weight[gi], g_theory, return_c=True, split="alternate")
    del Lg
    seed = seed_of(g_blend, grid)
    assert seed is not None
    a_ref, a_alt = seed
    print(f"{inp}: {n} samples, seed ref {a_ref:.4g} alt {a_alt:.4g}, fit {time.time() - t0:.0f}s",
          flush=True)

    rows = np.unique(np.linspace(0, len(gl) - 1, min(len(gl), max_rows)).astype(int))
    g, t, w = gl[rows].astype(np.float64), truth[rows], weight[rows]
    del gl, d

    def run(gr, wt):
        t1 = time.time()
        # rows per chunk so one (rows, samples, nodes) array stays near 100 MB (memory guard)
        chunk = max(1, 3_000_000 // (n * len(gr["nodes"])))
        p = sl.genotype_posteriors(g, F, gr, wt, chunk=chunk)
        return p, time.time() - t1

    ref, ref_s = run(*gauss_jacobi(n + 1, a_ref, a_alt))
    check, _ = run(*gauss_jacobi(n + 21, a_ref, a_alt))
    res = {"input": inp, "samples": n, "rows": int(len(rows)), "genotypes": int(len(rows) * n),
           "seed": [a_ref, a_alt],
           "reference": {"nodes": n + 1, "seconds": ref_s, "errors_per_1000": errors_per_1000(ref, t, w)},
           "reference_check_n_plus_21": compare(check, ref), "arms": {}}
    del check
    arms = [(f"grid_{K}", lambda K=K: (make := sl.make_grid(n_cells=K - 2),
                                       sl.weights_beta_seed(a_ref, a_alt, make))) for K in GRID_SIZES]
    arms += [(f"gj_{k}", lambda k=k: gauss_jacobi(k, a_ref, a_alt)) for k in GJ_SIZES]
    for name, make in arms:
        gr, wt = make()
        post, s = run(gr, wt)
        res["arms"][name] = compare(post, ref) | {"seconds": s, "errors_per_1000": errors_per_1000(post, t, w)}
        print(name, res["arms"][name], flush=True)
    res["seconds"] = time.time() - t0
    with open(out, "w") as fh:
        json.dump(res, fh, indent=1)


if __name__ == "__main__":
    main()
