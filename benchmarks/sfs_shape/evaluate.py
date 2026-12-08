"""Fit every spectrum version on half of a cohort's sites and score it on the other half.

    uv run --no-project --with numpy --with scipy python evaluate.py <in.npz> <out.json> [options]

options:
  --block BP        sites are split into alternating blocks of this many bases (default 20000), so
                    the two halves are not neighbours sharing one genealogy
  --select          keep only rows whose cohort carries at least half an expected non-reference copy
                    (the rule the first pass applied to the tomato files), as the real data has
  --F-from-truth    use the planted inbreeding coefficients (simulations); otherwise each sample's
                    coefficient is estimated once, with the empirical spectrum, and held fixed
  --regions BP      also fit per region of this size, and score regional versus genome-wide spectra
  --genotypes       score genotypes against `truth` (simulations)
  --subsample N     use only the first N samples

Scores: the held-out log-likelihood of every version, as a difference from pvc's four-number density
(positive is better), in natural-log units. Genotypes: wrong genotypes among the held-out sites,
counted at the most probable genotype, split into true variant genotypes called wrong and
reference-homozygous ones called variant.
"""

import argparse
import json
import time

import numpy as np

import sfslib as sl


def estimate_F(gl, grid, iters=8):
    """Each sample's inbreeding coefficient, alternating with the empirical spectrum."""
    N = gl.shape[1]
    F = np.full(N, 0.5)
    mult = np.ones(gl.shape[0])
    for _ in range(iters):
        L = sl.site_loglik(gl, F, grid)
        w = sl.fit_empirical(L, mult, grid)
        # per-site posterior over frequency, then per sample the expected autozygosity
        post_f = np.exp(L + np.log(np.maximum(w, 1e-300)) - sl.logsumexp(L + np.log(np.maximum(w, 1e-300)), axis=1, keepdims=True))
        f = grid["nodes"]
        ibd = np.stack([(1 - f), np.zeros_like(f), f], axis=-1)  # (K,3) genotype probs if autozygous
        hwe = np.stack([(1 - f) ** 2, 2 * f * (1 - f), f ** 2], axis=-1)
        # weight sites by information: only segregating frequencies inform F
        wseg = post_f[:, 1:-1].sum(axis=1)
        num = np.zeros(N)
        chunk = max(20, 20000 // N)  # sites at a time: three (chunk, N, K) arrays stay near 40 MB
        for s0 in range(0, gl.shape[0], chunk):
            g = gl[s0:s0 + chunk].astype(np.float64)
            lik = np.exp(g - g.max(axis=2, keepdims=True))  # (s,N,3)
            # P(autozygous | f, reads_j) for each sample, averaged over the site posterior over f
            a = np.einsum("snz,kz->snk", lik, ibd) * F[None, :, None]
            b = np.einsum("snz,kz->snk", lik, hwe) * (1 - F[None, :, None])
            r = a / np.maximum(a + b, 1e-300)
            num += np.einsum("snk,sk->n", r[:, :, 1:-1], post_f[s0:s0 + chunk, 1:-1])
        F = np.clip(num / np.maximum(wseg.sum(), 1e-9), 0.0, 0.999)
    return F


def fit_all(L, mult, grid):
    out = {}
    w_p4, x_p4 = sl.fit_parametric("pvc4", L, mult, grid)
    out["pvc4"] = w_p4
    out["pvc_seed"], _ = sl.seed_from_pvc4(x_p4, grid)
    # what a run with no fitted spectrum gets: Beta(alt 1e-3, ref 1) (src/types.rs SPECIES_FALLBACK)
    out["pvc_default"] = sl.weights_beta_seed(1.0, 1e-3, grid)
    w_th, x_th = sl.fit_parametric("theory", L, mult, grid)
    out["theory"] = w_th
    out["empirical"] = sl.fit_empirical(L, mult, grid)
    out["blend"], c = sl.fit_blend(L, mult, w_th, return_c=True)
    return out, {"theory_params": x_th.tolist(), "pvc4_params": x_p4.tolist(), "blend_c": c}


def genotype_errors(gl, F, grid, w, truth, weight):
    post = sl.genotype_posteriors(gl, F, grid, w)
    call = post.argmax(axis=2)
    wrong = call != truth
    var_true = truth > 0
    p_true = np.take_along_axis(post, truth[:, :, None].astype(np.int64), axis=2)[:, :, 0]
    exp_wrong = 1 - p_true
    return {
        "expected_wrong_true_variant": float((exp_wrong * var_true).sum(axis=1) @ weight),
        "expected_false_variant": float((exp_wrong * ~var_true).sum(axis=1) @ weight),
        "wrong_true_variant": float((wrong & var_true).sum(axis=1) @ weight),
        "false_variant": float((wrong & ~var_true).sum(axis=1) @ weight),
        "true_variant_genotypes": float(var_true.sum(axis=1) @ weight),
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("inp")
    ap.add_argument("out")
    ap.add_argument("--block", type=int, default=20000)
    ap.add_argument("--select", action="store_true")
    ap.add_argument("--F-from-truth", action="store_true")
    ap.add_argument("--regions", type=int, default=0)
    ap.add_argument("--genotypes", action="store_true")
    ap.add_argument("--subsample", type=int, default=0)
    ap.add_argument("--samples", default="")
    ap.add_argument("--params", default="", help="pvc params.toml: error multipliers and error-prone class for dumped counts")
    a = ap.parse_args()
    t0 = time.time()
    d = sl.load_cohort(a.inp, a.params)
    gl = d["gl"]
    pos = d["position"].astype(np.int64)
    contig = d.get("contig", np.zeros(len(pos), dtype="<U1"))
    weight = d.get("weight", np.ones(len(pos)))
    truth = d.get("truth")
    if a.samples:
        names = list(d["samples"])
        idx = [names.index(s) for s in a.samples.split(",")]
        gl = gl[:, idx]
        truth = truth[:, idx] if truth is not None else None
    elif a.subsample:
        gl = gl[:, :a.subsample]
        truth = truth[:, :a.subsample] if truth is not None else None
    grid = sl.make_grid()
    N = gl.shape[1]
    # drop rows where no sample has any information
    informative = (gl.max(axis=2) - gl.min(axis=2)).max(axis=1) > 0
    if a.select:
        # cohort frequency at F = 0 by a few EM steps per site; keep ≥ 0.5 expected copies
        p = np.full(len(pos), 0.1)
        lik = np.exp(gl - gl.max(axis=2, keepdims=True))
        for _ in range(30):
            hw = np.stack([(1 - p) ** 2, 2 * p * (1 - p), p ** 2], axis=-1)
            post = lik * hw[:, None, :]
            post /= post.sum(axis=2, keepdims=True)
            p = np.clip((post[:, :, 1] + 2 * post[:, :, 2]).sum(axis=1) / (2 * N), 1e-6, 1 - 1e-6)
        informative &= p * 2 * N >= 0.5
    gl, pos, contig, weight = gl[informative], pos[informative], contig[informative], weight[informative]
    if "gl_noisy" in d:
        d["gl_noisy"] = d["gl_noisy"][informative] if not a.samples else d["gl_noisy"][informative][:, idx]
    d["gl"] = gl
    if truth is not None:
        truth = truth[informative]
    # recompute non-informative weight: rows dropped carry no reads → their likelihood is flat and
    # identical under every spectrum, so dropping them changes no comparison.
    if a.F_from_truth:
        F = d["F"][:N] if not a.samples else d["F"][idx]
    else:
        F = estimate_F(gl[weight == 1][::3], grid)
    L = sl.site_loglik_mixture(d, F, grid)
    block_id = pos // a.block
    contig_code = np.unique(contig, return_inverse=True)[1]
    train = ((block_id + contig_code) % 2) == 0
    test = ~train
    fits, info = fit_all(L[train], weight[train], grid)
    res = {"input": a.inp, "samples": N, "sites": int(len(pos)), "F_mean": float(np.mean(F)),
           "variable_sites_train_est": None, "scores": {}, "info": info,
           "weights": {k: v.tolist() for k, v in fits.items()}, "nodes": grid["nodes"].tolist()}
    base = sl.total_loglik(fits["pvc4"], L[test], weight[test])
    for k, w in fits.items():
        res["scores"][k] = sl.total_loglik(w, L[test], weight[test]) - base
    # how many variable sites the training half holds, by the empirical fit
    w_e = fits["empirical"]
    lw = np.log(np.maximum(w_e, 1e-300))
    post = np.exp(L[train] + lw - sl.logsumexp(L[train] + lw, axis=1, keepdims=True))
    seg_per_site = 1 - post[:, 0] - post[:, -1]
    res["segregating_sites_train"] = float(seg_per_site @ weight[train])
    res["test_variable_sites"] = float((1 - np.exp((L[test] + lw)[:, 0] - sl.logsumexp(L[test] + lw, axis=1))) @ weight[test])
    if a.genotypes and truth is not None:
        res["genotypes"] = {k: genotype_errors(gl[test], F, grid, w, truth[test], weight[test])
                            for k, w in fits.items()}
    if a.regions:
        res["regions"] = regional(L, weight, pos, contig_code, a.regions, a.block, fits, grid,
                                  gl=gl if (a.genotypes and truth is not None) else None,
                                  F=F, truth=truth)
    res["seconds"] = time.time() - t0
    with open(a.out, "w") as fh:
        json.dump(res, fh)
    print(json.dumps({k: res[k] for k in ("samples", "sites", "F_mean", "scores", "info", "seconds")}))
    if "genotypes" in res:
        for k, v in res["genotypes"].items():
            print(k, v)


def regional(L, weight, pos, contig_code, region_bp, block, genome_fits, grid, gl=None, F=None, truth=None):
    """Per region: fit the regional spectrum versions on the region's training blocks, score on the
    region's test blocks; compare with the genome-wide fits."""
    out = []
    region = contig_code * 10 ** 10 + pos // region_bp
    block_id = pos // block
    train = ((block_id + contig_code) % 2) == 0
    for r in np.unique(region):
        m = region == r
        tr, te = m & train, m & ~train
        if tr.sum() < 20 or te.sum() < 20:
            continue
        w_gw = genome_fits["pvc4"]
        base = sl.total_loglik(w_gw, L[te], weight[te])
        row = {"region": int(r), "rows": int(m.sum())}
        lw = np.log(np.maximum(genome_fits["empirical"], 1e-300))
        p = np.exp(L[tr] + lw - sl.logsumexp(L[tr] + lw, axis=1, keepdims=True))
        row["variable_sites_train"] = float((1 - p[:, 0]) @ weight[tr])
        sc = {"genome_empirical": sl.total_loglik(genome_fits["empirical"], L[te], weight[te]) - base,
              "genome_blend": sl.total_loglik(genome_fits["blend"], L[te], weight[te]) - base}
        w_t, _ = sl.fit_parametric("theory", L[tr], weight[tr], grid)
        sc["region_theory"] = sl.total_loglik(w_t, L[te], weight[te]) - base
        w_p, _ = sl.fit_parametric("pvc4", L[tr], weight[tr], grid)
        sc["region_pvc4"] = sl.total_loglik(w_p, L[te], weight[te]) - base
        w_e = sl.fit_empirical(L[tr], weight[tr], grid)
        sc["region_empirical"] = sl.total_loglik(w_e, L[te], weight[te]) - base
        w_b = sl.fit_blend(L[tr], weight[tr], genome_fits["blend"])
        sc["region_blend_to_genome"] = sl.total_loglik(w_b, L[te], weight[te]) - base
        row["scores"] = sc
        row["theory_w"] = w_t.tolist()
        row["empirical_w"] = w_e.tolist()
        if gl is not None:
            idx = np.where(te)[0]
            row["genotypes"] = {k: genotype_errors(gl[idx], F, grid, w, truth[idx], weight[idx])
                                for k, w in (("genome_pvc4", genome_fits["pvc4"]),
                                             ("genome_blend", genome_fits["blend"]),
                                             ("region_pvc4", w_p), ("region_theory", w_t),
                                             ("region_empirical", w_e),
                                             ("region_blend_to_genome", w_b))}
        out.append(row)
    return out


if __name__ == "__main__":
    main()
