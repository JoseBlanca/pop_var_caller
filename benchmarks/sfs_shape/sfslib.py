"""Site frequency spectra fitted from genotype likelihoods, and scored on held-out sites.

Every spectrum here is a set of weights over one fixed grid of population allele frequencies of the
non-reference allele:

- node 0 is the point mass f = 0 (the population carries only the reference base);
- the last node is the point mass f = 1 (the population carries only the other base);
- the nodes in between are cells covering [F_LOW, 1 − F_LOW], evenly spaced on the logit scale, so
  they are narrow near 0 and 1 where the spectrum changes fastest. Each cell is represented by its
  midpoint on the logit scale. Mass below F_LOW is folded into f = 0 and mass above 1 − F_LOW into
  f = 1: no cohort we could sequence tells a frequency of 1 in 10^5 from zero.

A site's evidence is reduced once, before any spectrum is fitted, to

    site_loglik[i, k] = log P(reads of every sample at site i | population frequency = grid node k)
                      = Σ_j log Σ_g P(g | f_k, F_j) · L_ij(g)

with P(g | f, F) the genotype probability under inbreeding coefficient F (one per sample, held
fixed), and L_ij(g) sample j's likelihood of genotype g (0, 1 or 2 non-reference copies) from its
reads. Every fit and every score is then a computation on that matrix. Each row also carries a
weight: the number of real positions it stands for (sites without any non-reference read are
subsampled, and the kept ones weighted up).

The four spectrum versions compared:

- `pvc4`: the joint pre-pass's density — masses at 0 and 1 plus Beta(a, b) between.
- `theory`: a population-genetic shape polarised by the reference: masses at 0 and 1, plus
  between them  (1 − f)·f^(−γ) + ρ·(1 − f)^(1−γ), from a derived-allele density x^(−γ). The
  first term is the derived allele where the reference carries the ancestral one (chance 1 − x); the
  second is where the reference carries the derived allele (chance x), so the non-reference allele
  is the ancestral one, at frequency f = 1 − x, with density (1 − f)^(−γ)·(1 − f). With γ = 1 and
  ρ = 1 the sum is exactly 1/f, the neutral spectrum of a population whose reference is one of its
  own chromosomes. γ < 1 is a deficit of rare alleles (bottleneck, structure), γ > 1 an excess (growth);
  ρ > 1 says the reference carries more rare alleles than one of the population's own chromosomes
  would (a reference from elsewhere, or introgressed).
- `empirical`: one free weight per grid node, fitted by EM with a tiny pseudocount.
- `blend`: the same EM, with pseudocounts c · (a prior spectrum's weights) added to the soft counts,
  i.e. the posterior of a Dirichlet prior centred on the prior spectrum. c → 0 gives the empirical
  spectrum, c → ∞ the prior. c is chosen by an inner split of the training sites.
"""

import os

import numpy as np
from scipy.optimize import minimize
from scipy.special import expit, logit, logsumexp, gammaln

F_LOW = 1e-5
N_CELLS = int(os.environ.get("SFS_CELLS", 120))  # interior cells; SFS_CELLS=18 gives a 20-cell grid
SUB = 64  # sub-points per cell for the numeric integral of a density over the cell


def make_grid(n_cells=N_CELLS, f_low=F_LOW):
    z_edges = np.linspace(logit(f_low), logit(1 - f_low), n_cells + 1)
    z_mid = 0.5 * (z_edges[:-1] + z_edges[1:])
    nodes = np.concatenate([[0.0], expit(z_mid), [1.0]])
    # sub-points in each cell (logit scale) for integrating densities
    t = (np.arange(SUB) + 0.5) / SUB
    z_sub = z_edges[:-1, None] + (z_edges[1:] - z_edges[:-1])[:, None] * t[None, :]
    f_sub = expit(z_sub)
    dz = (z_edges[1:] - z_edges[:-1]) / SUB
    jac = f_sub * (1 - f_sub) * dz[:, None]  # df = f(1−f) dz
    return {"nodes": nodes, "f_sub": f_sub, "jac": jac, "n_cells": n_cells}


def genotype_probs(f, F):
    """P(g | f, F) for g = 0, 1, 2 non-reference copies. f: (K,), F: (N,) → (N, K, 3)."""
    f = np.asarray(f)[None, :]
    F = np.asarray(F)[:, None]
    p0 = (1 - f) ** 2 * (1 - F) + (1 - f) * F
    p1 = 2 * f * (1 - f) * (1 - F)
    p2 = f ** 2 * (1 - F) + f * F
    return np.stack([p0, p1, p2], axis=-1)


def site_loglik(gl, F, grid, chunk=None):
    """gl: (S, N, 3) log genotype likelihoods (any per-(site, sample) constant). → (S, K)."""
    S, N, _ = gl.shape
    chunk = chunk or max(20, 100000 // N)
    gp = genotype_probs(grid["nodes"], F).astype(np.float64)  # (N, K, 3)
    out = np.empty((S, len(grid["nodes"])))
    for s0 in range(0, S, chunk):
        g = gl[s0:s0 + chunk].astype(np.float64)
        g = g - g.max(axis=2, keepdims=True)
        lik = np.exp(g)  # (s, N, 3)
        # Σ_g P(g|f,F_j) L_ij(g) → (s, N, K)
        m = np.einsum("snz,nkz->snk", lik, gp)
        out[s0:s0 + chunk] = np.log(np.maximum(m, 1e-300)).sum(axis=1)
    return out


def per_sample_marginals(gl, F, grid):
    """log m_ij(f_k) for every site/sample/node: (S, N, K). Only for small problems."""
    g = gl - gl.max(axis=2, keepdims=True)
    gp = genotype_probs(grid["nodes"], F)
    return np.log(np.maximum(np.einsum("snz,nkz->snk", np.exp(g), gp), 1e-300))


def _sitewise_terms(grid):
    """P(g | f, F) = base + F·delta, linear in F: base is Hardy–Weinberg, delta the IBD branch minus it."""
    f = grid["nodes"]
    base = np.stack([(1 - f) ** 2, 2 * f * (1 - f), f ** 2], axis=-1)   # (K, 3)
    ibd = np.stack([1 - f, np.zeros_like(f), f], axis=-1)
    return base, ibd - base


def site_loglik_sitewise(gl, Fs, grid, chunk=None):
    """As site_loglik, with F per site and sample: Fs (S, N). → (S, K)."""
    S, N, _ = gl.shape
    chunk = chunk or max(20, 100000 // N)
    base, delta = _sitewise_terms(grid)
    out = np.empty((S, len(grid["nodes"])))
    for s0 in range(0, S, chunk):
        g = gl[s0:s0 + chunk].astype(np.float64)
        lik = np.exp(g - g.max(axis=2, keepdims=True))
        m = lik @ base.T + Fs[s0:s0 + chunk, :, None] * (lik @ delta.T)  # (s, N, K)
        out[s0:s0 + chunk] = np.log(np.maximum(m, 1e-300)).sum(axis=1)
    return out


def genotype_posteriors_sitewise(gl, Fs, grid, w, chunk=None):
    """As genotype_posteriors, with F per site and sample: Fs (S, N)."""
    S, N, _ = gl.shape
    chunk = chunk or max(20, 50000 // N)
    base, delta = _sitewise_terms(grid)
    lw = np.log(np.maximum(w, 1e-300))
    out = np.empty((S, N, 3))
    for s0 in range(0, S, chunk):
        g = gl[s0:s0 + chunk].astype(np.float64)
        lik = np.exp(g - g.max(axis=2, keepdims=True))
        Fc = Fs[s0:s0 + chunk, :, None]
        lm = np.log(np.maximum(lik @ base.T + Fc * (lik @ delta.T), 1e-300))  # (s, N, K)
        loo = lm.sum(axis=1, keepdims=True) - lm + lw[None, None, :]
        e = np.exp(loo - loo.max(axis=2, keepdims=True))                      # (s, N, K)
        prior_g = e @ base + Fc * (e @ delta)                                  # (s, N, 3)
        post = lik * prior_g
        out[s0:s0 + chunk] = post / post.sum(axis=2, keepdims=True)
    return out


# ---------------------------------------------------------------- spectra as grid weights

def _cell_masses(density_sub, grid):
    """density evaluated at the sub-points (cells, SUB) → mass per cell."""
    return (density_sub * grid["jac"]).sum(axis=1)


def _norm_masses(p_inv, p_fix, seg, cell_mass):
    tot = cell_mass.sum()
    cell = seg * cell_mass / tot if tot > 0 else np.zeros_like(cell_mass)
    return np.concatenate([[p_inv], cell, [p_fix]])


def _softmax3(u):
    v = np.concatenate([[0.0], u])
    v = np.exp(v - v.max())
    return v / v.sum()


def weights_pvc4(params, grid):
    """params: (u1, u2, log a, log b) → masses at 0, 1 and Beta(a, b) between."""
    seg, p_inv, p_fix = _softmax3(params[:2])
    a, b = np.exp(params[2]), np.exp(params[3])
    fs = grid["f_sub"]
    logd = (a - 1) * np.log(fs) + (b - 1) * np.log1p(-fs) - (gammaln(a) + gammaln(b) - gammaln(a + b))
    full = np.exp(logd)
    cell = _cell_masses(full, grid)
    # Beta mass outside [F_LOW, 1-F_LOW] folds into the point masses
    inside = cell.sum()
    from scipy.special import betainc
    lo = betainc(a, b, F_LOW)
    hi = 1 - betainc(a, b, 1 - F_LOW)
    rest = max(1e-300, lo + hi + inside)
    w = np.concatenate([[p_inv + seg * lo / rest], seg * cell / rest, [p_fix + seg * hi / rest]])
    return w / w.sum()


def weights_theory(params, grid):
    """params: (u1, u2, γ, log ρ) → masses at 0, 1 and (1−f) f^−γ + ρ (1−f)^(1−γ) between."""
    seg, p_inv, p_fix = _softmax3(params[:2])
    gamma, rho = params[2], np.exp(params[3])
    fs = grid["f_sub"]
    dens = (1 - fs) * fs ** (-gamma) + rho * (1 - fs) ** (1 - gamma)
    return _norm_masses(p_inv, p_fix, seg, _cell_masses(dens, grid))


def weights_beta_seed(alpha_ref, alpha_alt, grid):
    """The calling seed: f ~ Beta(alpha_alt, alpha_ref), no point masses (mass outside the cells
    folds into the end nodes)."""
    from scipy.special import betainc
    a, b = alpha_alt, alpha_ref
    edges_lo = np.concatenate([[0.0], [F_LOW]])
    z_edges = np.linspace(logit(F_LOW), logit(1 - F_LOW), grid["n_cells"] + 1)
    cdf = betainc(a, b, expit(z_edges))
    cell = np.diff(cdf)
    w = np.concatenate([[cdf[0]], cell, [1 - cdf[-1]]])
    w = np.maximum(w, 0)
    return w / w.sum()


def seed_from_pvc4(params, grid):
    """pvc's calling seed from its density: match E[f] and E[2f(1−f)] (ordinary_site_prior_moments
    §2, §6)."""
    w = weights_pvc4(params, grid)
    f = grid["nodes"]
    mean_f = (w * f).sum()
    het = (w * 2 * f * (1 - f)).sum()
    A = het / (2 * mean_f * (1 - mean_f) - het)
    return weights_beta_seed(A * (1 - mean_f), A * mean_f, grid), (A * (1 - mean_f), A * mean_f)


# ---------------------------------------------------------------- likelihood and fits

def total_loglik(w, L, mult):
    lw = np.log(np.maximum(w, 1e-300))
    return float((mult * logsumexp(L + lw[None, :], axis=1)).sum())


def fit_parametric(kind, L, mult, grid, starts=None):
    fn = {"pvc4": weights_pvc4, "theory": weights_theory}[kind]
    if starts is None:
        if kind == "pvc4":
            starts = [np.array([3.0, -3.0, np.log(0.1), np.log(1.0)]),
                      np.array([4.0, -2.0, np.log(0.3), np.log(0.3)]),
                      np.array([2.0, -4.0, np.log(0.05), np.log(2.0)])]
        else:
            starts = [np.array([3.0, -3.0, 1.0, 0.0]),
                      np.array([4.0, -2.0, 0.6, np.log(3.0)]),
                      np.array([2.0, -4.0, 1.3, np.log(0.3)])]
    bounds = ([(-20, 20), (-20, 20), (np.log(0.005), np.log(50)), (np.log(0.005), np.log(50))]
              if kind == "pvc4" else
              [(-20, 20), (-20, 20), (-1.0, 2.5), (np.log(1e-3), np.log(1e3))])
    best = None
    for x0 in starts:
        r = minimize(lambda x: -total_loglik(fn(x, grid), L, mult), x0, method="L-BFGS-B",
                     bounds=bounds, options={"maxiter": 400})
        if best is None or r.fun < best.fun:
            best = r
    return fn(best.x, grid), best.x


def fit_em(L, mult, prior_counts, w0=None, iters=2000, tol=1e-7):
    """EM for free node weights with pseudocounts `prior_counts` (K,) added to the soft counts."""
    K = L.shape[1]
    w = np.full(K, 1.0 / K) if w0 is None else w0.copy()
    prev = -np.inf
    Lmax = L.max(axis=1, keepdims=True)
    E = np.exp(L - Lmax)  # (S, K), stable
    for it in range(iters):
        num = E * w[None, :]
        den = num.sum(axis=1, keepdims=True)
        counts = (mult[:, None] * num / den).sum(axis=0)
        w = counts + prior_counts
        w = w / w.sum()
        ll = float((mult * (np.log(den[:, 0]) + Lmax[:, 0])).sum())
        if ll - prev < tol * abs(ll):
            break
        prev = ll
    return w


def fit_empirical(L, mult, grid):
    K = L.shape[1]
    return fit_em(L, mult, np.full(K, 1e-3))


def fit_blend(L, mult, prior_w, cs=(0.0, 10, 100, 1e3, 1e4, 1e5, 1e6), rng=None, return_c=False,
              split="random"):
    """Dirichlet prior centred on prior_w, strength c chosen by a two-fold split of these sites.

    split="alternate" takes every other row (rows in position order), the deterministic rule of the
    windowed-spectrum spec §3.4; "random" is the draw the research used until 2026-12-10."""
    S = L.shape[0]
    if split == "alternate":
        half = np.arange(S) % 2 == 0
    else:
        rng = np.random.default_rng(0) if rng is None else rng
        half = rng.random(S) < 0.5
    scores = []
    for c in cs:
        sc = 0.0
        for a_mask in (half, ~half):
            w = fit_em(L[a_mask], mult[a_mask], c * prior_w + 1e-3)
            sc += total_loglik(w, L[~a_mask], mult[~a_mask])
        scores.append(sc)
    c_best = cs[int(np.argmax(scores))]
    w = fit_em(L, mult, c_best * prior_w + 1e-3, w0=prior_w)
    return (w, c_best) if return_c else w


# ---------------------------------------------------------------- genotypes under a prior

def genotype_posteriors(gl, F, grid, w, chunk=None):
    """Posterior genotype of each sample at each site, under spectrum w, using every other sample at
    the site (the exact version of what calling's loop approximates). → (S, N, 3)."""
    S, N, _ = gl.shape
    chunk = chunk or max(20, 50000 // N)
    gp = genotype_probs(grid["nodes"], F)  # (N, K, 3)
    lw = np.log(np.maximum(w, 1e-300))
    out = np.empty((S, N, 3))
    for s0 in range(0, S, chunk):
        g = gl[s0:s0 + chunk]
        g = g - g.max(axis=2, keepdims=True)
        lik = np.exp(g)
        m = np.einsum("snz,nkz->snk", lik, gp)
        lm = np.log(np.maximum(m, 1e-300))
        tot = lm.sum(axis=1, keepdims=True)  # (s,1,K)
        loo = tot - lm + lw[None, None, :]  # (s,N,K): every other sample, and the prior
        loo = loo - loo.max(axis=2, keepdims=True)
        # P(g_j, data) ∝ L_j(g) Σ_k exp(loo_k) P(g | f_k, F_j)
        prior_g = np.einsum("snk,nkz->snz", np.exp(loo), gp)
        post = lik * prior_g
        out[s0:s0 + chunk] = post / post.sum(axis=2, keepdims=True)
    return out


# ---------------------------------------------------------------- likelihoods from read counts

def gl_from_counts(counts, multiplier):
    """Genotype log-likelihoods (sites, N, 3) from dump_psps.py's counts, every read's error
    probability multiplied by `multiplier` (one per sample). With ē = exp(Q/n)·m, the reads'
    geometric-mean error after the multiplier:
        ref/ref:  n_ref·ln(1 − ē_ref) + (Q_alt + n_alt·ln m − n_alt·ln 3) + other
        ref/alt:  n_ref·ln(½ − ē_ref/3) + n_alt·ln(½ − ē_alt/3) + other
        alt/alt:  n_alt·ln(1 − ē_alt) + (Q_ref + n_ref·ln m − n_ref·ln 3) + other
    with other = Q_other + n_other·ln m − n_other·ln 3."""
    nr, qr, na, qa, no, qo = (counts[..., i].astype(np.float64) for i in range(6))
    lm = np.log(np.asarray(multiplier, dtype=np.float64))[None, :]
    qr, qa, qo = qr + nr * lm, qa + na * lm, qo + no * lm
    er = np.clip(np.exp(np.where(nr > 0, qr / np.maximum(nr, 1), -10)), 1e-6, 0.75)
    ea = np.clip(np.exp(np.where(na > 0, qa / np.maximum(na, 1), -10)), 1e-6, 0.75)
    other = qo - no * np.log(3)
    g0 = nr * np.log1p(-er) + (qa - na * np.log(3)) + other
    g1 = nr * np.log(0.5 - er / 3) + na * np.log(0.5 - ea / 3) + other
    g2 = na * np.log1p(-ea) + (qr - nr * np.log(3)) + other
    gl = np.stack([g0, g1, g2], axis=-1)
    return gl - gl.max(axis=2, keepdims=True)


def read_calibration(params_toml, samples):
    """pvc's fitted error multipliers per sample, the error-prone share and multiplier, and its
    fitted density, from a params.toml. A sample with several read groups gets their mean."""
    import tomllib
    p = tomllib.load(open(params_toml, "rb"))
    rg_sample = {}
    def walk(x):
        if isinstance(x, dict):
            if "read_group" in x and "sample" in x:
                rg_sample[x["read_group"]] = x["sample"]
            for v in x.values():
                walk(v)
        elif isinstance(x, list):
            for v in x:
                walk(v)
    walk(p)
    bq = p["base_quality_calibration"]
    per, noisy = {}, {}
    for row in bq["by_read_group"]:
        s = rg_sample.get(row["read_group"])
        per.setdefault(s, []).append(row["error_probability_multiplier"]["value"])
        if "noisy_site_multiplier" in row:
            noisy.setdefault(s, []).append(row["noisy_site_multiplier"]["value"])
    mult = np.array([np.mean(per.get(s, [1.0])) for s in samples])
    # at an error-prone position the charge replaces the ordinary one (src/calling/likelihood/mod.rs
    # noisy_site_charged_error: the noisy multiplier times the reads' raw geometric-mean error)
    nmult = np.array([np.mean(noisy.get(s, [1.0])) for s in samples])
    share = bq.get("noisy_site_share", {}).get("value", 0.0)
    return {"multiplier": mult, "noisy_multiplier": nmult, "noisy_share": share,
            "density": p.get("ordinary_site_prior", {}).get("fitted_density")}


def load_cohort(npz, params_toml=None):
    """A cohort's arrays. From a simulation or an emission file: `gl` as stored. From dump_psps.py:
    `gl` built from the counts with pvc's per-sample multipliers, plus `gl_noisy` for the
    error-prone class and its share (both from params_toml; without it, multipliers of 1 and no
    error-prone class)."""
    d = dict(np.load(npz, allow_pickle=False))
    if "counts" in d:
        samples = list(d["samples"])
        cal = read_calibration(params_toml, samples) if params_toml else {
            "multiplier": np.ones(len(samples)), "noisy_multiplier": np.ones(len(samples)),
            "noisy_share": 0.0, "density": None}
        c = d.pop("counts")
        d["gl"] = np.concatenate([gl_from_counts(c[i:i + 200000], cal["multiplier"]).astype(np.float32)
                                  for i in range(0, len(c), 200000)])
        if cal["noisy_share"] > 0:
            d["gl_noisy"] = np.concatenate([gl_from_counts(c[i:i + 200000], cal["noisy_multiplier"]).astype(np.float32)
                                            for i in range(0, len(c), 200000)])
        d["noisy_share"] = cal["noisy_share"]
        d["pvc_density"] = cal["density"]
    return d


def site_loglik_mixture(d, F, grid, rows=None):
    """site_loglik, with each position an ordinary one (share 1 − s) or an error-prone one (share s)
    when the cohort carries an error-prone class: the class is shared by every sample at the
    position, as in pvc's fit."""
    gl = d["gl"] if rows is None else d["gl"][rows]
    L = site_loglik(gl, F, grid)
    s = float(d.get("noisy_share", 0.0) or 0.0)
    if s > 0 and "gl_noisy" in d:
        gn = d["gl_noisy"] if rows is None else d["gl_noisy"][rows]
        L = np.logaddexp(np.log1p(-s) + L, np.log(s) + site_loglik(gn, F, grid))
    return L
