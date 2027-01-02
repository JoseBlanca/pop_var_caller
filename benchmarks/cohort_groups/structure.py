"""Genetic groups from genotype likelihoods: the methods compared in
doc/devel/reports/cohort_groups_2026-12-08.md.

Input everywhere: `L`, an array (sites, samples, 3) of genotype likelihoods for 0, 1 and 2 copies
of the alternative allele, each (site, sample) scaled so its largest value is 1. A sample with no
reads at a site has (1, 1, 1). Nothing here calls a genotype.

Methods:
- `pooled_frequencies`: one allele frequency a site over the whole cohort (EM), what pvc uses today.
- `covariance`: the samples' genetic covariance from posterior expected allele copies, with the
  diagonal corrected for genotype uncertainty (PCAngsd's estimator).
- `pcangsd`: PCAngsd's iteration (Meisner & Albrechtsen 2018) -- each sample's own allele frequency
  at each site, from a K-axis fit to the expected copies, recomputed against those frequencies.
- `axes_*`: three tests for how many axes are real.
- `admixture`: NGSadmix's EM (Skotte et al. 2013) -- soft membership in G groups from likelihoods.
- `hard_groups`: k-means on the leading axes.
- `loo_*`: each representation's frequency for a sample, with that sample left out.
- `inbreeding_against`: a sample's homozygote excess against given frequencies (maximum likelihood).
"""

import numpy as np

EPS = 1e-4


# ---------------------------------------------------------------- likelihoods and posteriors

def likelihoods_from_counts(ref, alt, error=0.01 / 3):
    """Genotype likelihoods from read counts, each read wrong with chance `error` (towards this
    alternative allele). Returns (sites, samples, 3) scaled to a maximum of 1."""
    q = np.array([error, 0.5, 1 - error])
    logl = (alt[..., None] * np.log(q) + ref[..., None] * np.log1p(-q))
    logl -= logl.max(axis=-1, keepdims=True)
    return np.exp(logl)


def hwe_prior(p, F=None):
    """Genotype prior at frequency p (any shape) with inbreeding F (broadcastable)."""
    p = np.clip(p, EPS, 1 - EPS)
    q = 1 - p
    if F is None:
        return np.stack([q * q, 2 * p * q, p * p], axis=-1)
    return np.stack([q * q * (1 - F) + q * F, 2 * p * q * (1 - F), p * p * (1 - F) + p * F], axis=-1)


def posterior(L, p, F=None):
    post = L * hwe_prior(p, F)
    post /= post.sum(axis=-1, keepdims=True)
    return post


def dosage(post):
    return post[..., 1] + 2 * post[..., 2]


def pooled_frequencies(L, iters=100, tol=1e-6, weights=None):
    """EM for one frequency a site from every sample's likelihoods. `weights` (samples,) restricts
    or weights the samples (a hard or soft group)."""
    S, N, _ = L.shape
    w = np.ones(N) if weights is None else weights
    wsum = w.sum()
    het = L[..., 1]
    p = np.clip((het * 0.5 + L[..., 2]) @ w / np.maximum((L.sum(-1) * 0 + 1) @ w, 1e-12) / 1.5, 0.05, 0.95)
    for _ in range(iters):
        e = dosage(posterior(L, p[:, None]))
        new = (e @ w) / (2 * wsum)
        if np.max(np.abs(new - p)) < tol:
            p = new
            break
        p = new
    return np.clip(p, 0, 1)


# ---------------------------------------------------------------- covariance and PCAngsd

def covariance(L, Pi, f):
    """Genetic covariance between samples (N x N). `Pi` is the prior frequency used for the
    posterior (sites x samples, or sites x 1); `f` the centring frequency (sites,).
    Off-diagonal: mean over sites of standardised expected copies' products. Diagonal: the
    expected squared deviation, which keeps the genotype uncertainty (PCAngsd's correction)."""
    post = posterior(L, Pi)
    e = dosage(post)
    e2 = post[..., 1] + 4 * post[..., 2]
    sd = np.sqrt(2 * f * (1 - f))[:, None]
    X = (e - 2 * f[:, None]) / sd
    C = X.T @ X / L.shape[0]
    d = ((e2 - 4 * f[:, None] * e + 4 * (f * f)[:, None]) / sd**2).mean(axis=0)
    np.fill_diagonal(C, d)
    return C, X


def _leading(C, K):
    w, v = np.linalg.eigh(C)
    order = np.argsort(w)[::-1]
    return w[order][:K], v[:, order][:, :K]


def pcangsd(L, f, K, iters=100, tol=1e-5):
    """PCAngsd's individual allele frequencies with K axes. Returns (Pi sites x samples, C, eigvals,
    eigvecs, iterations). K = 0 gives the pooled frequency for everyone."""
    S, N, _ = L.shape
    if K == 0:
        Pi = np.repeat(f[:, None], N, axis=1)
        C, _ = covariance(L, f[:, None], f)
        w, v = _leading(C, min(10, N))
        return Pi, C, w, v, 0
    sd = np.sqrt(2 * f * (1 - f))[:, None]
    e = dosage(posterior(L, f[:, None]))
    V_old = None
    it = 0
    for it in range(1, iters + 1):
        X = (e - 2 * f[:, None]) / sd
        G = X.T @ X
        w, V = _leading(G, K)
        Xhat = (X @ V) @ V.T
        Pi = np.clip(f[:, None] + Xhat * sd / 2, EPS, 1 - EPS)
        e = dosage(posterior(L, Pi))
        if V_old is not None:
            # compare subspaces, not signs
            diff = np.sqrt(np.mean((np.abs(V) - np.abs(V_old)) ** 2))
            if diff < tol:
                break
        V_old = V
    C, _ = covariance(L, Pi, f)
    w, v = _leading(C, min(10, N))
    return Pi, C, w, v, it


# ---------------------------------------------------------------- how many axes

def offdiagonal(C):
    D = C.copy()
    np.fill_diagonal(D, 0.0)
    return D


def axes_wigner(C, margin=1.5):
    """The rule on branch pop-structure: eigenvalues of C with a zero diagonal above
    margin * 2 s sqrt(N), s the off-diagonal spread (Wigner's semicircle edge)."""
    D = offdiagonal(C)
    N = len(D)
    iu = np.triu_indices(N, 1)
    s = np.std(D[iu])
    w = np.sort(np.linalg.eigvalsh(D))[::-1]
    return int(np.sum(w > margin * 2 * s * np.sqrt(N))), w


# Tracy-Widom (order 1) upper critical values
TW_CRIT = {0.05: 0.9794, 0.01: 2.0234, 0.001: 3.2730}


def axes_tracy_widom(X, alpha=0.01, max_axes=10):
    """Patterson, Price & Reich 2006 (EIGENSOFT twstats): successive Tracy-Widom tests on the
    eigenvalues of the sample covariance, with the effective number of markers estimated from the
    eigenvalues themselves. X is the (sites x samples) matrix of standardised expected copies; the
    samples' mean at each site is removed, so the rank is N-1."""
    N = X.shape[1]
    Xc = X - X.mean(axis=1, keepdims=True)
    lam = np.sort(np.linalg.eigvalsh(Xc.T @ Xc / X.shape[0]))[::-1][: N - 1]
    lam = np.maximum(lam, 0)
    k = 0
    stats = []
    m = N - 1
    while k < min(max_axes, m - 2):
        l = lam[k:]
        mm = m - k
        s1, s2 = l.sum(), (l**2).sum()
        # effective number of markers from the first two moments of a Wishart spectrum
        n_eff = (mm + 1) * s1**2 / (mm * s2 - s1**2)
        mu = (np.sqrt(n_eff - 1) + np.sqrt(mm)) ** 2 / n_eff
        sig = (np.sqrt(n_eff - 1) + np.sqrt(mm)) / n_eff * (1 / np.sqrt(n_eff - 1) + 1 / np.sqrt(mm)) ** (1 / 3)
        x = (mm * l[0] / s1 - mu) / sig
        stats.append(x)
        if x < TW_CRIT[alpha]:
            break
        k += 1
    return k, stats


def simulate_null_counts(rng, depth, Pi, F, error):
    """Read counts at each sample's observed depth, genotypes drawn from Pi with each sample's F."""
    S, N = depth.shape
    p = np.clip(Pi, EPS, 1 - EPS)
    auto = rng.random((S, N)) < F[None, :]
    a1 = rng.random((S, N)) < p
    a2 = np.where(auto, a1, rng.random((S, N)) < p)
    g = a1.astype(int) + a2.astype(int)
    q = np.where(g == 0, error, np.where(g == 1, 0.5, 1 - error))
    alt = rng.binomial(depth, q)
    return depth - alt, alt


def edge_ratio(w, k):
    """The (k+1)-th eigenvalue over the spread of the eigenvalues below it: scale-free, so a null
    whose overall noise level is a little off still calibrates the test."""
    return w[k] / np.sqrt(np.mean(w[k + 1:] ** 2))


def axes_bootstrap(L, depth, f, error, F=None, max_axes=6, reps=19, alpha=0.05, seed=1,
                   pseudo_copies=4.0):
    """Sequential parametric bootstrap. To test axis k+1: fit k+1 groups by maximum likelihood
    (NGSadmix, `admixture`), simulate cohorts from that fit at each sample's own read depth at each
    site and with each sample's F, and ask whether the observed (k+1)-th eigenvalue of the
    covariance (zero diagonal, so excess homozygosity does not enter it) exceeds all but alpha of the
    simulated ones. The null is a maximum-likelihood fit because PCAngsd's frequencies are shrunk
    towards the cohort mean at low depth, which makes a null drawn from them too quiet."""
    rng = np.random.default_rng(seed)
    N = L.shape[1]
    F = np.zeros(N) if F is None else F

    def spectrum(Lx):
        fx = pooled_frequencies(Lx)
        keep = (fx > 0.05) & (fx < 0.95)
        C, _ = covariance(Lx[keep], fx[keep, None], fx[keep])
        w, v = np.linalg.eigh(offdiagonal(C))
        o = np.argsort(w)[::-1]
        return w[o], v[:, o]

    w_obs, v_obs = spectrum(L)
    keep = (f > 0.05) & (f < 0.95)
    detail = []
    for k in range(max_axes):
        if k == 0:
            Pi = np.repeat(f[keep, None], N, 1)
        else:
            lab = kmeans(v_obs[:, :k] * np.sqrt(np.maximum(w_obs[:k], 0)), k + 1)
            Q0 = np.full((N, k + 1), 0.02)
            Q0[np.arange(N), lab] = 1
            Q0 /= Q0.sum(1, keepdims=True)
            Q, Fr, _ = admixture(L[keep], k + 1, Q0=Q0, iters=200)
            # maximum-likelihood group frequencies are pushed towards 0 and 1 at low depth, which
            # leaves the null too little genotype noise; pull them towards the cohort frequency by
            # a few pseudo-copies, weighted by each group's expected copies
            copies = 2 * Q.sum(0)[None, :]
            Fr = (Fr * copies + pseudo_copies * f[keep, None]) / (copies + pseudo_copies)
            Pi = Fr @ Q.T
        nulls = []
        for _ in range(reps):
            r, a = simulate_null_counts(rng, depth[keep], Pi, F, error)
            nulls.append(spectrum(likelihoods_from_counts(r, a, error))[0][k])
        nulls = np.array(nulls)
        obs = w_obs[k]
        pval = (1 + np.sum(nulls >= obs)) / (reps + 1)
        detail.append((k + 1, float(obs), float(np.median(nulls)), float(nulls.max()), pval))
        if pval > alpha:
            return k, detail
    return max_axes, detail


def axes_split_half(L, f, max_axes=6, groups_of_sites=None, min_corr=0.9):
    """Axis k is kept if the sample scores on it, computed from two disjoint halves of the sites,
    agree (|correlation| >= min_corr after matching axes). Halves: alternate sites, or two site
    groups given (e.g. odd and even chromosomes, to keep linked sites together)."""
    S = L.shape[0]
    if groups_of_sites is None:
        groups_of_sites = np.arange(S) % 2
    scores = []
    for h in (0, 1):
        m = groups_of_sites == h
        C, _ = covariance(L[m], f[m, None], f[m])
        _, v = _leading(offdiagonal(C), max_axes)
        scores.append(v)
    a, b = scores
    corr = np.abs(a.T @ b)  # unit vectors
    k = 0
    cors = []
    for j in range(max_axes):
        c = corr[j, j]
        cors.append(float(c))
        if c < min_corr:
            break
        k += 1
    return k, cors


# ---------------------------------------------------------------- groups

def kmeans(Y, G, seed=0, starts=20, iters=100):
    rng = np.random.default_rng(seed)
    best = None
    for _ in range(starts):
        cen = Y[rng.choice(len(Y), G, replace=False)]
        for _ in range(iters):
            d = ((Y[:, None, :] - cen[None]) ** 2).sum(-1)
            lab = d.argmin(1)
            new = np.array([Y[lab == g].mean(0) if np.any(lab == g) else cen[g] for g in range(G)])
            if np.allclose(new, cen):
                break
            cen = new
        sse = ((Y - cen[lab]) ** 2).sum()
        if best is None or sse < best[0]:
            best = (sse, lab.copy())
    return best[1]


def hard_groups(eigvals, eigvecs, K, seed=0):
    if K == 0:
        return np.zeros(eigvecs.shape[0], dtype=int)
    Y = eigvecs[:, :K] * np.sqrt(np.maximum(eigvals[:K], 0))
    return kmeans(Y, K + 1, seed=seed)


def admixture(L, G, Q0=None, iters=500, tol=1e-6, seed=0):
    """NGSadmix (Skotte, Korneliussen & Albrechtsen 2013): Pi[s,i] = sum_g Q[i,g] Fr[s,g], fitted
    to the genotype likelihoods by EM. Returns (Q samples x G, Fr sites x G, log-likelihood)."""
    S, N, _ = L.shape
    rng = np.random.default_rng(seed)
    Q = rng.dirichlet(np.ones(G), N) if Q0 is None else Q0.copy()
    Fr = rng.uniform(0.1, 0.9, (S, G))
    ll_old = -np.inf
    for _ in range(iters):
        Pi = np.clip(Fr @ Q.T, EPS, 1 - EPS)
        post = posterior(L, Pi)
        e = dosage(post)
        a = (Q[None, :, :] * Fr[:, None, :]) / Pi[..., None]           # alt copy from group g
        b = (Q[None, :, :] * (1 - Fr[:, None, :])) / (1 - Pi)[..., None]  # ref copy from group g
        A = e[..., None] * a
        B = (2 - e)[..., None] * b
        Fr = np.clip(A.sum(1) / (A.sum(1) + B.sum(1)), EPS, 1 - EPS)
        Q = (A + B).sum(0) / (2 * S)
        Q /= Q.sum(1, keepdims=True)
        ll = np.log((L * hwe_prior(np.clip(Fr @ Q.T, EPS, 1 - EPS))).sum(-1)).sum()
        if ll - ll_old < tol * abs(ll):
            break
        ll_old = ll
    return Q, Fr, ll


# ---------------------------------------------------------------- leave-one-out frequencies

def loo_pooled(e, labels=None):
    """Each sample's frequency from the others' expected copies (all, or its own hard group)."""
    S, N = e.shape
    if labels is None:
        labels = np.zeros(N, dtype=int)
    out = np.empty_like(e)
    for g in np.unique(labels):
        m = labels == g
        tot = e[:, m].sum(1, keepdims=True)
        n = m.sum()
        out[:, m] = (tot - e[:, m]) / (2 * max(n - 1, 1)) if n > 1 else tot / 2
    return np.clip(out, EPS, 1 - EPS)


def loo_continuous(e, V):
    """The per-site straight line through the samples' axis coordinates V (N x K), evaluated at each
    sample with that sample left out (hat-matrix identity). Also returns each sample's leverage."""
    N = e.shape[1]
    D = np.column_stack([np.ones(N), V])
    H = D @ np.linalg.pinv(D)
    h = np.diag(H)
    yhat = e @ H.T
    loo = (yhat - h[None, :] * e) / (1 - h[None, :])
    return np.clip(loo / 2, EPS, 1 - EPS), h


def loo_admixture(e, Q, Fr):
    """Group frequencies re-estimated without the sample (one M-step), mixed by its Q."""
    Pi = np.clip(Fr @ Q.T, EPS, 1 - EPS)
    a = (Q[None] * Fr[:, None]) / Pi[..., None]
    b = (Q[None] * (1 - Fr[:, None])) / (1 - Pi)[..., None]
    A = e[..., None] * a
    B = (2 - e)[..., None] * b
    At, Bt = A.sum(1), B.sum(1)
    Fl = (At[:, None, :] - A) / np.maximum(At[:, None, :] - A + Bt[:, None, :] - B, 1e-9)
    return np.clip((Fl * Q[None]).sum(-1), EPS, 1 - EPS)


# ---------------------------------------------------------------- inbreeding against frequencies

def inbreeding_against(L, P, grid=np.linspace(0, 1, 201), keep=None):
    """Each sample's F maximising its likelihood with prior HWE(P[:, i], F). Negative F (more
    heterozygous than predicted) is allowed down to -0.3 where the prior stays valid."""
    S, N, _ = L.shape
    grid = np.concatenate([np.linspace(-0.3, 0, 31)[:-1], grid])
    out = np.empty(N)
    for i in range(N):
        Li = L[:, i] if keep is None else L[keep, i]
        Pi = P[:, i] if keep is None else P[keep, i]
        Pi = np.clip(Pi, EPS, 1 - EPS)
        best, bestF = -np.inf, 0
        for F in grid:
            pr = hwe_prior(Pi, F)
            if np.any(pr < 0):
                continue
            ll = np.log((Li * pr).sum(-1)).sum()
            if ll > best:
                best, bestF = ll, F
        out[i] = bestF
    return out


def adjusted_rand(a, b):
    from math import comb
    a = np.asarray(a); b = np.asarray(b)
    ua, ia = np.unique(a, return_inverse=True)
    ub, ib = np.unique(b, return_inverse=True)
    M = np.zeros((len(ua), len(ub)), dtype=int)
    np.add.at(M, (ia, ib), 1)
    sc = sum(comb(int(x), 2) for x in M.ravel())
    sa = sum(comb(int(x), 2) for x in M.sum(1))
    sb = sum(comb(int(x), 2) for x in M.sum(0))
    n = comb(len(a), 2)
    exp = sa * sb / n if n else 0
    mx = (sa + sb) / 2
    return 1.0 if mx == exp else (sc - exp) / (mx - exp)
