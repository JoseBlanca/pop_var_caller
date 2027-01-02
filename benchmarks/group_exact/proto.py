"""The exact leave-one-out posterior for a cohort split into genetic groups: a Python prototype.

    uv run --no-project --with numpy --with scipy python proto.py <fst> <depth> [seed]

**The model (two levels, Balding–Nichols).** A site has one ancestral frequency p0, whose prior is
the run's seed, Beta(α_alt, α_ref). Each group g draws its own frequency around it,

    p_g | p0  ~  Beta(p0 (1 − f_g) / f_g, (1 − p0)(1 − f_g) / f_g),     f_g the group's F_ST,

independently of the other groups. A sample wholly in group g has its genotype prior from p_g at its
own inbreeding coefficient. Given p0 the groups are independent, so every integral is a pair of
one-frequency integrals: over p_g inside, over p0 outside.

**Leave-one-out, exact for a sample wholly in one group.** With G_g(p) = Σ_{j in g} log m_j(p),
the log evidence of group g's samples at group frequency p, and I_g(p0) = log ∫ T(p | p0) e^{G_g(p)}
dp, sample i in group g has the prior weight over its group's frequency

    R_g(p) + G_g(p) − log m_i(p),     R_g(p) = log ∫ w0(p0) e^{Σ_{h≠g} I_h(p0)} T(p | p0) dp0,

and R_g is the same for every sample of the group: the cost per sample is that of the one-group
exact posterior.

**A sample with shares in several groups is approximated twice.**
- As evidence for the others, it adds Q_ig · log m_i(p) to each group g (its likelihood tempered by
  its share): exact for share 0 or 1.
- For its own call, the genotype prior needs only E[π] and E[π²] of its frequency π = Σ_g Q_g p_g
  (the prior is quadratic in π), and those come exactly from each group's moments given p0, with
  its own tempered evidence taken off, averaged over p0.

Compared, at the same seed, true shares and true inbreeding coefficients:
- `loop_groups`: calling's frequency loop with the group-weighted cohort term and the pull of 10
  chromosomes towards the cohort (src/calling/genotype_prior/group_cohort.rs), pvc's rules for
  stopping and for samples with no reads; what pvc did before split cohorts were refused.
- `exact_pooled`: the exact posterior with the cohort as one group (the refusal's suggested escape).
- `exact_groups`: the model above, at the true F_ST.

Data: `benchmarks/cohort_groups/glsim.py` (read counts, Balding–Nichols groups), groups of 24, 16
and 10 pure samples, half of each inbred at F = 0.97, plus three outbred samples admixed half and
half between each pair of groups; and as many positions with no variant, which stand for 99 times
as many (one variable position in a hundred).
"""

import json
import os
import sys
import time

import numpy as np
from scipy.optimize import minimize
from scipy.special import betainc, expit, logit, logsumexp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "cohort_groups"))
sys.path.insert(0, os.path.join(HERE, "..", "sfs_shape"))
import glsim  # noqa: E402
import sfslib as sl  # noqa: E402

PULL = 10.0
ERROR = 0.01
NON_VARIABLE_PER_VARIABLE = 99
CHUNK = int(os.environ.get("GE_CHUNK", 400))


# ---------------------------------------------------------------- data

def cohort(fst, depth, seed, m_var, m_non):
    groups = [24, 16, 10]
    admixed = [(1, [0.5, 0.5, 0.0]), (1, [0.5, 0.0, 0.5]), (1, [0.0, 0.5, 0.5])]
    n_pure = sum(groups)
    F = np.zeros(n_pure + 3)
    start = 0
    for n in groups:
        F[start:start + n // 2] = 0.97
        start += n
    sim = glsim.simulate(groups, fst, m=m_var, depth=depth, error=ERROR, inbred=F, admixed=admixed,
                         seed=seed)
    rng = np.random.default_rng(seed + 1000)
    N = len(F)
    d = rng.poisson(depth, (m_non, N))
    alt = rng.binomial(d, ERROR / 3)
    ref = np.concatenate([sim["ref"], d - alt])
    alt = np.concatenate([sim["alt"], alt])
    truth = np.concatenate([sim["g"], np.zeros((m_non, N), dtype=np.int8)])
    weight = np.concatenate([np.ones(m_var), np.full(m_non, NON_VARIABLE_PER_VARIABLE * m_var / m_non)])
    q = np.array([ERROR / 3, 0.5, 1 - ERROR / 3])
    gl = alt[..., None] * np.log(q) + ref[..., None] * np.log1p(-q)
    gl -= gl.max(axis=2, keepdims=True)
    cls = np.array(["inbred" if f > 0 else "outbred" for f in F[:n_pure]] + ["admixed"] * 3)
    return dict(gl=gl, truth=truth, weight=weight, F=F, Q=sim["Q"], cls=cls, variable=np.arange(len(truth)) < m_var)


def fit_seed(gl, F, weight, grid):
    """The seed: Beta(α_alt, α_ref) maximising the weighted one-group marginal likelihood."""
    L = sl.site_loglik(gl, F, grid)

    def nll(x):
        w = sl.weights_beta_seed(np.exp(x[0]), np.exp(x[1]), grid)
        return -(weight * logsumexp(L + np.log(np.maximum(w, 1e-300))[None, :], axis=1)).sum()

    best = minimize(nll, x0=np.log([1.0, 0.01]), method="Nelder-Mead", options=dict(xatol=1e-4, fatol=1e-3))
    return float(np.exp(best.x[0])), float(np.exp(best.x[1]))


# ---------------------------------------------------------------- the loop with groups

def loop_groups(gl, F, Q, seed, threshold=1e-3, max_passes=50):
    """Calling's loop with the group cohort term (group_cohort.rs) at a two-allele diploid site."""
    a_ref, a_alt = seed
    lik = np.exp(gl - gl.max(axis=2, keepdims=True))
    has = np.ptp(gl, axis=2) > 0  # (S, N)
    post = lik / lik.sum(axis=2, keepdims=True)
    Fb = F[None, :]
    m = 2.0
    informative = np.maximum(1, has.sum(axis=1))
    Ng = Q.sum(axis=0) * m  # (G,)
    n_i = (Q * (Ng[None, :] - Q * m)).sum(axis=1)  # (N,)
    Ntot = len(F) * m
    w_i = n_i / (n_i + PULL)
    pull_w = n_i * PULL / (n_i + PULL)

    def e_step(post):
        e_alt = (post[:, :, 1] + 2 * post[:, :, 2]) * has  # (S, N)
        e_ref = 2 * has - e_alt
        out = []
        for e in (e_ref, e_alt):
            Cg = e @ Q  # (S, G)
            grp = (Cg[:, None, :] - Q[None] * e[:, :, None]) * Q[None]  # (S, N, G)
            own_groups = grp.sum(axis=2)
            pooled = (e.sum(axis=1, keepdims=True) - e) / (Ntot - m)
            out.append(np.maximum(0.0, w_i[None] * own_groups + pull_w[None] * pooled))
        ar = a_ref + out[0]
        aa = a_alt + out[1]
        A = ar + aa
        d = A * (A + 1)
        p0 = (1 - Fb) * ar * (ar + 1) / d + Fb * ar / A
        p1 = (1 - Fb) * 2 * ar * aa / d
        p2 = (1 - Fb) * aa * (aa + 1) / d + Fb * aa / A
        new = lik * np.stack([p0, p1, p2], axis=-1)
        return new / new.sum(axis=2, keepdims=True)

    active = np.ones(len(gl), dtype=bool)
    for _ in range(max_passes):
        new = e_step(post)
        alt_old = ((post[:, :, 1] + 2 * post[:, :, 2]) * has).sum(axis=1)
        alt_new = ((new[:, :, 1] + 2 * new[:, :, 2]) * has).sum(axis=1)
        moved = np.abs(alt_new - alt_old) / (2 * informative)
        post = np.where(active[:, None, None], new, post)
        active &= ~(moved < threshold)
        if not active.any():
            break
    return e_step(post)


# ---------------------------------------------------------------- the two-level exact posterior

def transition(grid, fst):
    """log T[k0, k]: Balding–Nichols cell masses of the group frequency given the ancestral node."""
    nodes = grid["nodes"]
    K = len(nodes)
    z_edges = np.linspace(logit(sl.F_LOW), logit(1 - sl.F_LOW), grid["n_cells"] + 1)
    edges = expit(z_edges)
    T = np.zeros((K, K))
    c = (1 - fst) / fst
    for k0, p0 in enumerate(nodes):
        if p0 <= 0:
            T[k0, 0] = 1
        elif p0 >= 1:
            T[k0, -1] = 1
        else:
            cdf = betainc(p0 * c, (1 - p0) * c, edges)
            T[k0] = np.concatenate([[cdf[0]], np.diff(cdf), [1 - cdf[-1]]])
    T = np.maximum(T, 0)
    T /= T.sum(axis=1, keepdims=True)
    return np.log(np.maximum(T, 1e-300))


def log_matmul(a, logM):
    """log(exp(a) @ exp(logM)) for a (..., K0) and logM (K0, K)."""
    am = a.max(axis=-1, keepdims=True)
    Mm = logM.max(axis=0, keepdims=True)
    return np.log(np.maximum(np.exp(a - am) @ np.exp(logM - Mm), 1e-300)) + am + Mm


def exact_groups(gl, F, Q, seed, grid, fst_by_group, pure_share=0.999):
    nodes = grid["nodes"]
    K = len(nodes)
    G = Q.shape[1]
    lw0 = np.log(np.maximum(sl.weights_beta_seed(seed[0], seed[1], grid), 1e-300))
    logT = [transition(grid, f) for f in fst_by_group]
    gp = sl.genotype_probs(nodes, F)  # (N, K, 3)
    home = Q.argmax(axis=1)
    pure = Q.max(axis=1) >= pure_share
    out = np.empty(gl.shape)
    for s0 in range(0, len(gl), CHUNK):
        g = gl[s0:s0 + CHUNK]
        lik = np.exp(g - g.max(axis=2, keepdims=True))
        lm = np.log(np.maximum(np.einsum("snz,nkz->snk", lik, gp), 1e-300))  # (s, N, K)
        Gg = np.einsum("snk,ng->sgk", lm, Q)  # tempered group evidence (s, G, K)
        I = np.stack([log_matmul(Gg[:, h], logT[h].T) for h in range(G)], axis=1)  # (s, G, K0)
        Itot = I.sum(axis=1)
        post = np.empty(g.shape)
        for grp in range(G):
            R = log_matmul(lw0[None] + Itot - I[:, grp], logT[grp])  # (s, K)
            members = np.flatnonzero(pure & (home == grp))
            lW = R[:, None, :] + Gg[:, grp][:, None, :] - lm[:, members]  # (s, n, K)
            lW -= lW.max(axis=2, keepdims=True)
            prior = np.einsum("snk,nkz->snz", np.exp(lW), gp[members])
            post[:, members] = lik[:, members] * prior
        for i in np.flatnonzero(~pure):
            q = Q[i]
            Ii, M1, M2 = [], [], []
            for h in range(G):
                Gh = Gg[:, h] - q[h] * lm[:, i]
                Gm = Gh.max(axis=1, keepdims=True)
                e = np.exp(Gh - Gm)  # (s, K)
                T = np.exp(logT[h])  # (K0, K)
                Z = e @ T.T
                M1.append((e * nodes) @ T.T / np.maximum(Z, 1e-300))
                M2.append((e * nodes ** 2) @ T.T / np.maximum(Z, 1e-300))
                Ii.append(np.log(np.maximum(Z, 1e-300)) + Gm)
            W = lw0[None] + sum(Ii)
            W = np.exp(W - W.max(axis=1, keepdims=True))
            W /= W.sum(axis=1, keepdims=True)
            mean = sum(q[h] * M1[h] for h in range(G))
            sq = mean ** 2 - sum(q[h] ** 2 * M1[h] ** 2 for h in range(G)) + sum(q[h] ** 2 * M2[h] for h in range(G))
            Ep = (W * mean).sum(axis=1)
            Ep2 = (W * sq).sum(axis=1)
            f = F[i]
            prior = np.stack([(1 - f) * (1 - 2 * Ep + Ep2) + f * (1 - Ep), (1 - f) * 2 * (Ep - Ep2),
                              (1 - f) * Ep2 + f * Ep], axis=1)
            post[:, i] = lik[:, i] * prior
        out[s0:s0 + CHUNK] = post / post.sum(axis=2, keepdims=True)
    return out


# ---------------------------------------------------------------- scoring

def score(post, d):
    call = post.argmax(axis=2)
    t, var, w = d["truth"], d["variable"], d["weight"]
    rows = {}
    for cls in ("outbred", "inbred", "admixed"):
        s = d["cls"] == cls
        tv, cv = t[var][:, s], call[var][:, s]
        cn = call[~var][:, s]
        rows[cls] = dict(
            true_het=int((tv == 1).sum()),
            het_found=int(((tv == 1) & (cv == 1)).sum()),
            false_het=int(((cv == 1) & (tv != 1)).sum()),
            wrong_at_variant=int(((tv > 0) & (cv != tv)).sum()),
            true_variant=int((tv > 0).sum()),
            false_variant_per_million=float(1e6 * (((cn > 0) * w[~var][:, None]).sum())
                                            / (w[~var].sum() * s.sum())),
        )
    return rows


def fitted_shares(d, G, seed, markers=5000):
    """Each sample's shares, fitted as pvc fits them: NGSadmix's EM on the likelihoods of a few
    thousand variable positions (benchmarks/cohort_groups/structure.py), groups put back in the
    simulation's order by their overlap with the true shares (the order carries no meaning)."""
    import structure
    from itertools import permutations
    rows = np.flatnonzero(d["variable"])
    rows = rows[np.linspace(0, len(rows) - 1, min(markers, len(rows))).astype(int)]
    L = np.exp(d["gl"][rows])
    Q, _, _ = structure.admixture(L, G, seed=seed)
    best = max(permutations(range(G)), key=lambda perm: (Q[:, list(perm)] * d["Q"]).sum())
    return Q[:, list(best)]


def main():
    fst, depth = float(sys.argv[1]), float(sys.argv[2])
    seed = int(sys.argv[3]) if len(sys.argv) > 3 else 7
    m_var = int(os.environ.get("GE_VAR", 20000))
    m_non = int(os.environ.get("GE_NON", 20000))
    d = cohort(fst, depth, seed, m_var, m_non)
    grid = sl.make_grid()
    t0 = time.time()
    s = fit_seed(d["gl"], d["F"], d["weight"], grid)
    result = dict(fst=fst, depth=depth, seed=seed, seed_ref_alt=s, arms={}, seconds={})
    print(f"F_ST {fst}, {depth}x, seed (α_ref, α_alt) = ({s[0]:.4g}, {s[1]:.4g}), fitted in {time.time() - t0:.0f} s",
          flush=True)
    Q = d["Q"]
    if os.environ.get("GE_Q") == "fitted":
        Q = fitted_shares(d, Q.shape[1], seed)
        result["q_fitted"] = dict(lowest_top_share=float(Q.max(axis=1).min()),
                                  samples_above_0_999=int((Q.max(axis=1) >= 0.999).sum()),
                                  samples_above_0_9=int((Q.max(axis=1) >= 0.9).sum()))
        print(f"fitted shares: {result['q_fitted']}", flush=True)
    fst_used = fst * float(os.environ.get("GE_FST_SCALE", 1.0))
    pure = float(os.environ.get("GE_PURE", 0.999))
    result.update(fst_used=fst_used, pure_share=pure)
    arms = {
        "loop_groups": lambda: loop_groups(d["gl"], d["F"], Q, s),
        "exact_pooled": lambda: sl.genotype_posteriors(d["gl"], d["F"], grid, sl.weights_beta_seed(s[0], s[1], grid)),
        "exact_groups": lambda: exact_groups(d["gl"], d["F"], Q, s, grid, [fst_used] * Q.shape[1], pure),
    }
    if os.environ.get("GE_ARMS"):
        arms = {k: v for k, v in arms.items() if k in os.environ["GE_ARMS"].split(",")}
    for name, fn in arms.items():
        t0 = time.time()
        post = fn()
        result["seconds"][name] = round(time.time() - t0, 1)
        result["arms"][name] = score(post, d)
        r = result["arms"][name]
        print(f"{name:13s} {result['seconds'][name]:6.1f} s  " + "  ".join(
            f"{c}: het {v['het_found']}/{v['true_het']} false het {v['false_het']} wrong@var {v['wrong_at_variant']}/{v['true_variant']} "
            f"false/M {v['false_variant_per_million']:.0f}" for c, v in r.items()), flush=True)
    out = os.environ.get("GE_OUT")
    if out:
        with open(out, "w") as fh:
            json.dump(result, fh, indent=1)


if __name__ == "__main__":
    main()
