"""Three-allele sites in a cohort split into genetic groups: the minor alleles' shares per group
against shares over the whole cohort, and calling's frequency loop with groups. Judged against the
truth (an exact grouped integral over two frequencies per group is not affordable).

    uv run --no-project --with numpy --with scipy python proto_groups.py <fst> <depth> [seed]

**The cohort** is `benchmarks/group_exact/proto.py`'s: groups of 24, 16 and 10 samples wholly in
one group, half of each at F = 0.99, half at 0, and three outbred samples admixed half and half
between each pair of groups. **A site**: an ancestral frequency vector of one of proto.py's kinds
of site; each group's frequencies drawn around it, Dirichlet(p0 · (1 − f) / f) (Balding–Nichols
with three alleles); an admixed sample's from its shares' mix of its groups'.

**Arms**, all at the true shares and the true F_ST:
- `loop_groups`: calling's frequency loop with the group-weighted cohort term and the pull of 10
  chromosomes towards the cohort (`src/calling/genotype_prior/group_cohort.rs`), each allele's
  expected copies counted the same way: what pvc runs at these sites today.
- `group_shares`: the spec's method (`calling_multiallelic_posterior.md` §3), the minor alleles'
  shares per group for samples wholly in one group, the cohort's for admixed samples.
- `cohort_shares`: the same with the cohort's shares for every sample.
- `one_group`: the spec's method with the cohort as one group (groups ignored).

The integral over the minor alleles' total frequency is the grouped two-level one of
`benchmarks/group_exact/proto.py`, on a fixed logit grid.
"""

import json
import os
import sys
import time

import numpy as np
from scipy.special import betainc, expit, gammaln, logit

import proto

PULL = 10.0
GRID_CELLS = int(os.environ.get("MG_CELLS", 300))
F_LOW = 1e-7
PURE = 0.999


# ---------------------------------------------------------------- the grid and the drift

def grid():
    z = np.linspace(logit(F_LOW), logit(1 - F_LOW), GRID_CELLS + 1)
    return z


_TRANSITIONS = {}


def transition(z, fst):
    key = (len(z), fst)
    if key not in _TRANSITIONS:
        _TRANSITIONS[key] = _transition(z, fst)
    return _TRANSITIONS[key]


def _transition(z, fst):
    """T[k0, k]: the group's minor-total frequency given the ancestral one, Balding–Nichols cell
    masses on the grid's nodes (end points included)."""
    node, _, _ = proto.beta_cells(1.0, 1.0, z)
    K = len(node)
    c = (1 - fst) / fst
    T = np.zeros((K, K))
    for k0, p0 in enumerate(node):
        if p0 <= 0:
            T[k0, 0] = 1
        elif p0 >= 1:
            T[k0, -1] = 1
        else:
            T[k0] = proto.beta_cells(p0 * c, (1 - p0) * c, z)[2]
    T /= T.sum(axis=1, keepdims=True)
    return T


# ---------------------------------------------------------------- simulation

def simulate_site(rng, depth, fst, scenario, groups=(24, 16, 10)):
    f1, f2 = proto.SCENARIOS[scenario](rng)
    p0 = np.array([1 - f1 - f2, f1, f2])
    if rng.random() < 0.2:
        p0 = p0[rng.permutation(3)]
    c = (1 - fst) / fst
    G = len(groups)
    pg = np.zeros((G, 3))
    live = p0 > 0
    for g in range(G):
        pg[g, live] = rng.dirichlet(p0[live] * c) if live.sum() > 1 else 1.0
    n_pure = sum(groups)
    Q = np.zeros((n_pure + 3, G))
    start = 0
    for g, n in enumerate(groups):
        Q[start:start + n, g] = 1
        start += n
    Q[n_pure] = [0.5, 0.5, 0.0]
    Q[n_pure + 1] = [0.5, 0.0, 0.5]
    Q[n_pure + 2] = [0.0, 0.5, 0.5]
    F = np.zeros(n_pure + 3)
    start = 0
    for n in groups:
        F[start:start + n // 2] = 0.99
        start += n
    N = len(F)
    freq = Q @ pg  # each sample's own frequencies
    ibd = rng.random(N) < F
    h1 = np.array([rng.choice(3, p=freq[j]) for j in range(N)])
    h2 = np.where(ibd, h1, np.array([rng.choice(3, p=freq[j]) for j in range(N)]))
    d = rng.poisson(depth, N)
    L, truth, seen = proto.reads_to_likelihoods(rng, h1, h2, d, np.flatnonzero(p0 == 0))
    cls = np.array(["inbred" if f > 0 else "outbred" for f in F[:n_pure]] + ["admixed"] * 3)
    return dict(L=L, truth=truth, d=d, seen=seen, Q=Q, F=F, cls=cls)


# ---------------------------------------------------------------- the loop with groups

def loop_groups(L, F, Q, alpha, threshold=1e-3, max_passes=50):
    """group_cohort.rs's prior at any allele count, iterated as calling iterates."""
    k = len(alpha)
    gt = proto.Genotypes(k)
    copies = np.array([[(a == x) + (b == x) for a, b in gt.pairs] for x in range(k)], dtype=float)
    has = np.ptp(L, axis=1) > 0
    informative = max(1, int(has.sum()))
    m = 2.0
    N = len(F)
    Ng = Q.sum(axis=0) * m
    n_i = (Q * (Ng[None, :] - Q * m)).sum(axis=1)
    w_i = n_i / (n_i + PULL)
    pull_w = n_i * PULL / (n_i + PULL)
    Ntot = N * m
    post = L / L.sum(axis=1, keepdims=True)

    def step(post):
        e = (post @ copies.T) * has[:, None]  # (N, k)
        beta = np.empty((N, k))
        for a in range(k):
            ea = e[:, a]
            Cg = ea @ Q
            own = ((Cg[None, :] - Q * ea[:, None]) * Q).sum(axis=1)
            pooled = (ea.sum() - ea) / (Ntot - m)
            beta[:, a] = alpha[a] + np.maximum(0.0, w_i * own + pull_w * pooled)
        B = beta.sum(axis=1, keepdims=True)
        Ep = beta / B
        Epp = np.stack([beta[:, a] * (beta[:, b] + (a == b)) for a, b in gt.pairs], axis=1) / (B * (B + 1))
        new = L * gt.prior(F, Epp, Ep)
        return new / new.sum(axis=1, keepdims=True)

    for _ in range(max_passes):
        new = step(post)
        moved = np.abs((new - post) @ copies.T * has[:, None]).sum(axis=0).max() / (2 * informative)
        post = new
        if moved < threshold:
            break
    return step(post)


# ---------------------------------------------------------------- the spec's method with groups

def collapsed_log_marginals(L, F, shares, u, uc):
    """log m_j(u) of §3.2 at diploid, minor alleles 1 and 2 at fixed shares per sample (N, 2)."""
    s1, s2 = shares[:, 0], shares[:, 1]
    # genotype order (0,0) (0,1) (1,1) (0,2) (1,2) (2,2)
    L0 = L[:, 0]
    L1 = s1 * L[:, 1] + s2 * L[:, 3]
    L2 = s1 ** 2 * L[:, 2] + 2 * s1 * s2 * L[:, 4] + s2 ** 2 * L[:, 5]
    Libd = s1 * L[:, 2] + s2 * L[:, 5]
    rand = (uc ** 2)[None] * L0[:, None] + (2 * u * uc)[None] * L1[:, None] + (u ** 2)[None] * L2[:, None]
    ibd = uc[None] * L0[:, None] + u[None] * Libd[:, None]
    return proto.log_safe((1 - F)[:, None] * rand + F[:, None] * ibd)


def grouped_moments(lm, Q, alpha_minor, alpha_major, fsts, z):
    """Each sample's leave-one-out E[u], E[u²] under the two-level model (group proto's
    exact_groups, returning moments instead of posteriors)."""
    u, uc, w0 = proto.beta_cells(alpha_minor, alpha_major, z)
    lw0 = proto.log_safe(w0)
    G = Q.shape[1]
    T = [transition(z, f) if f is not None else np.eye(len(u)) for f in fsts]
    logT = [proto.log_safe(t) for t in T]

    def log_matmul(a, logM):
        am = a.max()
        Mm = logM.max(axis=0, keepdims=True)
        return proto.log_safe(np.exp(a - am) @ np.exp(logM - Mm)) + am + Mm[0]

    Gg = Q.T @ lm  # (G, K) tempered evidence
    I = np.stack([log_matmul(Gg[h], logT[h].T) for h in range(G)])  # (G, K0)
    Itot = I.sum(axis=0)
    N = len(lm)
    Eu = np.empty(N)
    Eu2 = np.empty(N)
    home = Q.argmax(axis=1)
    pure = Q.max(axis=1) >= PURE
    for g in range(G):
        R = log_matmul(lw0 + Itot - I[g], logT[g])  # (K,)
        for i in np.flatnonzero(pure & (home == g)):
            lw = R + Gg[g] - lm[i]
            w = np.exp(lw - lw.max())
            w /= w.sum()
            Eu[i], Eu2[i] = w @ u, w @ u ** 2
    for i in np.flatnonzero(~pure):
        q = Q[i]
        Ii, M1, M2 = [], [], []
        for h in range(G):
            Gh = Gg[h] - q[h] * lm[i]
            e = np.exp(Gh - Gh.max())
            Z = T[h] @ e
            M1.append(T[h] @ (e * u) / np.maximum(Z, 1e-300))
            M2.append(T[h] @ (e * u ** 2) / np.maximum(Z, 1e-300))
            Ii.append(proto.log_safe(Z) + Gh.max())
        W = lw0 + sum(Ii)
        W = np.exp(W - W.max())
        W /= W.sum()
        mean = sum(q[h] * M1[h] for h in range(G))
        sq = mean ** 2 - sum(q[h] ** 2 * M1[h] ** 2 for h in range(G)) + sum(q[h] ** 2 * M2[h] for h in range(G))
        Eu[i], Eu2[i] = W @ mean, W @ sq
    return Eu, Eu2


def spec_method(L, F, Q, alpha, fsts, per_group_shares, z):
    """Alleles already ordered major first. → posteriors (N, 6)."""
    gt = proto.Genotypes(3)
    c = proto.preliminary_copies(gt, L, F, alpha)  # (N, 3)
    minor = [1, 2]
    pure = Q.max(axis=1) >= PURE
    home = Q.argmax(axis=1)
    C = c[:, minor].sum(axis=0)
    Cg = Q.T @ c[:, minor]  # (G, 2), copies weighted by shares
    cohort_share = (alpha[minor] + C) / (alpha[minor].sum() + C.sum())
    shares = np.tile(cohort_share, (len(L), 1))
    totals = np.tile(C, (len(L), 1))
    if per_group_shares:
        for i in np.flatnonzero(pure):
            g = home[i]
            shares[i] = (alpha[minor] + Cg[g]) / (alpha[minor].sum() + Cg[g].sum())
            totals[i] = Cg[g]
    u, uc, _ = proto.beta_cells(1.0, 1.0, z)
    lm = collapsed_log_marginals(L, F, shares, u, uc)
    Eu, Eu2 = grouped_moments(lm, Q, alpha[minor].sum(), alpha[0], fsts, z)
    beta = alpha[minor][None, :] + np.maximum(totals - c[:, minor], 0)
    B = beta.sum(axis=1)
    Es = beta / B[:, None]
    Ess = np.einsum("nb,nc->nbc", beta, beta) / (B * (B + 1))[:, None, None]
    Ess[:, [0, 1], [0, 1]] += beta / (B * (B + 1))[:, None]
    Ep = np.concatenate([(1 - Eu)[:, None], Eu[:, None] * Es], axis=1)
    Epp = np.empty((len(L), 6))
    for gi, (a, b) in enumerate(gt.pairs):
        if a == 0 and b == 0:
            Epp[:, gi] = 1 - 2 * Eu + Eu2
        elif a == 0:
            Epp[:, gi] = (Eu - Eu2) * Es[:, b - 1]
        else:
            Epp[:, gi] = Eu2 * Ess[:, a - 1, b - 1]
    out = L * gt.prior(F, Epp, Ep)
    return out / out.sum(axis=1, keepdims=True)


def call_site(site, alpha, fst, z):
    L, F, Q = site["L"], site["F"], site["Q"]
    gt = proto.Genotypes(3)
    c = proto.preliminary_copies(gt, L, F, alpha)
    major = int(np.argmax(c.sum(axis=0)))
    order = [major] + [a for a in range(3) if a != major]
    Lr, ar, idx, _ = proto.reorder(L, alpha, order)
    back = np.argsort(idx)
    fsts = [fst] * Q.shape[1]
    one = np.ones((len(L), 1))
    return {
        "loop_groups": loop_groups(L, F, Q, alpha),
        "group_shares": spec_method(Lr, F, Q, ar, fsts, True, z)[:, back],
        "cohort_shares": spec_method(Lr, F, Q, ar, fsts, False, z)[:, back],
        "one_group": spec_method(Lr, F, one, ar, [None], False, z)[:, back],
    }


# ---------------------------------------------------------------- scoring

def main():
    fst, depth = float(sys.argv[1]), float(sys.argv[2])
    seed = int(sys.argv[3]) if len(sys.argv) > 3 else 13
    sites = int(os.environ.get("MG_SITES", 40))
    rng = np.random.default_rng(seed)
    alpha = np.array([4.75, 0.0054, 0.0054])
    z = grid()
    pairs = proto.genotype_pairs(3)
    t0 = time.time()
    result = dict(fst=fst, depth=depth, seed=seed, sites_per_kind=sites, kinds={})
    for scenario in proto.SCENARIOS:
        tally = {}
        made = 0
        while made < sites:
            site = simulate_site(rng, depth, fst, scenario)
            if not site["seen"]:
                continue
            made += 1
            arms = call_site(site, alpha, fst, z)
            covered = site["d"] > 0
            for name, post in arms.items():
                call = post.argmax(axis=1)
                wrong = (call != site["truth"]) & covered
                extra = np.array([bool(set(pairs[cc]) - set(pairs[t])) for cc, t in zip(call, site["truth"])]) & covered
                for cls in ("inbred", "outbred", "admixed", "all"):
                    sel = site["cls"] == cls if cls != "all" else np.ones(len(call), bool)
                    t = tally.setdefault(name, {}).setdefault(cls, [0, 0, 0])
                    t[0] += int(wrong[sel].sum())
                    t[1] += int(extra[sel].sum())
                    t[2] += int(covered[sel].sum())
        result["kinds"][scenario] = tally
        print(f"F_ST {fst} {depth}x {scenario:17s} " + "  ".join(
            f"{n}: wrong {v['all'][0]} (false allele {v['all'][1]}, admixed {v['admixed'][0]})"
            for n, v in tally.items()) + f"  of {tally['loop_groups']['all'][2]}", flush=True)
    total = {}
    for tally in result["kinds"].values():
        for n, v in tally.items():
            for cls, x in v.items():
                t = total.setdefault(n, {}).setdefault(cls, [0, 0, 0])
                for k in range(3):
                    t[k] += x[k]
    result["all_kinds"] = total
    result["seconds"] = round(time.time() - t0, 1)
    print(f"F_ST {fst} {depth}x {'all':17s} " + "  ".join(
        f"{n}: wrong {v['all'][0]} (false allele {v['all'][1]}, admixed {v['admixed'][0]})"
        for n, v in total.items()) + f"  of {total['loop_groups']['all'][2]}  {result['seconds']} s", flush=True)
    out = os.environ.get("MG_OUT")
    if out:
        with open(out, "w") as fh:
            json.dump(result, fh, indent=1)


if __name__ == "__main__":
    main()
