"""The share integrals exactly as `calling_multiallelic_posterior.md` §3.4 specifies them, at any
number of alleles, diploid, one group or split: the reference the Rust module's fixtures come from.

    uv run --no-project --with numpy --with scipy python spec_shares.py

At three alleles this is `group_share_integral.group_share_integrals` (run as a script, it checks
that on simulated split and one-group cohorts). At four or more alleles each minor allele's share
gets its own integral against the rest of the minor frequency, the other minor alleles splitting
`1 − v_b` in proportion to the sample's current shares; the means are normalised and the cross
moments filled as §3.4 says.

The order, alleles ordered major first, starting shares from the preliminary pass:

1. the integral over `u` at the starting shares → each sample's leave-one-out `ū_j`;
2. the share integrals at `ū_j` → each sample's leave-one-out shares;
3. the integral over `u` at those shares → `E[u]`, `E[u²]`, new `ū_j`;
4. the share integrals again → `E[s_b]`, `E[s_b²]`; the prior.
"""

import numpy as np

import proto
import proto_groups as pg
from group_share_integral import share_fsts


def collapsed(L, F, gt, shares, u, uc):
    """log m_j(u) at diploid, every row at its own shares (N, k − 1), allele 0 the major."""
    pairs = gt.pairs
    L0 = L[:, pairs.index((0, 0))]
    L1 = np.zeros(len(L))
    L2 = np.zeros(len(L))
    Libd = np.zeros(len(L))
    for gi, (a, b) in enumerate(pairs):
        if a == 0 and b == 0:
            continue
        if a == 0:
            L1 += shares[:, b - 1] * L[:, gi]
        elif a == b:
            L2 += shares[:, a - 1] ** 2 * L[:, gi]
            Libd += shares[:, a - 1] * L[:, gi]
        else:
            L2 += 2 * shares[:, a - 1] * shares[:, b - 1] * L[:, gi]
    rand = (uc ** 2)[None] * L0[:, None] + (2 * u * uc)[None] * L1[:, None] + (u ** 2)[None] * L2[:, None]
    ibd = uc[None] * L0[:, None] + u[None] * Libd[:, None]
    return proto.log_safe((1 - F)[:, None] * rand + F[:, None] * ibd)


def share_rows(L, F, gt, Eu, shares, b, v, vc):
    """log n_j(v) for minor allele b (1-based), u held at each sample's Eu, the other minor
    alleles splitting 1 − v in proportion to the sample's shares (N, points)."""
    k = gt.k
    others = [c for c in range(1, k) if c != b]
    out = np.empty((len(L), len(v)))
    for j in range(len(L)):
        rest = np.array([shares[j, c - 1] for c in others])
        rest = rest / rest.sum() if rest.sum() > 0 else np.full(len(others), 1.0 / len(others))
        p = np.zeros((len(v), k))
        p[:, 0] = 1 - Eu[j]
        p[:, b] = Eu[j] * v
        for c, r in zip(others, rest):
            p[:, c] = Eu[j] * vc * r
        out[j] = proto.log_safe(gt.marginals(L[j:j + 1], F[j:j + 1], p)[0])
    return out


def starting_shares(gt, L, F, Q, alpha):
    c = proto.preliminary_copies(gt, L, F, alpha)
    minor = np.arange(1, gt.k)
    Cg = Q.T @ c[:, minor]
    C = c[:, minor].sum(axis=0)
    shares = np.tile((alpha[minor] + C) / (alpha[minor].sum() + C.sum()), (len(L), 1))
    if Q.shape[1] > 1:
        pure = Q.max(axis=1) >= pg.PURE
        home = Q.argmax(axis=1)
        for i in np.flatnonzero(pure):
            g = home[i]
            shares[i] = (alpha[minor] + Cg[g]) / (alpha[minor].sum() + Cg[g].sum())
    return shares


def spec_share_integrals(L, F, Q, alpha, fsts, z):
    """Alleles ordered major first; `fsts` one a group, `[None]` for one group. → posteriors."""
    k = len(alpha)
    gt = proto.Genotypes(k)
    minor = list(range(1, k))
    grid, grid_c, _ = proto.beta_cells(1.0, 1.0, z)

    def u_pass(shares):
        lm = collapsed(L, F, gt, shares, grid, grid_c)
        return pg.grouped_moments(lm, Q, alpha[minor].sum(), alpha[0], fsts, z)

    def share_pass(Eu, shares):
        fst_share = share_fsts(fsts, float(Eu.mean()))
        integrated = minor[:1] if k == 3 else minor
        Es = np.empty((len(L), k - 1))
        Es2 = np.empty((len(L), k - 1))
        for b in integrated:
            lm = share_rows(L, F, gt, Eu, shares, b, grid, grid_c)
            rest = sum(alpha[c] for c in minor if c != b)
            Es[:, b - 1], Es2[:, b - 1] = pg.grouped_moments(lm, Q, alpha[b], rest, fst_share, z)
        if k == 3:
            Es[:, 1] = 1 - Es[:, 0]
            Es2[:, 1] = 1 - 2 * Es[:, 0] + Es2[:, 0]
        else:
            total = Es.sum(axis=1, keepdims=True)
            Es, Es2 = Es / total, Es2 / total ** 2
        return Es, Es2

    Eu, _ = pg.grouped_moments(collapsed(L, F, gt, starting_shares(gt, L, F, Q, alpha), grid, grid_c),
                               Q, alpha[minor].sum(), alpha[0], fsts, z)
    Es, _ = share_pass(Eu, starting_shares(gt, L, F, Q, alpha))
    Eu, Eu2 = u_pass(Es)
    Es, Es2 = share_pass(Eu, Es)
    N = len(L)
    Ess = np.empty((N, k - 1, k - 1))
    for i in range(k - 1):
        off = [c for c in range(k - 1) if c != i]
        Ess[:, i, i] = Es2[:, i]
        spare = Es[:, i] - Es2[:, i]
        Ess[:, i, off] = spare[:, None] * Es[:, off] / Es[:, off].sum(axis=1, keepdims=True)
    Ess = 0.5 * (Ess + Ess.transpose(0, 2, 1))
    if k == 3:
        Ess[:, 0, 1] = Ess[:, 1, 0] = Es[:, 0] - Es2[:, 0]
    Ep = np.concatenate([(1 - Eu)[:, None], Eu[:, None] * Es], axis=1)
    Epp = np.empty((N, len(gt.pairs)))
    for gi, (a, b) in enumerate(gt.pairs):
        if a == 0 and b == 0:
            Epp[:, gi] = 1 - 2 * Eu + Eu2
        elif a == 0:
            Epp[:, gi] = (Eu - Eu2) * Es[:, b - 1]
        else:
            Epp[:, gi] = Eu2 * Ess[:, a - 1, b - 1]
    out = L * gt.prior(F, Epp, Ep)
    return out / out.sum(axis=1, keepdims=True)


def main():
    """At three alleles, the same posteriors as the grouped prototype."""
    import group_share_integral as gsi
    rng = np.random.default_rng(5)
    z = pg.grid()
    alpha = np.array([1.0, 0.0005, 0.0005])
    worst = 0.0
    for fst in (None, 0.3):
        for _ in range(4):
            site = pg.simulate_site(rng, 3.0, fst or 0.3, "common_and_rare")
            L, F, Q = site["L"], site["F"], site["Q"]
            fsts = [fst] * Q.shape[1]
            if fst is None:
                Q, fsts = np.ones((len(L), 1)), [None]
            a = spec_share_integrals(L, F, Q, alpha, fsts, z)
            b = gsi.group_share_integrals(L, F, Q, alpha, fsts, z)
            worst = max(worst, float(np.abs(a - b).max()))
    print(f"largest difference from group_share_integral at three alleles: {worst:.1e}")


if __name__ == "__main__":
    main()
