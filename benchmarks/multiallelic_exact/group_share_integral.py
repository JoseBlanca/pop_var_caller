"""The minor alleles' shares from their own leave-one-out integrals, in a cohort split into genetic
groups: `share_integral.py`'s fix, grouped, at three alleles.

    uv run --no-project --with numpy --with scipy python group_share_integral.py groups <fst> <depth> [seed]
    uv run --no-project --with numpy --with scipy python group_share_integral.py private

`groups` runs `proto_groups.py`'s cohort (groups of 24, 16 and 10, three admixed samples) and
`private` runs `private_minors.py`'s (a group of 40 carrying minor allele b, one of 10 carrying c),
each with one more arm, `group_share_integrals`, beside the ones those scripts already compare.

**How the shares drift between groups.** Balding–Nichols with three alleles draws a group's
frequencies from `Dirichlet(c · p0)`, `c = (1 − F_ST) / F_ST`, around the ancestral `p0`. Split by
stick-breaking into `u` (the minor alleles' total) and `v` (minor allele 1's share of it), the
group's `u_g ~ Beta(c u0, c (1 − u0))` and, independently, `v_g ~ Beta(c u0 v0, c u0 (1 − v0))`.
**So a share drifts like a frequency with concentration `c · u0`**: an effective
`F_ST' = 1 / (1 + c u0)`. With few minor copies the groups say little about each other's shares,
which is the case per-group shares were chosen for (`calling_multiallelic_posterior.md` §3.4); the
model now decides how little.

**The arm**, at three alleles, major allele first:

1. The preliminary pass and the grouped integral over `u` as built (`spec_method`'s steps), at the
   built per-group shares: each sample's leave-one-out `E[u]`.
2. **The grouped two-level integral over `v`**, ancestral prior `Beta(α_1, α_2)`, each group's
   drift at `F_ST'` with `u0` the cohort's mean `E[u]`, each sample's evidence at its own `E[u]`:
   each sample's leave-one-out `E[v]`.
3. The grouped integral over `u` again, each sample's row collapsed at its own `E[v]`.
4. Step 2 again at the new `E[u]`: each sample's `E[v]`, `E[v²]`.
5. The prior from those moments, as in `share_integral.py`.
"""

import os
import sys

import numpy as np

import proto
import proto_groups as pg


def share_log_marginals(L, F, Eu, v, vc):
    """log m_j(v): sample j's evidence at p = (1 − E_j[u], E_j[u] v, E_j[u] (1 − v)), (N, K)."""
    gt = proto.Genotypes(3)
    N, K = len(L), len(v)
    out = np.empty((N, K))
    for j in range(N):
        p = np.stack([np.full(K, 1 - Eu[j]), Eu[j] * v, Eu[j] * vc], axis=1)
        out[j] = proto.log_safe(gt.marginals(L[j:j + 1], F[j:j + 1], p)[0])
    return out


# pvc holds every group's F_ST inside (0.001, 0.99) (`GROUP_FST_RANGE`), the share's too.
# `SHARE_FST_MAX=1` runs without the cap.
SHARE_FST_MAX = float(os.environ.get("SHARE_FST_MAX", 0.99))


def share_fsts(fsts, u0):
    return [None if f is None else min(1.0 / (1.0 + (1 - f) / f * u0), SHARE_FST_MAX) for f in fsts]


def group_share_integrals(L, F, Q, alpha, fsts, z):
    """Alleles ordered major first. → posteriors (N, 6)."""
    gt = proto.Genotypes(3)
    minor = [1, 2]
    pure = Q.max(axis=1) >= pg.PURE
    home = Q.argmax(axis=1)
    c = proto.preliminary_copies(gt, L, F, alpha)
    Cg = Q.T @ c[:, minor]
    C = c[:, minor].sum(axis=0)
    shares = np.tile((alpha[minor] + C) / (alpha[minor].sum() + C.sum()), (len(L), 1))
    for i in np.flatnonzero(pure):
        g = home[i]
        shares[i] = (alpha[minor] + Cg[g]) / (alpha[minor].sum() + Cg[g].sum())
    u, uc, _ = proto.beta_cells(1.0, 1.0, z)

    def u_pass(shares):
        lm = pg.collapsed_log_marginals(L, F, shares, u, uc)
        return pg.grouped_moments(lm, Q, alpha[minor].sum(), alpha[0], fsts, z)

    def v_pass(Eu):
        lm = share_log_marginals(L, F, Eu, u, uc)  # the same grid, now over v
        return pg.grouped_moments(lm, Q, alpha[1], alpha[2], share_fsts(fsts, float(Eu.mean())), z)

    Eu, _ = u_pass(shares)
    Ev, _ = v_pass(Eu)
    Eu, Eu2 = u_pass(np.stack([Ev, 1 - Ev], axis=1))
    Ev, Ev2 = v_pass(Eu)
    Es = np.stack([Ev, 1 - Ev], axis=1)
    Ess = np.empty((len(L), 2, 2))
    Ess[:, 0, 0] = Ev2
    Ess[:, 1, 1] = 1 - 2 * Ev + Ev2
    Ess[:, 0, 1] = Ess[:, 1, 0] = Ev - Ev2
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


_built_call_site = pg.call_site


def _converged(gt_, L_, F_, alpha_, passes=5):
    return _built_passes(gt_, L_, F_, alpha_, 200)


_built_passes = proto.preliminary_copies


def call_site(site, alpha, fst, z):
    arms = _built_call_site(site, alpha, fst, z)
    arms.update(_arms(site, alpha, fst, z))
    proto.preliminary_copies = _converged  # every preliminary pass run to convergence
    try:
        arms["group_shares_converged"] = _built_call_site(site, alpha, fst, z)["group_shares"]
        arms["group_share_integrals_converged"] = _arms(site, alpha, fst, z)["group_share_integrals"]
    finally:
        proto.preliminary_copies = _built_passes
    return arms


def _arms(site, alpha, fst, z):
    arms = {}
    L, F, Q = site["L"], site["F"], site["Q"]
    gt = proto.Genotypes(3)
    c = proto.preliminary_copies(gt, L, F, alpha)
    major = int(np.argmax(c.sum(axis=0)))
    order = [major] + [a for a in range(3) if a != major]
    Lr, ar, idx, _ = proto.reorder(L, alpha, order)
    back = np.argsort(idx)
    arms["group_share_integrals"] = group_share_integrals(Lr, F, Q, ar, [fst] * Q.shape[1], z)[:, back]
    one = np.ones((len(L), 1))
    arms["one_group_share_integrals"] = group_share_integrals(Lr, F, one, ar, [None], z)[:, back]
    return arms


def main():
    pg.call_site = call_site
    if sys.argv[1] == "private":
        import private_minors
        private_minors.main()
    else:
        sys.argv = [sys.argv[0]] + sys.argv[2:]
        pg.main()


if __name__ == "__main__":
    main()
