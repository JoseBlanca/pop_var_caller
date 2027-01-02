"""Cohorts simulated at the level of read counts, for the method study of
doc/devel/reports/cohort_groups_2026-12-08.md. No reads are mapped: each sample has a read depth at
each site drawn from a Poisson distribution, each read shows the alternative allele with the chance
its genotype gives, and is wrong with chance `error`/3 towards the alternative allele.

Groups: each site has an ancestral frequency; each group's frequency is drawn from it by the
Balding-Nichols model at a chosen F_ST. A sample is a mixture of groups (Q); each of its two allele
copies comes from group g with chance Q[g]. Inbred samples have both copies identical by descent
with chance F at each site.
"""

import numpy as np

EPS = 1e-4


def ancestral_frequencies(rng, m, shape=0.3):
    """A U-shaped spectrum: many rare variants, as in real cohorts."""
    return np.clip(rng.beta(shape, shape, m), 0.005, 0.995)


def balding_nichols(rng, p, fst):
    if fst <= 0:
        return p.copy()
    a = p * (1 - fst) / fst
    b = (1 - p) * (1 - fst) / fst
    return np.clip(rng.beta(a, b), 0, 1)


def simulate(groups, fst, m=20000, depth=3.0, depth_spread=0.0, error=0.01, inbred=None,
             admixed=None, seed=0, region_of_site=None, introgression=None, error_by_sample=None,
             error_prone=None):
    """
    groups: list of sample counts per group, e.g. [24, 16, 10].
    admixed: list of (count, Q vector) for samples mixed from the groups.
    inbred: (share of samples, F) or an array of F per sample (pure + admixed order).
    depth_spread: each sample's mean depth multiplied by exp(N(0, spread)).
    introgression: dict(regions=[region ids], carriers=[sample indices], fst=..), or a list of them --
      at the sites of those regions the carriers' copies come from a donor group instead.
    error_by_sample: per-sample read error, to plant a noisy batch.
    error_prone: (share of sites, samples, error) -- a batch whose reads are wrong at a fixed set of
      sites (shared systematic error).
    Returns a dict with counts, true genotypes, true individual frequencies, labels, Q.
    """
    rng = np.random.default_rng(seed)
    G = len(groups)
    p_anc = ancestral_frequencies(rng, m)
    Pg = np.stack([balding_nichols(rng, p_anc, fst) for _ in range(G)], axis=1)  # m x G
    Q = []
    labels = []
    for g, n in enumerate(groups):
        for _ in range(n):
            q = np.zeros(G); q[g] = 1; Q.append(q); labels.append(g)
    for cnt, q in (admixed or []):
        for _ in range(cnt):
            Q.append(np.asarray(q, float)); labels.append(-1)
    Q = np.array(Q)
    N = len(Q)
    if inbred is None:
        F = np.zeros(N)
    elif isinstance(inbred, tuple):
        share, f = inbred
        F = np.where(rng.random(N) < share, f, 0.0)
    else:
        F = np.asarray(inbred, float)
    # each allele copy's source group
    src1 = np.array([rng.choice(G, m, p=Q[i]) for i in range(N)]).T  # m x N
    src2 = np.array([rng.choice(G, m, p=Q[i]) for i in range(N)]).T
    P1 = np.take_along_axis(Pg, src1, axis=1)
    P2 = np.take_along_axis(Pg, src2, axis=1)
    Pi_true = Pg @ Q.T  # m x N, the expected frequency of either copy
    intros = [] if introgression is None else (introgression if isinstance(introgression, list) else [introgression])
    for intro in intros:
        donor = balding_nichols(rng, p_anc, intro.get("fst", 0.5))
        in_reg = np.isin(region_of_site, intro["regions"])
        for i in intro["carriers"]:
            P1[in_reg, i] = donor[in_reg]
            if intro.get("homozygous", True):
                P2[in_reg, i] = donor[in_reg]
            Pi_true[in_reg, i] = (P1[in_reg, i] + P2[in_reg, i]) / 2
    a1 = rng.random((m, N)) < P1
    ibd = rng.random((m, N)) < F[None, :]
    a2 = np.where(ibd, a1, rng.random((m, N)) < P2)
    g = a1.astype(np.int8) + a2.astype(np.int8)
    mean_depth = depth * np.exp(rng.normal(0, depth_spread, N)) if depth_spread > 0 else np.full(N, depth)
    d = rng.poisson(mean_depth[None, :], (m, N))
    err = np.full(N, error) if error_by_sample is None else np.asarray(error_by_sample)
    err_site = np.broadcast_to(err[None, :], (m, N)).copy()
    if error_prone is not None:
        share, samples, e2 = error_prone
        sites = rng.random(m) < share
        for i in samples:
            err_site[sites, i] = e2
    q = np.where(g == 0, err_site / 3, np.where(g == 1, 0.5, 1 - err_site / 3))
    alt = rng.binomial(d, q)
    return dict(ref=d - alt, alt=alt, depth=d, g=g, Pi_true=Pi_true, Pg=Pg, Q=Q, labels=np.array(labels),
                F=F, mean_depth=mean_depth)
