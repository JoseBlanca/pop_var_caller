"""Does fitting the groups on one common site per genome segment, rather than on every common site,
change what is found? (owner, 2026-12-08: one site per segment, about 5,000 segments.)

    exp_thinning.py real <emissions.bin> <names> <hiddenDup tsv or -> <label>
    exp_thinning.py sim

For each segment count S, the analysed genome (the stretches the common sites cover; see
one_per_segment) is cut into S equal-length segments and the common site with the lowest random
rank in each is kept (three draws of the ranks). On the kept sites: the Wigner rule's axis count, the leading
eigenvalue over the noise edge, hard groups and NGSadmix shares. They are compared with the fit on
every common site (real cohorts) or with the true groups (simulations, whose sites are independent,
so one site a segment is a random subset).

One TSV row per cohort, segment count and draw."""

import sys
import time

import numpy as np

import glsim
import real_cohort
import structure as st

SEGMENTS = [1000, 5000, 10000]
DRAWS = 3
MARGIN = 1.5


def wigner(Lk, fk):
    C, _ = st.covariance(Lk, fk[:, None], fk)
    k, w = st.axes_wigner(C)
    D = st.offdiagonal(C)
    N = len(D)
    edge = MARGIN * 2 * np.std(D[np.triu_indices(N, 1)]) * np.sqrt(N)
    return min(k, 6), w, edge


def fit(Lk, fk, K):
    """Hard groups and NGSadmix shares at K axes (K + 1 groups), as real_cohort.finish does."""
    N = Lk.shape[1]
    if K == 0:
        return np.zeros(N, int), np.ones((N, 1))
    _, _, w2, V, _ = st.pcangsd(Lk, fk, K)
    lab = st.hard_groups(w2, V, K)
    Q0 = np.full((N, K + 1), 0.02)
    Q0[np.arange(N), lab] = 1
    Q0 /= Q0.sum(1, keepdims=True)
    Q, _, _ = st.admixture(Lk, K + 1, Q0=Q0)
    return lab, Q


def share_difference(Qa, Qb):
    """Largest difference in any sample's share, after matching the groups (same group count only)."""
    if Qa.shape != Qb.shape:
        return float("nan")
    from itertools import permutations
    G = Qa.shape[1]
    return min(np.abs(Qa - Qb[:, list(p)]).max() for p in permutations(range(G)))


GAP = 100_000


def one_per_segment(contig, position, segments, seed):
    """The analysed genome is the stretches the sites cover: a gap of more than GAP bases between
    neighbouring sites ends a stretch (the tomato emission files hold about 160 windows of 100 to
    200 kb, not whole chromosomes; pvc would use the run's --regions instead)."""
    stretches = []  # (contig, start, end)
    for c in np.unique(contig):
        p = np.sort(position[contig == c])
        breaks = np.flatnonzero(np.diff(p) > GAP)
        starts = np.r_[0, breaks + 1]
        ends = np.r_[breaks, len(p) - 1]
        stretches += [(c, int(p[a]), int(p[b]) + 1) for a, b in zip(starts, ends)]
    total = sum(e - s for _, s, e in stretches)
    length = total / segments
    seg = np.full(len(position), -1, np.int64)
    covered = 0
    for c, s, e in stretches:
        m = (contig == c) & (position >= s) & (position < e)
        seg[m] = ((covered + position[m] - s) // length).astype(np.int64)
        covered += e - s
    assert (seg >= 0).all()
    rank = np.random.default_rng(seed).random(len(position))
    order = np.lexsort((rank, seg))
    first = np.ones(len(order), bool)
    first[1:] = seg[order][1:] != seg[order][:-1]
    keep = np.zeros(len(position), bool)
    keep[order[first]] = True
    return keep


def row(*xs):
    print("\t".join(str(x) for x in xs), flush=True)


def real(path, names, dup, label):
    d, _ = real_cohort.load(path, names, dup)
    L = d["L"]
    f = st.pooled_frequencies(L)
    common = (f > 0.05) & (f < 0.95)
    Lc, fc = L[common], f[common]
    contig, position = d["contig"][common], d["position"][common].astype(np.int64)
    t = time.time()
    K, w, edge = wigner(Lc, fc)
    lab_all, Q_all = fit(Lc, fc, K)
    row(label, "all", "-", int(common.sum()), K, " ".join(f"{x / edge:.2f}" for x in w[:K + 2]),
        1.0, 0.0, f"{time.time() - t:.0f}s")
    for S in SEGMENTS:
        for draw in range(DRAWS):
            t = time.time()
            keep = one_per_segment(contig, position, S, seed=draw)
            Lk, fk = Lc[keep], fc[keep]
            k, w, edge = wigner(Lk, fk)
            lab, Q = fit(Lk, fk, k)
            row(label, S, draw, int(keep.sum()), k, " ".join(f"{x / edge:.2f}" for x in w[:k + 2]),
                f"{st.adjusted_rand(lab_all, lab):.2f}",
                f"{share_difference(Q_all, Q):.3f}", f"{time.time() - t:.0f}s")


SIMS = {
    "three_fst25_n50_3x": dict(groups=[24, 16, 10], fst=0.25, depth=3, depth_spread=0.4, inbred=(0.5, 0.97)),
    "three_fst05_n50_3x": dict(groups=[24, 16, 10], fst=0.05, depth=3, depth_spread=0.4, inbred=(0.5, 0.97)),
    "three_fst05_n50_1x": dict(groups=[24, 16, 10], fst=0.05, depth=1, depth_spread=0.4, inbred=(0.5, 0.97)),
    "one_n50_3x_inbred": dict(groups=[50], fst=0, depth=3, depth_spread=0.4, inbred=(0.7, 0.97)),
}


def sim():
    for name, kw in SIMS.items():
        for rep in range(DRAWS):
            s = glsim.simulate(m=30000, seed=100 * rep + 7, **kw)
            L = st.likelihoods_from_counts(s["ref"], s["alt"], 0.01 / 3)
            f = st.pooled_frequencies(L)
            common = np.flatnonzero((f > 0.05) & (f < 0.95))
            rng = np.random.default_rng(rep)
            for S in ["all"] + SEGMENTS:
                t = time.time()
                idx = common if S == "all" else np.sort(rng.choice(common, min(S, len(common)), replace=False))
                Lk, fk = L[idx], f[idx]
                k, w, edge = wigner(Lk, fk)
                lab, _ = fit(Lk, fk, k)
                row(name, S, rep, len(idx), k, " ".join(f"{x / edge:.2f}" for x in w[:k + 2]),
                    f"{st.adjusted_rand(s['labels'], lab):.2f}", "-", f"{time.time() - t:.0f}s")


if __name__ == "__main__":
    row("cohort", "segments", "draw", "sites", "wigner_axes", "eigenvalue_over_edge",
        "ari", "max_share_difference", "time")
    if sys.argv[1] == "real":
        real(*sys.argv[2:6])
    else:
        sim()
