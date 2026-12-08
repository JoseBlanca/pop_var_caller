"""Grouping by region, on simulated cohorts (glsim).

Part 1 -- sites a window needs: cohorts of three groups; windows of m common sites (cohort
frequency 0.05-0.95); hard groups from the window alone (2 axes, the truth) against the true groups
(adjusted Rand index, 1 = identical, 0 = chance); and how many axes the Wigner rule finds in it.

Part 2 -- a few histories: a genome of 80 regions of 500 simulated sites. Background: three groups.
Two introgressions, each carried on both copies by its own set of samples in its own regions. Each
region's local structure is summarised lostruct's way (Li & Ralph 2019): the top two axes of its
covariance, as a matrix; distances between regions; k-means on a multidimensional scaling of the
distances. Then each region is grouped from its own sites alone and from all the sites of the regions
in its cluster, against its true local groups (carriers of the introgression a group of their own)."""

import sys

import numpy as np

import glsim
import structure as st

ERR = 0.01


def gl(sim):
    return st.likelihoods_from_counts(sim["ref"], sim["alt"], ERR / 3)


def window_groups(Lw, fw, K):
    C, _ = st.covariance(Lw, fw[:, None], fw)
    w, v = np.linalg.eigh(C)
    o = np.argsort(w)[::-1]
    return st.hard_groups(w[o], v[:, o], K), st.axes_wigner(C)[0]


def part1():
    print("part1\tfst\tdepth\tsamples\tsites_in_window\tmedian_ARI\tlow_ARI(10th pct)\twigner_axes(median)")
    for fst in (0.25, 0.10, 0.05):
        for depth in (1, 3, 10, 30):
            sim = glsim.simulate([20, 16, 14], fst, m=40000, depth=depth, depth_spread=0.4,
                                 inbred=(0.5, 0.97), seed=5)
            L = gl(sim)
            f = st.pooled_frequencies(L)
            keep = (f > 0.05) & (f < 0.95)
            Lk, fk = L[keep], f[keep]
            truth = sim["labels"]
            for m in (25, 50, 100, 200, 400, 800, 1600):
                aris, axes = [], []
                for start in range(0, len(fk) - m, max(m, len(fk) // 25)):
                    lab, k = window_groups(Lk[start:start + m], fk[start:start + m], 2)
                    aris.append(st.adjusted_rand(lab, truth)); axes.append(k)
                print(f"part1\t{fst}\t{depth}\t50\t{m}\t{np.median(aris):.2f}\t{np.quantile(aris, 0.1):.2f}\t{np.median(axes):.0f}", flush=True)


def lostruct_matrix(Lw, fw, k=2):
    C, _ = st.covariance(Lw, fw[:, None], fw)
    D = st.offdiagonal(C)
    w, v = np.linalg.eigh(D)
    o = np.argsort(w)[::-1][:k]
    M = (v[:, o] * w[o]) @ v[:, o].T
    return M / np.linalg.norm(M)


def part2(depth=3, fst=0.10, seed=9):
    R, per = 80, 500
    region = np.repeat(np.arange(R), per)
    hist = np.zeros(R, int)
    B = list(range(10, 20)) + list(range(50, 55))
    Cr = list(range(30, 38)) + list(range(66, 70))
    hist[B] = 1; hist[Cr] = 2
    carriers_B = list(range(0, 6)) + list(range(20, 24))
    carriers_C = list(range(10, 16)) + list(range(36, 42))
    sim = glsim.simulate([20, 16, 14], fst, m=R * per, depth=depth, depth_spread=0.4, inbred=(0.5, 0.97),
                         seed=seed, region_of_site=region,
                         introgression=[dict(regions=B, carriers=carriers_B, fst=0.5),
                                        dict(regions=Cr, carriers=carriers_C, fst=0.5)])
    L = gl(sim)
    f = st.pooled_frequencies(L)
    keep = (f > 0.05) & (f < 0.95)
    Lk, fk, rk = L[keep], f[keep], region[keep]
    Ms = [lostruct_matrix(Lk[rk == r], fk[rk == r]) for r in range(R)]
    D = np.array([[np.linalg.norm(a - b) for b in Ms] for a in Ms])
    # classical MDS
    J = np.eye(R) - 1 / R
    Bm = -0.5 * J @ (D ** 2) @ J
    w, v = np.linalg.eigh(Bm)
    o = np.argsort(w)[::-1][:3]
    Y = v[:, o] * np.sqrt(np.maximum(w[o], 0))
    within = np.mean([D[i, j] for i in range(R) for j in range(R) if i != j and hist[i] == hist[j]])
    between = np.mean([D[i, j] for i in range(R) for j in range(R) if hist[i] != hist[j]])
    print(f"part2\tdepth {depth}\tfst {fst}\tcommon sites a region (median) {int(np.median(np.bincount(rk)))}\t"
          f"lostruct distance within a history {within:.2f}, between {between:.2f}")
    for k in (2, 3, 4, 5):
        cl = st.kmeans(Y, k)
        # silhouette
        sil = []
        for i in range(R):
            a = D[i, cl == cl[i]].sum() / max((cl == cl[i]).sum() - 1, 1)
            b = min(D[i, cl == c].mean() for c in set(cl) if c != cl[i])
            sil.append((b - a) / max(a, b))
        print(f"part2\tclusters {k}\tARI against the true histories {st.adjusted_rand(cl, hist):.2f}\tmean silhouette {np.mean(sil):.2f}", flush=True)
    cl = st.kmeans(Y, 3)
    # local truth
    alone, pooled = [], []
    for r in range(R):
        truth = sim["labels"].copy()
        if hist[r] == 1:
            truth[carriers_B] = 3
        if hist[r] == 2:
            truth[carriers_C] = 3
        K = len(np.unique(truth)) - 1
        m = rk == r
        lab_a, _ = window_groups(Lk[m], fk[m], K)
        mp = np.isin(rk, np.where(cl == cl[r])[0])
        lab_p, _ = window_groups(Lk[mp], fk[mp], K)
        alone.append(st.adjusted_rand(lab_a, truth)); pooled.append(st.adjusted_rand(lab_p, truth))
    alone, pooled = np.array(alone), np.array(pooled)
    for h, nm in enumerate(("background", "introgression B", "introgression C")):
        s = hist == h
        print(f"part2\t{nm}\tregions {int(s.sum())}\tARI region alone median {np.median(alone[s]):.2f} (worst {alone[s].min():.2f})\t"
              f"ARI regions of its cluster pooled median {np.median(pooled[s]):.2f} (worst {pooled[s].min():.2f})", flush=True)


if __name__ == "__main__":
    what = sys.argv[1] if len(sys.argv) > 1 else "both"
    if what in ("1", "both"):
        part1()
    if what in ("2", "both"):
        for depth in (3, 10):
            for fst in (0.10, 0.03):
                part2(depth=depth, fst=fst)
