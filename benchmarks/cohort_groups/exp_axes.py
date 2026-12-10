"""How many axes are real: four tests on simulated cohorts (glsim), across group structure, cohort
size, depth, inbreeding and read-error artefacts. Prints one TSV row per scenario and replicate."""

import os
import sys
import time

import numpy as np

import glsim
import structure as st

ERR = 0.01


def run(name, sim_kw, reps=3, boot_reps=19, m=20000):
    for r in range(reps):
        t = time.time()
        sim = glsim.simulate(m=m, seed=100 * r + 7, **sim_kw)
        L = st.likelihoods_from_counts(sim["ref"], sim["alt"], ERR / 3)
        f = st.pooled_frequencies(L)
        keep = (f > 0.05) & (f < 0.95)
        Lk, fk = L[keep], f[keep]
        C, X = st.covariance(Lk, fk[:, None], fk)
        k_w, _ = st.axes_wigner(C)
        k_tw, tw = st.axes_tracy_widom(X)
        k_sh, cors = st.axes_split_half(Lk, fk)
        # F of each sample against the pooled frequency, for the bootstrap's null
        F = np.clip(st.inbreeding_against(Lk[::4], np.repeat(fk[::4, None], L.shape[1], 1)), 0, 1)
        k_bs, detail = st.axes_bootstrap(L, sim["depth"], f, ERR / 3, F=F, reps=boot_reps, max_axes=5)
        print("\t".join(map(str, [name, r, L.shape[1], int(keep.sum()), k_w, k_tw, k_bs, k_sh,
                                  " ".join(f"{x:.1f}" for x in tw[:4]),
                                  " ".join(f"{c:.2f}" for c in cors[:4]),
                                  " ".join(f"{p:.2f}" for *_, p in detail),
                                  f"{time.time() - t:.0f}s"])), flush=True)


SCEN = {
    # one group
    "one_n50_3x": dict(groups=[50], fst=0, depth=3, depth_spread=0.4),
    "one_n50_3x_inbred": dict(groups=[50], fst=0, depth=3, depth_spread=0.4, inbred=(0.7, 0.97)),
    "one_n10_3x_inbred": dict(groups=[10], fst=0, depth=3, depth_spread=0.4, inbred=(0.7, 0.97)),
    "one_n50_1x_inbred": dict(groups=[50], fst=0, depth=1, depth_spread=0.4, inbred=(0.7, 0.97)),
    "one_n50_30x_inbred": dict(groups=[50], fst=0, depth=30, depth_spread=0.4, inbred=(0.7, 0.97)),
    "one_n200_3x_inbred": dict(groups=[200], fst=0, depth=3, depth_spread=0.4, inbred=(0.7, 0.97)),
    # one group with read-error artefacts
    "one_n50_3x_noisybatch": dict(groups=[50], fst=0, depth=3, depth_spread=0.4, inbred=(0.7, 0.97),
                                  error_by_sample=[0.04] * 15 + [0.01] * 35),
    "one_n50_3x_errorprone": dict(groups=[50], fst=0, depth=3, depth_spread=0.4, inbred=(0.7, 0.97),
                                  error_prone=(0.05, list(range(15)), 0.3)),
    # three groups
    "three_fst25_n50_3x": dict(groups=[24, 16, 10], fst=0.25, depth=3, depth_spread=0.4, inbred=(0.5, 0.97)),
    "three_fst05_n50_3x": dict(groups=[24, 16, 10], fst=0.05, depth=3, depth_spread=0.4, inbred=(0.5, 0.97)),
    "three_fst01_n50_3x": dict(groups=[24, 16, 10], fst=0.01, depth=3, depth_spread=0.4, inbred=(0.5, 0.97)),
    "three_fst05_n50_1x": dict(groups=[24, 16, 10], fst=0.05, depth=1, depth_spread=0.4, inbred=(0.5, 0.97)),
    "three_fst01_n50_30x": dict(groups=[24, 16, 10], fst=0.01, depth=30, depth_spread=0.4, inbred=(0.5, 0.97)),
    # few samples
    "two_fst25_n6_3x": dict(groups=[3, 3], fst=0.25, depth=3, depth_spread=0.4, inbred=(0.5, 0.97)),
    "three_fst25_n6_3x": dict(groups=[2, 2, 2], fst=0.25, depth=3, depth_spread=0.4, inbred=(0.5, 0.97)),
    "two_fst05_n10_3x": dict(groups=[5, 5], fst=0.05, depth=3, depth_spread=0.4, inbred=(0.5, 0.97)),
    "three_fst25_n10_3x": dict(groups=[4, 3, 3], fst=0.25, depth=3, depth_spread=0.4, inbred=(0.5, 0.97)),
    # admixed
    "two_fst10_n50_admixed_3x": dict(groups=[20, 20], fst=0.10, depth=3, depth_spread=0.4, inbred=(0.5, 0.97),
                                     admixed=[(5, [0.5, 0.5]), (5, [0.25, 0.75])]),
}

if __name__ == "__main__":
    names = sys.argv[1:] or list(SCEN)
    print("scenario\trep\tsamples\tsites\twigner\ttracy_widom\tbootstrap\tsplit_half\ttw_stats\thalf_corr\tboot_p\ttime")
    for n in names:
        run(n, SCEN[n])
