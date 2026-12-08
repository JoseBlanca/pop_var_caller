"""Genetic groups in a real cohort, from pvc's first-pass genotype likelihoods (emissions.py).

    real_cohort.py <emissions.bin> <sample names, one a line> <hiddenDup positions tsv or -> <out prefix>

Writes <out>.samples.tsv (axis coordinates, hard group, membership, F against each representation)
and prints the axis tests."""

import sys
import time

import numpy as np

import emissions
import structure as st

ERR = 0.005
MIN_SAMPLES = 8


def counts_from_likelihoods(L, error=ERR):
    """Approximate (ref, alt) read counts that give these three likelihoods under a binomial read
    model: two log-likelihood differences, two unknowns. Used only to give the bootstrap's null the
    observed depth pattern."""
    ll = np.log(np.maximum(L, 1e-300))
    D0 = ll[..., 0] - ll[..., 1]
    D2 = ll[..., 2] - ll[..., 1]
    a11, a12 = np.log(2 * error), np.log(2 * (1 - error))
    det = a11 * a11 - a12 * a12
    alt = (D0 * a11 - D2 * a12) / det
    ref = (D2 * a11 - D0 * a12) / det
    return np.clip(np.rint(ref), 0, None).astype(int), np.clip(np.rint(alt), 0, None).astype(int)


def load(path, names_path, dup_path):
    d = emissions.load(path)
    names = [l.strip() for l in open(names_path) if l.strip()]
    assert len(names) == d["L"].shape[1], (len(names), d["L"].shape)
    keep = np.ones(len(d["position"]), bool)
    if dup_path != "-":
        dup = set()
        for line in open(dup_path):
            c, p = line.split()
            dup.add((int(c.replace("SL4.0ch", "")), int(p)))
        keep &= np.array([(int(c), int(p)) not in dup for c, p in zip(d["contig"], d["position"])])
    keep &= d["observed"].sum(1) >= MIN_SAMPLES
    print(f"# {path}: {len(keep)} sites, {int((~keep).sum())} left out (hiddenDup or < {MIN_SAMPLES} samples)")
    return {k: (v[keep] if isinstance(v, np.ndarray) and v.shape[:1] == keep.shape else v) for k, v in d.items()}, names


def main(path, names_path, dup_path, out):
    t = time.time()
    d, names = load(path, names_path, dup_path)
    L = d["L"]
    N = L.shape[1]
    f = st.pooled_frequencies(L)
    keep = (f > 0.05) & (f < 0.95)
    Lk, fk = L[keep], f[keep]
    print(f"# common sites (cohort frequency 0.05-0.95): {int(keep.sum())}; {time.time()-t:.0f}s")
    C, X = st.covariance(Lk, fk[:, None], fk)
    w = np.sort(np.linalg.eigvalsh(st.offdiagonal(C)))[::-1]
    print("# leading eigenvalues (zero diagonal):", " ".join(f"{x:.2f}" for x in w[:8]))
    k_w, _ = st.axes_wigner(C)
    k_tw, tw = st.axes_tracy_widom(X)
    odd = (d["contig"][keep] % 2).astype(int)
    k_sh, cors = st.axes_split_half(Lk, fk, groups_of_sites=odd, max_axes=8)
    print(f"axes: wigner {k_w}; tracy-widom {k_tw} ({' '.join(f'{x:.1f}' for x in tw[:8])}); "
          f"split-half by chromosome {k_sh} ({' '.join(f'{c:.2f}' for c in cors)})", flush=True)
    import os
    if os.environ.get("SKIP_BOOTSTRAP"):
        K = int(sys.argv[5]) if len(sys.argv) > 5 else k_w
        return finish(d, names, Lk, fk, K, out, t, N)
    thin = np.arange(L.shape[0]) % max(1, L.shape[0] // 20000) == 0
    ref, alt = counts_from_likelihoods(L[thin])
    depth = ref + alt
    Lb = st.likelihoods_from_counts(ref, alt, ERR / 3)
    fb = st.pooled_frequencies(Lb)
    kb = (fb > 0.05) & (fb < 0.95)
    F0 = np.clip(st.inbreeding_against(Lb[kb], np.repeat(fb[kb, None], N, 1)), 0, 1)
    k_bs, detail = st.axes_bootstrap(Lb, depth, fb, ERR / 3, F=F0, max_axes=8, reps=19)
    print(f"axes: bootstrap {k_bs} on {int(thin.sum())} sites; " +
          "; ".join(f"axis {a}: {o:.3f} vs null median {m:.3f} max {mx:.3f} p {p:.2f}" for a, o, m, mx, p in detail), flush=True)
    print(f"# median reads a sample a site (recovered): {np.median(depth[depth > 0]):.1f}; {time.time()-t:.0f}s")
    K = int(sys.argv[5]) if len(sys.argv) > 5 else k_bs
    return finish(d, names, Lk, fk, K, out, t, N)


def finish(d, names, Lk, fk, K, out, t, N):
    Pi, C2, w2, V, it = st.pcangsd(Lk, fk, K) if K > 0 else st.pcangsd(Lk, fk, 0)
    lab = st.hard_groups(w2, V, K)
    if K > 0:
        Q0 = np.full((N, K + 1), 0.02); Q0[np.arange(N), lab] = 1; Q0 /= Q0.sum(1, keepdims=True)
        Q, Fr, _ = st.admixture(Lk, K + 1, Q0=Q0)
        _, lev = st.loo_continuous(st.dosage(st.posterior(Lk, Pi)), V[:, :K])
    else:
        Q = np.ones((N, 1)); lev = np.full(N, 1 / N)
    # F against the pooled frequency and against the continuous frequency (both leave-one-out)
    e_pool = st.dosage(st.posterior(Lk, fk[:, None]))
    F_pool = st.inbreeding_against(Lk, st.loo_pooled(e_pool))
    if K > 0:
        Pc, _ = st.loo_continuous(st.dosage(st.posterior(Lk, Pi)), V[:, :K])
        F_cont = st.inbreeding_against(Lk, Pc)
    else:
        F_cont = F_pool
    with open(out + ".samples.tsv", "w") as fh:
        fh.write("sample\tgroup\t" + "\t".join(f"axis{j+1}" for j in range(max(K, 2))) + "\t" +
                 "\t".join(f"Q{g+1}" for g in range(Q.shape[1])) + "\tleverage\tF_pooled\tF_continuous\n")
        for i, n in enumerate(names):
            fh.write(f"{n}\t{lab[i]}\t" + "\t".join(f"{V[i, j]:.4f}" for j in range(max(K, 2))) + "\t" +
                     "\t".join(f"{q:.3f}" for q in Q[i]) + f"\t{lev[i]:.3f}\t{F_pool[i]:.3f}\t{F_cont[i]:.3f}\n")
    print(f"# K={K}, PCAngsd iterations {it}, group sizes {np.bincount(lab).tolist()}; {time.time()-t:.0f}s")
    np.savez_compressed(out + ".npz", V=V, eig=w2)


if __name__ == "__main__":
    main(*sys.argv[1:5])
