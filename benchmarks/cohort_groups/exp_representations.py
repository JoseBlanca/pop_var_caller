"""What each representation of structure gives the genotype prior, on simulated cohorts (glsim).

For each sample, its frequency at every site with the sample left out, from:
  pooled      the whole cohort (pvc today);
  hard        its own k-means group on the leading axes;
  soft        NGSadmix membership (Q) times group frequencies;
  continuous  PCAngsd: a straight line in the axis coordinates;
  truth       the simulation's frequency for that sample.
Then, per sample: its inbreeding coefficient fitted against those frequencies, and its genotypes
called (most probable under the prior with that coefficient): true heterozygotes found and false
heterozygotes, over every site where the cohort carries the alternative allele.
The number of axes is the true one (groups - 1), so this isolates the representation."""

import sys
import time

import numpy as np

import glsim
import structure as st

ERR = 0.01
SHRINK_COPIES = 10.0


def frequencies_all_sites(L, f, keep, K, sim_labels=None):
    N = L.shape[1]
    out = {}
    e_pool = st.dosage(st.posterior(L, f[:, None]))
    out["pooled"] = st.loo_pooled(e_pool)
    if K == 0:
        for k in ("hard", "soft", "soft_shrunk", "continuous"):
            out[k] = out["pooled"]
        return out, None
    Pi_k, C, w, V, _ = st.pcangsd(L[keep], f[keep], K)
    # hard groups
    lab = st.hard_groups(w, V, K)
    e_grp = np.empty_like(e_pool)
    for g in np.unique(lab):
        m = lab == g
        fg = st.pooled_frequencies(L[:, m])
        e_grp[:, m] = st.dosage(st.posterior(L[:, m], fg[:, None]))
    out["hard"] = st.loo_pooled(e_grp, lab)
    # soft: Q from the common sites, group frequencies at every site with Q fixed
    Q0 = np.full((N, K + 1), 0.02)
    Q0[np.arange(N), lab] = 1
    Q0 /= Q0.sum(1, keepdims=True)
    Q, Fr_k, _ = st.admixture(L[keep], K + 1, Q0=Q0, iters=300)
    Fr = admixture_frequencies(L, Q)
    e_soft = st.dosage(st.posterior(L, np.clip(Fr @ Q.T, st.EPS, 1 - st.EPS)))
    out["soft"] = st.loo_admixture(e_soft, Q, Fr)
    # soft, pulled towards the cohort frequency by SHRINK_COPIES pseudo-copies: a sample whose
    # groups hold n samples' worth of membership keeps weight 2n / (2n + SHRINK_COPIES)
    n_g = Q.sum(0)
    n_i = Q @ n_g - 1  # its groups' size without itself
    wgt = (2 * n_i / (2 * n_i + SHRINK_COPIES))[None, :]
    out["soft_shrunk"] = np.clip(wgt * out["soft"] + (1 - wgt) * out["pooled"], st.EPS, 1 - st.EPS)
    # continuous: the line in the axis coordinates, iterated a few times at every site
    Vk = V[:, :K]
    Pi = np.repeat(f[:, None], N, 1)
    D = np.column_stack([np.ones(N), Vk])
    H = D @ np.linalg.pinv(D)
    for _ in range(10):
        e = st.dosage(st.posterior(L, Pi))
        Pi = np.clip((e @ H.T) / 2, st.EPS, 1 - st.EPS)
    out["continuous"], lev = st.loo_continuous(e, Vk)
    return out, dict(labels=lab, Q=Q, leverage=lev, eigvals=w)


def admixture_frequencies(L, Q, iters=60):
    S = L.shape[0]
    G = Q.shape[1]
    Fr = np.full((S, G), 0.5)
    for _ in range(iters):
        Pi = np.clip(Fr @ Q.T, st.EPS, 1 - st.EPS)
        e = st.dosage(st.posterior(L, Pi))
        a = (Q[None] * Fr[:, None]) / Pi[..., None]
        b = (Q[None] * (1 - Fr[:, None])) / (1 - Pi)[..., None]
        A = (e[..., None] * a).sum(1)
        B = ((2 - e)[..., None] * b).sum(1)
        Fr = np.clip(A / (A + B), st.EPS, 1 - st.EPS)
    return Fr


def score(L, P, g, F):
    post = st.posterior(L, P, F[None, :])
    call = post.argmax(-1)
    het = g == 1
    return (call[het] == 1).sum(), ((call == 1) & ~het).sum(), het.sum()


def run(name, kw, K, m=20000, seed=11, depth=None):
    t = time.time()
    sim = glsim.simulate(m=m, seed=seed, **kw)
    L = st.likelihoods_from_counts(sim["ref"], sim["alt"], ERR / 3)
    var = sim["g"].sum(1) > 0
    L, g = L[var], sim["g"][var]
    f = st.pooled_frequencies(L)
    keep = (f > 0.05) & (f < 0.95)
    freqs, info = frequencies_all_sites(L, f, keep, K)
    freqs["truth"] = np.clip(sim["Pi_true"][var], st.EPS, 1 - st.EPS)
    N = L.shape[1]
    lab = sim["labels"]
    Ftrue = sim["F"]
    kind = np.where(lab < 0, "admixed", np.where(Ftrue > 0, "inbred", "outbred"))
    rows = []
    for rep, P in freqs.items():
        Fh = st.inbreeding_against(L[::2], P[::2])
        Fc = np.clip(Fh, 0, 0.99)
        for cls in ("outbred", "admixed", "inbred"):
            m_ = kind == cls
            if not m_.any():
                continue
            found, false, total = score(L[:, m_], P[:, m_], g[:, m_], Fc[m_])
            rows.append((name, rep, cls, int(m_.sum()), f"{Fh[m_].min():.2f}", f"{Fh[m_].max():.2f}",
                         int(total), int(found), int(false)))
    for r in rows:
        print("\t".join(map(str, r)), flush=True)
    extra = ""
    if info is not None:
        ari = st.adjusted_rand(info["labels"][lab >= 0], lab[lab >= 0])
        extra = f"ARI(pure samples)={ari:.2f} max leverage={info['leverage'].max():.2f}"
    print(f"# {name}: {int(var.sum())} variable sites, {int(keep.sum())} common; {extra}; {time.time()-t:.0f}s", flush=True)


BASE = dict(depth=3, depth_spread=0.4)
SCEN = {
    "three_fst25_n50": (dict(groups=[20, 14, 8], fst=0.25, inbred=None, admixed=[(4, [0.5, 0.5, 0]), (4, [0, 0.5, 0.5])], **BASE), 2),
    "three_fst05_n50": (dict(groups=[20, 14, 8], fst=0.05, inbred=None, admixed=[(4, [0.5, 0.5, 0]), (4, [0, 0.5, 0.5])], **BASE), 2),
    "three_fst25_n50_inbred": (dict(groups=[20, 14, 8], fst=0.25, admixed=[(4, [0.5, 0.5, 0]), (4, [0, 0.5, 0.5])],
                                    inbred=np.array([0.97 if i % 2 else 0 for i in range(42)] + [0] * 8), **BASE), 2),
    "three_fst25_n50_10x": (dict(groups=[20, 14, 8], fst=0.25, admixed=[(4, [0.5, 0.5, 0]), (4, [0, 0.5, 0.5])],
                                 depth=10, depth_spread=0.4), 2),
    "small_group_fst25_n30": (dict(groups=[14, 13, 3], fst=0.25, **BASE), 2),
    "few_fst25_n8": (dict(groups=[4, 4], fst=0.25, **BASE), 1),
    "one_group_n50": (dict(groups=[50], fst=0, inbred=(0.5, 0.97), **BASE), 0),
}

if __name__ == "__main__":
    print("scenario\tfrequencies\tclass\tsamples\tF_min\tF_max\ttrue_hets\tfound\tfalse_hets")
    for n in sys.argv[1:] or list(SCEN):
        kw, K = SCEN[n]
        run(n, kw, K)
