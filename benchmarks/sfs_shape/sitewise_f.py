"""Windowed-spectrum spec §9, R4: how much does scoring each sample with its per-site F, instead of
its genome-wide F, change the window spectra and the calls?

    uv run --no-project --with numpy --with scipy python sitewise_f.py <sim.npz> <out.json> [n]

The simulation must carry `autozygous_segments` (simulate.py with an F list such as 0,0.5,0.99).

Three versions of each sample's F at each row:

- `genome`: the sample's planted coefficient, the same everywhere (what the spectrum fits use today);
- `true`: 0.99 inside the sample's planted autozygous segments, 0 outside;
- `segments`: a stand-in for windowed-f's segment model, then cut into segments as its segments file
  is. The stand-in is a two-state hidden Markov model per sample over the sites where the cohort holds
  at least half an expected non-reference copy, with the cohort frequency at F = 0 and the sample left
  out (local_autozygosity.md §3.2); F = 0.99 inbred, 0 not; transitions 1 − exp(−d/ℓ) with the mean
  lengths of the simulation's runs given the planted F (1 Mb / (1 − F) inbred, 1 Mb / F not); the
  leave-one-out probability α_{i−1}·T·β_i. No false-heterozygote rate and no cluster state: the
  simulation has neither paralogs nor contamination. Its segments: a new one where F moves by 0.05 or
  −ln(1 − F) by 0.25 from the current segment's value (local_autozygosity.md §4.2); every row takes
  the value of the last site at or before it.

Per window (2n truly variable rows, alternate rows fit and call), with every call made at the
`segments` F (what calling would use):

| arm | spectrum |
|---|---|
| genome | genome-wide blend fitted with `segments` F |
| window_fit_genome_F | window blend fitted with `genome` F |
| window_fit_segments_F | window blend fitted with `segments` F |
| window_fit_true_F | window blend fitted with `true` F |

Each window blend is pulled toward the genome-wide blend fitted with the same F. Reported per sample
class (by planted F): wrong genotypes per 1,000 true non-reference genotypes; and per window, the
total-variation distance of each window blend from the one fitted with the true F.
"""

import json
import sys
import time

import numpy as np

import sfslib as sl
from simulate import SEG_MEAN, autozygous_at

F_AZ = 0.99
MAX_WINDOWS = 20


def cohort_frequency(gl, iters=30):
    """Allele frequency per site at F = 0 by EM over the genotype likelihoods. → p (S,), E_j (S, N)."""
    lik = np.exp(gl - gl.max(axis=2, keepdims=True))
    S, N, _ = gl.shape
    p = np.full(S, 0.1)
    for _ in range(iters):
        pr = np.stack([(1 - p) ** 2, 2 * p * (1 - p), p ** 2], axis=-1)[:, None, :]
        post = lik * pr
        post /= post.sum(axis=2, keepdims=True)
        e = post[:, :, 1] + 2 * post[:, :, 2]
        p = np.clip(e.sum(axis=1) / (2 * N), 1e-9, 1 - 1e-9)
    return p, e


def segment_model(gl, pos, F_planted):
    """Leave-one-out P(inbred) at each site of each sample, from the stand-in HMM. → (S, N)."""
    S, N, _ = gl.shape
    lik = np.exp(gl - gl.max(axis=2, keepdims=True))
    p, e = cohort_frequency(gl)
    p_loo = (2 * N * p[:, None] - e) / (2 * N - 2) if N > 1 else p[:, None] + 0 * e
    p_loo = np.clip(p_loo, 1 / (4 * N), 1 - 1 / (4 * N))

    def emis(F):
        q = p_loo
        pr = np.stack([(1 - q) ** 2 * (1 - F) + (1 - q) * F, 2 * q * (1 - q) * (1 - F),
                       q ** 2 * (1 - F) + q * F], axis=-1)
        return (lik * pr).sum(axis=2)

    E = np.stack([emis(F_AZ), emis(0.0)], axis=-1)  # (S, N, 2): inbred, not
    Fp = np.clip(F_planted, 1e-3, 1 - 1e-3)
    l_az, l_naz = SEG_MEAN / (1 - Fp), SEG_MEAN / Fp
    d = np.r_[0, np.diff(pos)].astype(float)

    def trans(i):
        leave_az = 1 - np.exp(-d[i] / l_az)
        leave_naz = 1 - np.exp(-d[i] / l_naz)
        return leave_az, leave_naz

    alpha = np.empty((S, N, 2))
    a = np.stack([Fp, 1 - Fp], axis=-1)
    for i in range(S):
        if i:
            la, ln = trans(i)
            a = np.stack([a[:, 0] * (1 - la) + a[:, 1] * ln, a[:, 0] * la + a[:, 1] * (1 - ln)], axis=-1)
        alpha[i] = a  # predicted, before site i's emission
        a = a * E[i]
        a /= a.sum(axis=1, keepdims=True)
    beta = np.empty((S, N, 2))
    b = np.ones((N, 2))
    for i in range(S - 1, -1, -1):
        beta[i] = b
        eb = E[i] * b
        if i:
            la, ln = trans(i)
            b = np.stack([(1 - la) * eb[:, 0] + la * eb[:, 1], ln * eb[:, 0] + (1 - ln) * eb[:, 1]], axis=-1)
            b /= b.sum(axis=1, keepdims=True)
    loo = alpha * beta  # every site but i
    return loo[:, :, 0] / loo.sum(axis=2)


def to_segments(prob, site_pos, row_pos):
    """Cut each sample's per-site F into segments the way windowed-f does; F at every row."""
    F = F_AZ * prob
    S, N = F.shape
    seg_val = np.empty_like(F)
    for j in range(N):
        cur = F[0, j]
        for i in range(S):
            f = F[i, j]
            if abs(f - cur) >= 0.05 or abs(np.log1p(-cur) - np.log1p(-f)) >= 0.25:
                cur = f
            seg_val[i, j] = cur
    idx = np.clip(np.searchsorted(site_pos, row_pos, side="right") - 1, 0, S - 1)
    return seg_val[idx], int((np.diff(seg_val, axis=0) != 0).sum())


def main():
    inp, out = sys.argv[1], sys.argv[2]
    n = int(sys.argv[3]) if len(sys.argv) > 3 else 500
    t0 = time.time()
    d = np.load(inp)
    gl, truth, pos = d["gl"], d["truth"], d["position"]
    weight = d["weight"].astype(np.float64)
    F_planted = d["F"].astype(np.float64)
    N = gl.shape[1]
    auto = autozygous_at(pos, d["autozygous_segments"], N)
    var = truth.sum(axis=1) > 0
    grid = sl.make_grid()

    # the segment model's sites: at least half an expected copy in the cohort, as the first pass keeps
    p = np.concatenate([cohort_frequency(gl[s0:s0 + 20000].astype(np.float64))[0]
                        for s0 in range(0, len(gl), 20000)])
    sites = np.flatnonzero(2 * N * p >= 0.5)
    prob = segment_model(gl[sites].astype(np.float64), pos[sites], F_planted)
    F_seg, n_changes = to_segments(prob, pos[sites], pos)
    F_true = F_AZ * auto
    F_gen = np.broadcast_to(F_planted, F_true.shape)
    err = np.abs(F_seg - F_true)
    print(f"segment model {time.time() - t0:.0f}s: {len(sites)} sites, {n_changes} segment starts; "
          f"mean |F_seg − F_true| {err.mean():.3f}", flush=True)

    classes = sorted(set(F_planted.tolist()))
    res = {"input": inp, "samples": N, "planted_F": F_planted.tolist(), "segment_sites": int(len(sites)),
           "segment_starts": n_changes,
           "f_error_by_class": {str(c): float(err[:, F_planted == c].mean()) for c in classes},
           "windows": []}

    gi = np.unique(np.linspace(0, len(pos) - 1, min(len(pos), 60_000)).astype(int))
    genome = {}
    for name, Fx in (("genome", F_gen), ("segments", F_seg), ("true", F_true)):
        Lg = sl.site_loglik_sitewise(gl[gi], np.ascontiguousarray(Fx[gi]), grid)
        th, _ = sl.fit_parametric("theory", Lg, weight[gi], grid)
        genome[name] = sl.fit_blend(Lg, weight[gi], th, split="alternate")
    print(f"genome fits {time.time() - t0:.0f}s", flush=True)

    cv = np.cumsum(var)
    span = 2 * n
    k_avail = int(var.sum() // span)
    picks = np.unique(np.linspace(0, k_avail - 1, min(MAX_WINDOWS, k_avail)).round().astype(int))
    for k in picks:
        r0 = int(np.searchsorted(cv, k * span + 1))
        r1 = int(np.searchsorted(cv, (k + 1) * span + 1))
        rows = np.arange(r0, r1)
        tr, te = rows[(rows - r0) % 2 == 0], rows[(rows - r0) % 2 == 1]
        blends = {}
        for name, Fx in (("genome", F_gen), ("segments", F_seg), ("true", F_true)):
            Lt = sl.site_loglik_sitewise(gl[tr], np.ascontiguousarray(Fx[tr]), grid)
            blends[name] = sl.fit_blend(Lt, weight[tr], genome[name], split="alternate")
        g_te = gl[te].astype(np.float64)
        F_call = np.ascontiguousarray(F_seg[te])
        arms = {"genome": genome["segments"], "window_fit_genome_F": blends["genome"],
                "window_fit_segments_F": blends["segments"], "window_fit_true_F": blends["true"]}
        row = {"window": int(k), "start": int(pos[r0]), "end": int(pos[r1 - 1]) + 1,
               "tv_from_true": {a: float(0.5 * np.abs(blends[a] - blends["true"]).sum())
                                for a in ("genome", "segments")},
               "het_moment": {a: float((blends[a] * 2 * grid["nodes"] * (1 - grid["nodes"])).sum())
                              for a in blends},
               "arms": {}}
        t_te, w_te = truth[te], weight[te][:, None]
        for a, w in arms.items():
            post = sl.genotype_posteriors_sitewise(g_te, F_call, grid, w)
            wrong = post.argmax(axis=2) != t_te
            vt = t_te > 0
            row["arms"][a] = {str(c): {"true_variant_genotypes": float((vt * w_te)[:, F_planted == c].sum()),
                                       "wrong_true_variant": float(((wrong & vt) * w_te)[:, F_planted == c].sum()),
                                       "false_variant_clean": float(((wrong & ~vt) * w_te * (w_te < 50))[:, F_planted == c].sum())}
                              for c in classes}
        res["windows"].append(row)
        with open(out, "w") as fh:
            json.dump(res, fh)
    res["seconds"] = time.time() - t0
    with open(out, "w") as fh:
        json.dump(res, fh)
    print(f"{len(picks)} windows, {time.time() - t0:.0f}s", flush=True)


if __name__ == "__main__":
    main()
