"""Does "a smooth curve plus one peak" describe a window's spectrum as well as the window's own
empirical spectrum?

    uv run --no-project --with numpy --with scipy python peak.py <in.npz> <eval.json> <params.toml> <window_bp> <out.json>

An introgression (or any segment where two diverged haplotypes meet) puts many variable sites at one
frequency: the share of the cohort carrying the haplotype that differs from the reference. So a
window's spectrum may be a smooth background plus one peak. Two such models, each fitted on the
window's training blocks and scored on its test blocks, exactly as evaluate.py's regional fits:

- **genome blend + peak** (2 numbers per window): the genome-wide blend from <eval.json>, plus a
  point mass m at one grid frequency p.
- **genome blend, diversity** (1 number per window): every variable-frequency weight of the genome-wide
  blend multiplied by one factor, the invariant mass taking up the difference;
- **genome blend, diversity + peak** (3 numbers per window): that, plus one point mass;
- **window theory + peak** (6 numbers per window): the theoretical shape fitted to the window, then a
  point mass added on top of it (fitted after the shape, not jointly).

The peak's frequency p is chosen among the grid's 120 cells, and its mass m in [0, 0.5], by the
training reads. Scores are compared, window by window, with evaluate.py's own regional versions
(the window's theory alone, its empirical spectrum, and its blend toward the genome-wide blend),
all relative to the genome-wide blend, in nats on the window's held-out reads.
"""

import json
import sys

import numpy as np

import evaluate as ev
import sfslib as sl

M_GRID = np.concatenate([[0.0], np.geomspace(1e-5, 0.5, 60)])


def add_peak(L, mult, bg):
    """Best point mass on top of background weights bg: (1 − m)·bg + m at one grid cell.
    Returns (weights, cell index, m); m = 0 when no peak raises the training reads' probability."""
    lbg = np.log(np.maximum(bg, 1e-300))
    LA = sl.logsumexp(L + lbg[None, :], axis=1)  # (S,) log probability of each site under bg
    cells = np.arange(1, L.shape[1] - 1)
    R = np.exp(np.clip(L[:, cells] - LA[:, None], -50, 50))  # (S, C) site likelihood at cell / under bg
    best_gain, best_k, best_m = 0.0, 0, 0.0
    for m in M_GRID[1:]:
        # gain in training log-likelihood from moving mass m of bg onto each cell
        gain = mult @ np.log1p(m * (R - 1.0))
        k = int(np.argmax(gain))
        if gain[k] > best_gain:
            best_gain, best_k, best_m = float(gain[k]), int(cells[k]), float(m)
    w = (1 - best_m) * bg
    if best_m > 0:
        w[best_k] += best_m
    return w, best_k, best_m


S_GRID = np.geomspace(0.1, 10, 31)


def scale_diversity(bg, scale):
    """bg with every non-invariant weight multiplied by `scale` and the f = 0 mass taking up the
    difference (scale capped so that mass stays non-negative)."""
    seg_mass = 1 - bg[0]
    scale = min(scale, 0.999 / seg_mass)
    w = bg * scale
    w[0] = 1 - seg_mass * scale
    return w


def fit_diversity(L, mult, bg, peak):
    """Best diversity scale on bg (1 number), with or without one peak on top (2 more)."""
    best = None
    for sc in S_GRID:
        w = scale_diversity(bg, sc)
        k, m = 0, 0.0
        if peak:
            w, k, m = add_peak(L, mult, w)
        ll = sl.total_loglik(w, L, mult)
        if best is None or ll > best[0]:
            best = (ll, w, sc, k, m)
    return best[1:]


def main(inp, evj, params, window_bp, out):
    r = json.load(open(evj))
    d = sl.load_cohort(inp, params)
    pos, contig = d["position"].astype(np.int64), d["contig"]
    weight = d["weight"].astype(np.float64)
    grid = sl.make_grid()
    F = ev.estimate_F(d["gl"][weight == 1][::3], grid)
    code = np.unique(contig, return_inverse=True)[1]
    train = ((pos // 20000 + code) % 2) == 0
    window = code * 10 ** 10 + pos // window_bp
    w_p4 = np.array(r["weights"]["pvc4"])
    w_gb = np.array(r["weights"]["blend"])
    prior = {row["region"]: row["scores"] for row in r["regions"]}
    rows = []
    for wid in np.unique(window):
        if wid not in prior:
            continue
        idx = np.where(window == wid)[0]
        L = sl.site_loglik_mixture(d, F, grid, rows=idx)
        tr, te = train[idx], ~train[idx]
        mult = weight[idx]
        base = sl.total_loglik(w_p4, L[te], mult[te])
        gb = sl.total_loglik(w_gb, L[te], mult[te]) - base
        w_a, ka, ma = add_peak(L[tr], mult[tr], w_gb)
        w_t, _ = sl.fit_parametric("theory", L[tr], mult[tr], grid)
        w_b, kb, mb = add_peak(L[tr], mult[tr], w_t)
        w_d, sd, _, _ = fit_diversity(L[tr], mult[tr], w_gb, peak=False)
        w_dp, sdp, kdp, mdp = fit_diversity(L[tr], mult[tr], w_gb, peak=True)
        sc = {"genome_blend_plus_peak": sl.total_loglik(w_a, L[te], mult[te]) - base - gb,
              "genome_blend_diversity": sl.total_loglik(w_d, L[te], mult[te]) - base - gb,
              "genome_blend_diversity_plus_peak": sl.total_loglik(w_dp, L[te], mult[te]) - base - gb,
              "window_theory_plus_peak": sl.total_loglik(w_b, L[te], mult[te]) - base - gb}
        for k in ("region_theory", "region_empirical", "region_blend_to_genome"):
            sc[k] = prior[wid][k] - prior[wid]["genome_blend"]
        rows.append({"window": int(wid), "contig": str(contig[idx[0]]), "start": int(pos[idx[0]] // window_bp * window_bp),
                     "evidence_train": int(((weight[idx] == 1) & tr).sum()),
                     "evidence_test": int(((weight[idx] == 1) & te).sum()),
                     "peak_on_genome_blend": [float(grid["nodes"][ka]), ma],
                     "peak_on_window_theory": [float(grid["nodes"][kb]), mb],
                     "diversity_scale": float(sd),
                     "diversity_plus_peak": [float(sdp), float(grid["nodes"][kdp]), mdp],
                     "scores_vs_genome_blend": sc})
        print(f"{rows[-1]['contig']}:{rows[-1]['start']} " +
              " ".join(f"{k}={v:+.1f}" for k, v in sc.items()), flush=True)
    json.dump({"window_bp": window_bp, "windows": rows}, open(out, "w"))


if __name__ == "__main__":
    a = sys.argv[1:]
    main(a[0], a[1], a[2], int(a[3]), a[4])
