"""Does "a smooth curve plus one peak" describe a window's spectrum as well as the window's own
empirical spectrum?

    uv run --no-project --with numpy --with scipy python peak.py <in.npz> <eval.json> <params.toml> <window_bp> <out.json>

Needs <in>.counts.npy next to <in.npz> (npz_member_to_npy.py <in.npz> counts <in>.counts.npy).

An introgression (or any segment where two diverged haplotypes meet) puts many variable sites at one
frequency: the share of the cohort carrying the haplotype that differs from the reference. So a
window's spectrum may be a smooth background plus one peak. Two such models, each fitted on the
window's training blocks and scored on its test blocks, exactly as evaluate.py's regional fits:

- **genome blend + peak** (2 numbers per window): the genome-wide blend from <eval.json>, plus a
  point mass m at one grid frequency p.
- **genome blend, diversity** (1 number per window): every variable-frequency weight of the genome-wide
  blend multiplied by one factor, the invariant mass taking up the difference;
- **genome blend, diversity + peak** (3 numbers per window): that, plus one point mass;
- **genome blend, visible diversity** (1 number) and **visible diversity + peak** (3 numbers): as the
  two above, but the factor applies only to frequencies of at least 1 in 2N for N samples, the ones
  the cohort can see; the invariant mass and the rarer cells take up the difference;
- **window theory + peak** (6 numbers per window): the theoretical shape fitted to the window, then a
  point mass added on top of it (fitted after the shape, not jointly).

The peak's frequency p is chosen among the grid's 120 cells, and its mass m in [0, 0.5], by the
training reads. Scores are compared, window by window, with the window's theory alone, its empirical spectrum and
its blend toward the genome-wide blend (refitted here with the same inbreeding coefficients), all
relative to the genome-wide blend, in nats on the window's held-out reads.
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


S_GRID_VISIBLE = np.geomspace(0.05, 20, 41)


def scale_visible_diversity(bg, scale, visible):
    """bg with the weights at frequencies the cohort can see (`visible`, f ≥ 1/2N, below 1) multiplied
    by `scale`; the invariant mass and the unseen rare cells take up the difference in proportion."""
    vis = bg[visible].sum()
    scale = min(scale, 0.999 * (1 - bg[-1]) / vis)
    w = bg.copy()
    w[visible] *= scale
    rest = ~visible
    rest[-1] = False  # the f = 1 mass is visible to any cohort; keep it
    w[rest] *= (1 - w[visible].sum() - bg[-1]) / bg[rest].sum()
    return w


def fit_diversity(L, mult, bg, peak, visible=None):
    """Best diversity scale on bg (1 number), with or without one peak on top (2 more). With
    `visible`, the scale applies only to the frequencies the cohort can see."""
    best = None
    for sc in (S_GRID if visible is None else S_GRID_VISIBLE):
        w = scale_diversity(bg, sc) if visible is None else scale_visible_diversity(bg, sc, visible)
        k, m = 0, 0.0
        if peak:
            w, k, m = add_peak(L, mult, w)
        ll = sl.total_loglik(w, L, mult)
        if best is None or ll > best[0]:
            best = (ll, w, sc, k, m)
    return best[1:]


class RowReader:
    """Rows of a plain .npy read with ordinary file reads (no memory map, so pages read are not kept
    resident): rows(idx) reads the contiguous span from min(idx) to max(idx) in blocks of BLOCK rows
    and keeps only the rows asked for."""

    BLOCK = 20000

    def __init__(self, path):
        from numpy.lib import format as npf
        self.fh = open(path, "rb")
        version = npf.read_magic(self.fh)
        read = {(1, 0): npf.read_array_header_1_0, (2, 0): npf.read_array_header_2_0}[version]
        self.shape, _, self.dtype = read(self.fh)
        self.offset = self.fh.tell()
        self.row_bytes = int(np.prod(self.shape[1:])) * self.dtype.itemsize

    def rows(self, idx):
        idx = np.asarray(idx)
        out = np.empty((len(idx),) + tuple(self.shape[1:]), self.dtype)
        if len(idx) == 0:
            return out
        order = np.argsort(idx, kind="stable")
        sidx = idx[order]
        for b0 in range(int(sidx[0]), int(sidx[-1]) + 1, self.BLOCK):
            lo, hi = np.searchsorted(sidx, [b0, b0 + self.BLOCK])
            if lo == hi:
                continue
            n = min(self.BLOCK, self.shape[0] - b0)
            self.fh.seek(self.offset + b0 * self.row_bytes)
            blk = np.frombuffer(self.fh.read(n * self.row_bytes), self.dtype).reshape((n,) + tuple(self.shape[1:]))
            out[order[lo:hi]] = blk[sidx[lo:hi] - b0]
        return out


def main(inp, evj, params, window_bp, out):
    r = json.load(open(evj))
    # small arrays from the .npz; the read counts from <in>.counts.npy (npz_member_to_npy.py),
    # memory-mapped, so only one window's rows are in memory at a time
    z = np.load(inp)
    pos, contig = z["position"].astype(np.int64), z["contig"]
    weight = z["weight"].astype(np.float64)
    counts = RowReader(inp[:-4] + ".counts.npy")
    samples = list(z["samples"])
    cal = sl.read_calibration(params, samples)
    s_noisy = float(cal["noisy_share"])

    def build(idx, multiplier):
        # 20,000 rows at a time: gl_from_counts' float64 intermediates stay near 100 MB
        return np.concatenate([sl.gl_from_counts(counts.rows(idx[i:i + 20000]), multiplier)
                               .astype(np.float32) for i in range(0, len(idx), 20000)])

    def cohort(idx):
        out = {"gl": build(idx, cal["multiplier"]), "noisy_share": s_noisy}
        if s_noisy > 0:
            out["gl_noisy"] = build(idx, cal["noisy_multiplier"])
        return out

    d = {"samples": samples}
    grid = sl.make_grid()
    # inbreeding from every ninth position with evidence (evaluate.py uses every third; a ninth keeps
    # this step under 1 GB). Every version below is fitted and scored with these same F.
    F = ev.estimate_F(cohort(np.where(weight == 1)[0][::9])["gl"], grid)
    code = np.unique(contig, return_inverse=True)[1]
    train = ((pos // 20000 + code) % 2) == 0
    window = code * 10 ** 10 + pos // window_bp
    w_p4 = np.array(r["weights"]["pvc4"])
    w_gb = np.array(r["weights"]["blend"])
    prior = {row["region"]: row["scores"] for row in r["regions"]}
    n_samples = len(d["samples"])
    nodes = grid["nodes"]
    visible = (nodes >= 1 / (2 * n_samples)) & (nodes < 1)
    rows = []
    for wid in np.unique(window):
        if wid not in prior:
            continue
        idx = np.where(window == wid)[0]
        L = sl.site_loglik_mixture(cohort(idx), F, grid)
        tr, te = train[idx], ~train[idx]
        mult = weight[idx]
        base = sl.total_loglik(w_p4, L[te], mult[te])
        gb = sl.total_loglik(w_gb, L[te], mult[te]) - base
        w_a, ka, ma = add_peak(L[tr], mult[tr], w_gb)
        w_t, _ = sl.fit_parametric("theory", L[tr], mult[tr], grid)
        w_b, kb, mb = add_peak(L[tr], mult[tr], w_t)
        w_d, sd, _, _ = fit_diversity(L[tr], mult[tr], w_gb, peak=False)
        w_dp, sdp, kdp, mdp = fit_diversity(L[tr], mult[tr], w_gb, peak=True)
        w_v, sv, _, _ = fit_diversity(L[tr], mult[tr], w_gb, peak=False, visible=visible)
        w_vp, svp, kvp, mvp = fit_diversity(L[tr], mult[tr], w_gb, peak=True, visible=visible)
        sc = {"genome_blend_plus_peak": sl.total_loglik(w_a, L[te], mult[te]) - base - gb,
              "genome_blend_diversity": sl.total_loglik(w_d, L[te], mult[te]) - base - gb,
              "genome_blend_diversity_plus_peak": sl.total_loglik(w_dp, L[te], mult[te]) - base - gb,
              "genome_blend_visible_diversity": sl.total_loglik(w_v, L[te], mult[te]) - base - gb,
              "genome_blend_visible_diversity_plus_peak": sl.total_loglik(w_vp, L[te], mult[te]) - base - gb,
              "window_theory_plus_peak": sl.total_loglik(w_b, L[te], mult[te]) - base - gb}
        sc["region_theory"] = sl.total_loglik(w_t, L[te], mult[te]) - base - gb
        sc["region_empirical"] = sl.total_loglik(sl.fit_empirical(L[tr], mult[tr], grid), L[te], mult[te]) - base - gb
        sc["region_blend_to_genome"] = sl.total_loglik(sl.fit_blend(L[tr], mult[tr], w_gb), L[te], mult[te]) - base - gb
        rows.append({"window": int(wid), "contig": str(contig[idx[0]]), "start": int(pos[idx[0]] // window_bp * window_bp),
                     "evidence_train": int(((weight[idx] == 1) & tr).sum()),
                     "evidence_test": int(((weight[idx] == 1) & te).sum()),
                     "peak_on_genome_blend": [float(grid["nodes"][ka]), ma],
                     "peak_on_window_theory": [float(grid["nodes"][kb]), mb],
                     "diversity_scale": float(sd),
                     "diversity_plus_peak": [float(sdp), float(grid["nodes"][kdp]), mdp],
                     "visible_diversity": float(sv),
                     "visible_diversity_plus_peak": [float(svp), float(grid["nodes"][kvp]), mvp],
                     "scores_vs_genome_blend": sc})
        print(f"{rows[-1]['contig']}:{rows[-1]['start']} " +
              " ".join(f"{k}={v:+.1f}" for k, v in sc.items()), flush=True)
    json.dump({"window_bp": window_bp, "windows": rows}, open(out, "w"))


if __name__ == "__main__":
    a = sys.argv[1:]
    main(a[0], a[1], a[2], int(a[3]), a[4])
