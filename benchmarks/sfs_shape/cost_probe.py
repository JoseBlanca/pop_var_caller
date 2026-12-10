"""Windowed-spectrum spec §8 and §9 R7: how much does grouping a site's samples by identical
(genotype likelihoods on the Phred scale, F) save when building the site-by-cell matrix?

    uv run --no-project --with numpy --with scipy python cost_probe.py <sim.npz> [rows]

The emission file stores each sample's likelihoods as three Phred bytes relative to the best genotype
(capped at 255), so samples with the same bytes and the same F give the same factor. For `rows`
evenly spaced rows (default 20,000), the matrix is built (a) per sample, as sfslib.site_loglik does,
and (b) once per distinct (bytes, F) pattern at each site, raised to its count. Reported: the mean
number of distinct patterns per site, both wall times, and the largest difference between the two
matrices (after the same Phred rounding, they must agree to rounding error).
"""

import sys
import time

import numpy as np

import sfslib as sl


def phred_bytes(gl):
    """(S, N, 3) natural-log likelihoods → Phred relative to the best, rounded and capped at 255."""
    g = gl - gl.max(axis=2, keepdims=True)
    return np.minimum(np.rint(-10 * g / np.log(10)), 255).astype(np.uint8)


def grouped(pb, F, grid):
    base, delta = sl._sitewise_terms(grid)
    S, N, _ = pb.shape
    out = np.empty((S, len(grid["nodes"])))
    patterns = 0
    for i in range(S):
        key = np.concatenate([pb[i].astype(np.float64), F[:, None]], axis=1)
        uniq, counts = np.unique(key, axis=0, return_counts=True)
        patterns += len(uniq)
        lik = 10 ** (-uniq[:, :3] / 10)
        m = lik @ base.T + uniq[:, 3:4] * (lik @ delta.T)   # (patterns, K)
        out[i] = counts @ np.log(np.maximum(m, 1e-300))
    return out, patterns / S


def main():
    d = np.load(sys.argv[1])
    rows = int(sys.argv[2]) if len(sys.argv) > 2 else 20_000
    gl, F = d["gl"], d["F"].astype(np.float64)
    idx = np.unique(np.linspace(0, len(gl) - 1, min(rows, len(gl))).astype(int))
    pb = phred_bytes(gl[idx].astype(np.float64))
    gl_r = -pb.astype(np.float64) * np.log(10) / 10
    grid = sl.make_grid()
    t = time.time(); a = sl.site_loglik(gl_r, F, grid); t_plain = time.time() - t
    t = time.time(); b, pat = grouped(pb, F, grid); t_grp = time.time() - t
    print(f"{sys.argv[1]}: {gl.shape[1]} samples, {len(idx)} rows; patterns per site {pat:.1f}; "
          f"per-sample {t_plain:.2f}s, grouped {t_grp:.2f}s; max |difference| {np.abs(a - b).max():.2e}")


if __name__ == "__main__":
    main()
