"""Points placed per site (quad_adaptive.py) against the exact posterior.

    uv run --no-project --with numpy --with scipy python adaptive_vs_exact.py \
        <sim.npz> <quad_vs_grid.json> <out.json> [rows]

Takes the seed and the rows from quad_vs_grid.py's run on the same cohort, computes the exact
posterior (Gauss–Jacobi, n + 1 points) and the per-site points' posterior, and compares them the same
way: calls that differ, largest probability change, and errors per 1,000 true variant genotypes.
"""

import json
import sys
import time

import numpy as np

import quad_adaptive as qa
import sfslib as sl
from quad_vs_grid import compare, errors_per_1000, gauss_jacobi


def main():
    inp, prev, out = sys.argv[1], sys.argv[2], sys.argv[3]
    max_rows = int(sys.argv[4]) if len(sys.argv) > 4 else 60_000
    pj = json.load(open(prev))
    a_ref, a_alt = pj["seed"]
    d = np.load(inp)
    gl, truth = d["gl"], d["truth"]
    weight = d["weight"].astype(np.float64)
    F = d["F"].astype(np.float64)
    n = gl.shape[1]
    rows = np.unique(np.linspace(0, len(gl) - 1, min(len(gl), max_rows)).astype(int))
    g, t, w = gl[rows].astype(np.float64), truth[rows], weight[rows]
    del gl, d

    t0 = time.time()
    gr, wt = gauss_jacobi(n + 1, a_ref, a_alt)
    ref = sl.genotype_posteriors(g, F, gr, wt, chunk=max(1, 3_000_000 // (n * (n + 1))))
    ref_s = time.time() - t0
    t0 = time.time()
    post, used, extra = qa.posteriors(g, F, a_ref, a_alt)
    ad_s = time.time() - t0
    res = {"input": inp, "samples": n, "rows": int(len(rows)), "genotypes": int(len(rows) * n),
           "reference": {"seconds": ref_s, "errors_per_1000": errors_per_1000(ref, t, w)},
           "adaptive": compare(post, ref) | {
               "seconds": ad_s, "errors_per_1000": errors_per_1000(post, t, w),
               "points_mean": float(used.mean()), "points_median": float(np.median(used)),
               "points_max": int(used.max()),
               "work_mean": float((used + extra).mean())},
           "settings": {k: getattr(qa, k) for k in ("END_COPIES", "END_NODES", "COARSE_CELLS",
                                                    "WINDOW_NODES", "WINDOW_SIGMAS", "TOL", "CELL_NODES")}}
    # where the worst genotype sits, for diagnosis
    diff = np.abs(post - ref).max(axis=2)
    s_worst, i_worst = np.unravel_index(diff.argmax(), diff.shape)
    res["worst"] = {"row": int(rows[s_worst]), "sample": int(i_worst),
                    "alt_copies_true": int(t[s_worst].sum()),
                    "ref": ref[s_worst, i_worst].tolist(), "adaptive": post[s_worst, i_worst].tolist()}
    print(json.dumps(res["adaptive"]), flush=True)
    with open(out, "w") as fh:
        json.dump(res, fh, indent=1)


if __name__ == "__main__":
    main()
