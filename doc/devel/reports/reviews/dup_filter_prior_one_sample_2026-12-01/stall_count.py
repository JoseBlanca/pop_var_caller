"""How many bins and records the stopped bin-rate EM changes: pvc's rule against exact bin rates.

    uv run --with numpy python stall_count.py LABEL=CALLS ...
"""
import sys

import numpy as np

import prior_model as pm

print("label\tbins\tbins_exact_rate>1e-3\trecords\trecords_post_moved>0.01\tmax_post_pvc\tmax_post_exact")
for arg in sys.argv[1:]:
    label, path = arg.split("=", 1)
    recs, _ = pm.read_records(path)
    lrs = np.array([r[2] for r in recs])
    p_pvc, r_pvc, _ = pm.windowed(recs, pm.global_rate_em(lrs)[0])
    p_ex, r_ex, _ = pm.windowed(recs, pm.global_rate_solved(lrs), solved=True)
    bins = {}
    for rec, rate in zip(recs, r_ex):
        bins[(rec[0], rec[1] // pm.BIN_BASES)] = rate
    big = sum(1 for v in bins.values() if v > 1e-3)
    moved = int(np.sum(np.abs(p_pvc - p_ex) > 0.01))
    print(f"{label}\t{len(bins)}\t{big}\t{len(recs)}\t{moved}\t{np.nanmax(p_pvc):.3g}\t{np.nanmax(p_ex):.3g}")
