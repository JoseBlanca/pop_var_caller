"""Does pvc's written PARALOG_POST equal the Python model with pvc's run-wide EM and exactly solved bin rates?"""
import sys
sys.path.insert(0, sys.argv[1])
import numpy as np
import prior_model as pm
for path in sys.argv[2:]:
    recs, _ = pm.read_records(path)
    lrs = np.array([r[2] for r in recs])
    written = np.array([r[3] for r in recs])
    g = pm.global_rate_em(lrs)[0]
    p_old, _, _ = pm.windowed(recs, g)
    p_new, _, _ = pm.windowed(recs, g, solved=True)
    d_new = np.abs(np.round(p_new, 6) - written)
    d_old = np.abs(np.round(p_old, 6) - written)
    print(f"{path}: {len(recs)} records; vs solved model: max diff {d_new.max():.2e}, exact-to-6dp {np.mean(d_new < 5e-7):.4f}; "
          f"vs old-rule model: max diff {d_old.max():.2e}")
