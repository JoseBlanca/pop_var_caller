"""Tables from seed_vs_grid.py: per arm, summed over windows, wrong genotypes per 1,000 true
non-reference genotypes (singletons separately), clean false variant calls per 1,000, the share of
≥99%-confident genotypes that are wrong (per 10,000), and the mean −log probability of the true
genotype at true variant genotypes; then each arm's worst window against genome_grid.

    uv run --no-project --with numpy python summarize_seed_vs_grid.py <json>...
"""

import json
import sys
from collections import defaultdict

import numpy as np

ARMS = ["genome_grid", "genome_seed", "window_grid", "window_seed", "window_grid_in", "window_seed_in", "genome_beta", "window_beta"]

for path in sys.argv[1:]:
    r = json.load(open(path))
    by_n = defaultdict(list)
    for w in r["windows"]:
        by_n[w["n"]].append(w)
    print(f"\n{path}: {r['samples']} samples, genome c {r['genome_blend_c']}, "
          f"seed {np.round(r['genome_seed'], 5).tolist()}")
    for n, ws in sorted(by_n.items()):
        guarded = sum(len(w["guarded"]) for w in ws)
        print(f" n={n}: {len(ws)} windows, guarded seeds {guarded}, "
              f"c held median {np.median([w['c_held'] for w in ws]):g}, in {np.median([w['c_in'] for w in ws]):g}")
        print("  arm | wrong/1000 var | singletons wrong/1000 | false/1000 | conf99 wrong/10,000 | "
              "−log p(true) per var gt | worst window vs genome_grid")
        base = np.array([1000 * w["arms"]["genome_grid"]["wrong_true_variant"]
                         / max(w["arms"]["genome_grid"]["true_variant_genotypes"], 1) for w in ws])
        for a in [x for x in ARMS if x in ws[0]["arms"]]:
            S = lambda k: sum(w["arms"][a][k] for w in ws)
            tv = S("true_variant_genotypes")
            per_w = np.array([1000 * w["arms"][a]["wrong_true_variant"]
                              / max(w["arms"][a]["true_variant_genotypes"], 1) for w in ws])
            print(f"  {a} | {1000 * S('wrong_true_variant') / tv:.1f} | "
                  f"{1000 * S('wrong_singleton') / max(S('singleton_genotypes'), 1):.1f} | "
                  f"{1000 * S('false_variant_clean') / tv:.2f} | "
                  f"{10000 * S('conf99_wrong') / max(S('conf99_called'), 1):.2f} | "
                  f"{S('neg_log_true_variant') / tv:.4f} | {(per_w - base).max():+.1f}")
