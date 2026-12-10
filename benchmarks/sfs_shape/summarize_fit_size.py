"""Tables from fit_size.py: wrong genotypes per 1,000 true non-reference genotypes, by variable sites
in the fitting half; the gap of each window fit to the genome-wide fit of the same form, as a mean
over windows and the worst window, split into wrong calls at true variants and false variant calls.

    uv run --no-project --with numpy python summarize_fit_size.py <json>...
"""

import json
import sys
from collections import defaultdict

import numpy as np


def per1000(c, key):
    return 1000 * c[key] / max(c["true_variant_genotypes"], 1)


def rate(c):
    return per1000(c, "wrong_true_variant") + per1000(c, "false_variant")


for path in sys.argv[1:]:
    r = json.load(open(path))
    by_n = defaultdict(list)
    for w in r["windows"]:
        by_n[w["n"]].append(w)
    print(f"\n{path}: {r['samples']} samples, {r['variable_sites']} variable sites, "
          f"genome theory {np.round(r['genome_theory_params'], 2).tolist()}, genome blend c {r['genome_blend_c']}")
    print("n | windows | kb | visible≥2/variable | genome theory wrong | window theory gap: mean (true var, false var), worst "
          "| window blend gap: mean, worst | conf≥99%: wrong per 1,000 (genome theory, window theory)")
    for n, ws in sorted(by_n.items()):
        kb = np.median([(w["end"] - w["start"]) / 1000 for w in ws])
        vis = np.median([w.get("visible2_train", np.nan) / max(w["variable_train"], 1) for w in ws])
        C = lambda k: [w["calls"][k] for w in ws]
        g_t = np.array([rate(c) for c in C("genome_theory")])
        w_t = np.array([rate(c) for c in C("window_theory")])
        g_b = np.array([rate(c) for c in C("genome_blend")])
        w_b = np.array([rate(c) for c in C("window_blend")])
        tv = np.mean([per1000(a, "wrong_true_variant") - per1000(b, "wrong_true_variant")
                      for a, b in zip(C("window_theory"), C("genome_theory"))])
        fv = np.mean([per1000(a, "false_variant") - per1000(b, "false_variant")
                      for a, b in zip(C("window_theory"), C("genome_theory"))])

        def conf(k):
            return 1000 * sum(c["conf99_wrong"] for c in C(k)) / max(sum(c["conf99_called"] for c in C(k)), 1)
        # windows where a false call sits on a sparsely sampled invariant row (weight ≥ 50): such a
        # row stands for ~100 positions, so one call there moves the window's count by ~100
        coarse = sum(any(c.get("max_weight_false", 0) >= 50 for c in w["calls"].values()) for w in ws)
        print(f"{n} | {len(ws)} ({coarse} coarse) | {kb:.0f} | {vis:.2f} | {g_t.mean():.1f} | "
              f"{(w_t - g_t).mean():+.1f} ({tv:+.1f}, {fv:+.1f}), {(w_t - g_t).max():+.1f} | "
              f"{(w_b - g_b).mean():+.1f}, {(w_b - g_b).max():+.1f} | "
              f"{conf('genome_theory'):.2f}, {conf('window_theory'):.2f}")
