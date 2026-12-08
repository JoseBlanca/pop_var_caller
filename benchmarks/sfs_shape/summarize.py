"""Tables from the simulation grid's JSON files.

    uv run --no-project --with numpy python summarize.py <grid dir>

Prints, per scenario, the held-out score of each spectrum version as the difference from pvc's
four-number density, in natural-log units per 1,000 held-out variable sites (positive is better),
and the wrong genotypes per 1,000 true variant genotypes.
"""

import glob
import json
import os
import re
import sys

import numpy as np

VERSIONS = ["pvc_seed", "theory", "empirical", "blend"]


def load(d):
    rows = []
    for p in glob.glob(os.path.join(d, "*.json")):
        m = re.match(r"(\w+?)_n(\d+)_d(\d+)\.json", os.path.basename(p))
        if not m:
            continue
        r = json.load(open(p))
        r["scenario"], r["n"], r["depth"] = m.group(1), int(m.group(2)), int(m.group(3))
        rows.append(r)
    return sorted(rows, key=lambda r: (r["scenario"], r["n"], r["depth"]))


def true_variable_test_sites(npz, block=20000):
    if not os.path.exists(npz):
        return None
    z = np.load(npz)
    test = (z["position"] // block) % 2 == 1
    return float(((z["cohort_alt_true"] > 0) & test).sum())


def main(d):
    rows = load(d)
    for r in rows:
        t = true_variable_test_sites(os.path.join(d, f"{r['scenario']}_n{r['n']}_d{r['depth']}.npz"))
        if t is not None:
            r["test_variable_sites"] = t
    for sc in sorted({r["scenario"] for r in rows}):
        print(f"\n### {sc}\n")
        print("| samples | depth | test variable sites | " + " | ".join(VERSIONS) + " | blend strength c |"
              " expected wrong per 1,000 true variant genotypes: pvc4 / theory / empirical / blend |")
        print("|---|---|---|" + "---|" * len(VERSIONS) + "---|---|")
        for r in rows:
            if r["scenario"] != sc:
                continue
            per = 1000 / max(r["test_variable_sites"], 1)
            s = " | ".join(f"{r['scores'][v] * per:+.1f}" for v in VERSIONS)
            g = r.get("genotypes", {})
            if g:
                t = g["pvc4"]["true_variant_genotypes"] / 1000
                gs = " / ".join(f"{(g[v]['expected_wrong_true_variant'] + g[v]['expected_false_variant']) / t:.1f}"
                                for v in ["pvc4", "theory", "empirical", "blend"])
            else:
                gs = ""
            print(f"| {r['n']} | {r['depth']} | {r['test_variable_sites']:.0f} | {s} | "
                  f"{r['info']['blend_c']:g} | {gs} |")


if __name__ == "__main__":
    main(sys.argv[1])
