"""Tables from quad_vs_grid.py's JSON files: calls that differ from the exact posterior, per arm.

    uv run --no-project python summarize_quad_vs_grid.py <dir>
"""

import glob
import json
import os
import sys

ARMS = ["grid_122", "grid_40", "grid_20", "gj_4", "gj_6", "gj_8", "gj_12", "gj_20", "gj_40"]


def main():
    rows = []
    for f in sorted(glob.glob(os.path.join(sys.argv[1], "*.json"))):
        r = json.load(open(f))
        tag = os.path.basename(f)[:-5]
        sc, rest = tag.split("_n")
        n, dp = rest.split("_d")
        rows.append((sc, int(n), int(dp), r))
    rows.sort(key=lambda x: (x[0], x[1], x[2]))
    print("calls differing from the exact posterior (Gauss–Jacobi, n + 1 nodes), per million genotypes\n")
    print("| cohort | samples | reads | genotypes | " + " | ".join(ARMS) + " |")
    print("|---" * (4 + len(ARMS)) + "|")
    for sc, n, dp, r in rows:
        g = r["genotypes"]
        cells = [f"{1e6 * r['arms'][a]['calls_differ'] / g:.1f}" for a in ARMS]
        print(f"| {sc} | {n} | {dp} | {g:,} | " + " | ".join(cells) + " |")
    print("\nlargest change in any genotype probability\n")
    print("| cohort | samples | reads | check n+21 | " + " | ".join(ARMS) + " |")
    print("|---" * (4 + len(ARMS)) + "|")
    for sc, n, dp, r in rows:
        cells = [f"{r['arms'][a]['max_prob_change']:.1g}" for a in ARMS]
        chk = r["reference_check_n_plus_21"]["max_prob_change"]
        print(f"| {sc} | {n} | {dp} | {chk:.1g} | " + " | ".join(cells) + " |")
    print("\nerrors per 1,000 true variant genotypes (exact / grid_40 / gj_20), seconds (grid_122 / gj_20)\n")
    for sc, n, dp, r in rows:
        a = r["arms"]
        print(f"{sc} n={n} d={dp}: {r['reference']['errors_per_1000']:.2f} / "
              f"{a['grid_40']['errors_per_1000']:.2f} / {a['gj_20']['errors_per_1000']:.2f}; "
              f"{a['grid_122']['seconds']:.2f}s / {a['gj_20']['seconds']:.2f}s")


if __name__ == "__main__":
    main()
