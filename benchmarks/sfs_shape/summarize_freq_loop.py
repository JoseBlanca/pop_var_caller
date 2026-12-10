"""Tables for the freq-loop wider measurements, from seed_vs_grid.py's JSON (GENOME_ONLY=1).

    uv run --no-project python summarize_freq_loop.py <dir with <scenario>_n<N>_d<D>.json>

Arms: genome_seed_pvc (calling's loop, with pvc's rule that a sample with no reads holds no copies),
genome_beta (the exact posterior with the seed's Beta as the spectrum), genome_grid (the exact
posterior with the full fitted spectrum). Every count is weighted by the rows' weights and covers
every row (the coarse rows included).
"""

import glob
import json
import os
import re
import sys

ARMS = [("genome_seed_pvc", "loop"), ("genome_beta", "exact, seed"), ("genome_grid", "exact, full")]
CAL = ["0.5", "0.9", "0.99", "0.999", "0.9999"]


def load(d):
    out = {}
    for f in glob.glob(os.path.join(d, "*.json")):
        m = re.match(r"(\w+)_n(\d+)_d(\d+)\.json", os.path.basename(f))
        if not m:
            continue
        j = json.load(open(f))
        if not j["windows"]:
            continue
        out[(m[1], int(m[2]), int(m[3]))] = j
    return out


def sums(j, arm):
    tot = {}
    for w in j["windows"]:
        for k, v in w["arms"][arm].items():
            tot[k] = tot.get(k, 0.0) + v
    return tot


def main():
    res = load(sys.argv[1])
    print("## errors per 1,000 true variant genotypes (wrong at true variants + every false call)")
    print("| cohort | samples | reads | " + " | ".join(f"{n}: wrong / false / total" for _, n in ARMS)
          + " | false per 1e6 non-variable sample-positions (" + ", ".join(n for _, n in ARMS) + ") | singletons wrong /1000 (" + ", ".join(n for _, n in ARMS) + ") |")
    print("|---" * (4 + len(ARMS)) + "|---|")
    for key in sorted(res, key=lambda k: (k[0], k[1], k[2])):
        sc, n, d = key
        j = res[key]
        cells, nonvar, single = [], [], []
        for arm, _ in ARMS:
            s = sums(j, arm)
            tv = max(s["true_variant_genotypes"], 1)
            wr, fa = 1000 * s["wrong_true_variant"] / tv, 1000 * s["false_all"] / tv
            cells.append(f"{wr:.1f} / {fa:.1f} / {wr + fa:.1f}")
            nv = s["nonvariable_positions"] * j["samples"]
            nonvar.append(f"{1e6 * (s['false_nonvariable_fine'] + s['false_nonvariable_coarse']) / max(nv, 1):.1f}")
            single.append(f"{1000 * s['wrong_singleton'] / max(s['singleton_genotypes'], 1):.0f}")
        print(f"| {sc} | {n} | {d} | " + " | ".join(cells) + f" | {', '.join(nonvar)} | {', '.join(single)} |")

    print("\n## calibration of variant calls (0/1, 1/1): wrong per 1,000, observed (expected from the reported probability)")
    print("| cohort | samples | reads | " + " | ".join(f"{n}: p 0.9–0.99 | {n}: p ≥ 0.99" for _, n in ARMS) + " |")
    print("|---" * (3 + 2 * len(ARMS)) + "|")
    for key in sorted(res, key=lambda k: (k[0], k[1], k[2])):
        sc, n, d = key
        cells = []
        for arm, _ in ARMS:
            s = sums(res[key], arm)
            for band in (CAL[1:2], CAL[2:]):
                called = sum(s.get(f"calvar_{c}_called", 0) for c in band)
                wrong = sum(s.get(f"calvar_{c}_wrong", 0) for c in band)
                exp = sum(s.get(f"calvar_{c}_expected_wrong", 0) for c in band)
                cells.append(f"{1e3 * wrong / max(called, 1):.1f} ({1e3 * exp / max(called, 1):.1f}) of {called:.0f}")
        print(f"| {sc} | {n} | {d} | " + " | ".join(cells) + " |")

    print("\n## the loop's false calls by the sample's own reads: no reads / reads favour 0/0 / reads favour a variant")
    for key in sorted(res, key=lambda k: (k[0], k[1], k[2])):
        sc, n, d = key
        parts = []
        for arm, name in ARMS:
            s = sums(res[key], arm)
            parts.append(f"{name}: {s['false_no_reads']:.0f} / {s['false_reads_favour_ref']:.0f} / "
                         f"{s['false_reads_favour_variant']:.0f}")
        print(f"- {sc} n{n} d{d}: " + "; ".join(parts))


if __name__ == "__main__":
    main()
