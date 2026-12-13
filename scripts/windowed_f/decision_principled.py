"""Each sample's decision measures from the [autozygosity] rows of one or more parameters files,
with the outcome the rule gives (spec §3.6), recomputed because the measurement runs call a sample
the rule would stop as not inbred (PVC_AUTOZYGOSITY_UNTRUSTWORTHY=not_inbred).

    uv run --no-project python decision_principled.py <label>=<params.toml> ... [--sample NAME]

One row a sample: label, sample, sites, autozygous share, evidence per site, switches per Mb,
decided share, frequencies, the row's outcome, and the rule's. Then the count of each rule outcome
per label. With --sample, only that sample's rows.
"""

import sys
import tomllib
from collections import Counter

LEAST_EVIDENCE_PER_SITE = 0.02
MOST_SWITCHES_PER_MB = 5.0
LEAST_DECIDED_SHARE = 0.75


def rule(row):
    if row["outcome"] == "declared":
        return "declared"
    per_site = row["evidence_of_inbreeding"] / max(row["sites"], 1)
    if row["genotype_frequencies"] == "own_genotype_frequencies" or per_site <= LEAST_EVIDENCE_PER_SITE:
        return "not_inbred"
    if row["expected_switches_per_mb"] <= MOST_SWITCHES_PER_MB and row["decided_share"] >= LEAST_DECIDED_SHARE:
        return "segments"
    return "untrustworthy"


def main():
    args = sys.argv[1:]
    only = None
    if "--sample" in args:
        at = args.index("--sample")
        only = args[at + 1]
        del args[at:at + 2]
    print("label\tsample\tsites\tautozygous_share\tevidence_per_site\tswitches_per_mb\tdecided_share"
          "\tfrequencies\trow_outcome\trule_outcome")
    counts = {}
    for spec in args:
        label, path = spec.split("=", 1)
        with open(path, "rb") as handle:
            rows = tomllib.load(handle).get("autozygosity", {}).get("by_sample", [])
        counts[label] = Counter()
        for row in rows:
            judged = rule(row)
            counts[label][judged] += 1
            if only and row["sample"] != only:
                continue
            per_site = row["evidence_of_inbreeding"] / max(row["sites"], 1)
            print(f"{label}\t{row['sample']}\t{row['sites']}\t{row['autozygous_share']:.3f}\t{per_site:.4f}"
                  f"\t{row['expected_switches_per_mb']:.2f}\t{row['decided_share']:.3f}"
                  f"\t{row['genotype_frequencies']}\t{row['outcome']}\t{judged}")
    for label, counter in counts.items():
        print(f"# {label}: " + ", ".join(f"{k} {v}" for k, v in sorted(counter.items())))


if __name__ == "__main__":
    main()
