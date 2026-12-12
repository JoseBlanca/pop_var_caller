"""Every sample's per-sample decision measures, from the [autozygosity] rows of estimate runs.

    uv run --no-project python decision_table.py <runs root> > table.tsv

<runs root> holds one directory per case (tmp/<tag>/<case>/est/params.toml). One row a sample:
case, sample, group (simulation: the name's prefix; real data: the case), sites, autozygous share,
evidence of inbreeding (and per site), switches per Mb, decided share, outcome.
"""

import os
import sys
import tomllib


def main():
    root = sys.argv[1]
    print("case\tsample\tgroup\tsites\tautozygous_share\tcluster_share\tevidence\tevidence_per_site"
          "\tgain_per_site\tswitches_per_mb\tdecided_share\toutcome")
    for case in sorted(os.listdir(root)):
        path = os.path.join(root, case, "est", "params.toml")
        if not os.path.exists(path):
            continue
        with open(path, "rb") as handle:
            rows = tomllib.load(handle).get("autozygosity", {}).get("by_sample", [])
        for row in rows:
            name = row["sample"]
            group = name.split("_")[0] if case.startswith("sim") else case
            sites = row["sites"]
            evidence = row.get("evidence_of_inbreeding", float("nan"))
            print(f"{case}\t{name}\t{group}\t{sites}\t{row['autozygous_share']:.4f}"
                  f"\t{row['cluster_share']:.4f}\t{evidence:.1f}\t{evidence / max(sites, 1):.5f}"
                  f"\t{row.get('likelihood_gain_per_site', float('nan')):.5f}\t{row['expected_switches_per_mb']:.2f}"
                  f"\t{row['decided_share']:.4f}\t{row['outcome']}")


if __name__ == "__main__":
    main()
