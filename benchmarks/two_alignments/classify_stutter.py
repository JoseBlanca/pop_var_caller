"""Which flagged windows of the stuttering cohort carry a *true* allele written two ways.

    uv run python classify_stutter.py --cohort DIR --sites SITES.tsv --out CLASSIFIED.tsv

The windows are the simulator's own (each STR segment or bundle and 30 bases either side), and its
allele tables hold every allele drawn there as a whole window sequence, so a flagged haplotype is
a true allele exactly when its bases equal one of them. Adds the columns select_sites.py reads:
truth_status (truth_haplotype / not_truth), other_reads, carriers (samples carrying the allele).
"""

import argparse
import csv
import os
import sys
from collections import defaultdict


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cohort", required=True)
    ap.add_argument("--sites", required=True)
    ap.add_argument("--out", required=True)
    args = ap.parse_args()
    alleles = defaultdict(dict)
    carriers = defaultdict(lambda: defaultdict(int))
    for kind in ("segment", "bundle"):
        with open(os.path.join(args.cohort, f"{kind}_alleles.tsv")) as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                alleles[r[kind]][r["sequence"]] = r["allele"]
        with open(os.path.join(args.cohort, f"{kind}_genotypes.tsv")) as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                for a in (r["first_copy"], r["second_copy"]):
                    carriers[r[kind]][a] += 1
    with open(args.sites) as fh, open(args.out, "w") as out:
        rd = csv.DictReader(fh, delimiter="\t")
        cols = rd.fieldnames + ["truth_status", "other_reads", "carriers"]
        out.write("\t".join(cols) + "\n")
        for r in rd:
            a = alleles[r["name"]].get(r["haplotype_bases"])
            span = 0 if r["span_other"] == "-" else sum(
                int(x.rsplit("=", 1)[1]) for x in r["span_other"].split("|"))
            r["truth_status"] = "truth_haplotype" if a is not None else "not_truth"
            r["other_reads"] = str(span + int(r["partial_other"]))
            r["carriers"] = str(carriers[r["name"]][a]) if a is not None else "0"
            out.write("\t".join(r[c] for c in cols) + "\n")


if __name__ == "__main__":
    sys.exit(main())
