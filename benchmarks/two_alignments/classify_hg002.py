"""Which HG002 windows flagged by find_sites.py carry a *truth* haplotype written two ways.

    uv run --with pysam python classify_hg002.py --ref GRCh38.fa --truth TRUTH.vcf.gz \
        --sites SITES.tsv --out CLASSIFIED.tsv

For every flagged (window, haplotype) row: the GIAB truth haplotypes of HG002 over the window
(widened to every truth record overlapping it), and whether the flagged haplotype is one of them.
A haplotype that is not a truth haplotype is a misread one (or a truth-set error) and is not a
case. Output adds: truth_status (truth_haplotype / not_truth / truth_straddles: a truth record
crosses the window's edge, so the window's bases cannot be compared), other_reads (spanning reads
with another description plus partial reads with another description), and the truth pair.
"""

import argparse
import os
import sys

import pysam

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "lib"))
import truth  # noqa: E402


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--ref", required=True)
    ap.add_argument("--truth", required=True)
    ap.add_argument("--sites", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--sample", default="HG002")
    args = ap.parse_args()
    fa = pysam.FastaFile(args.ref)
    vcf = pysam.VariantFile(args.truth)
    with open(args.sites) as fh, open(args.out, "w") as out:
        header = next(fh).rstrip("\n").split("\t")
        out.write("\t".join(header + ["truth_status", "other_reads", "truth_pair"]) + "\n")
        for line in fh:
            f = line.rstrip("\n").split("\t")
            r = dict(zip(header, f))
            s, e = int(r["start"]), int(r["end"])
            ws, we, haps = truth.truth_haplotypes(vcf, fa, r["chrom"], s, e, args.sample)
            if (ws, we) != (s, e):
                status = "truth_straddles"
            elif r["haplotype_bases"] in haps:
                status = "truth_haplotype"
            else:
                status = "not_truth"
            span_other = 0 if r["span_other"] == "-" else sum(
                int(x.rsplit("=", 1)[1]) for x in r["span_other"].split("|"))
            other = span_other + int(r["partial_other"])
            out.write("\t".join(f + [status, str(other), "|".join(haps)]) + "\n")


if __name__ == "__main__":
    sys.exit(main())
