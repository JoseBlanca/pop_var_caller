"""The truth's phased haplotypes at biallelic SNPs, for the truth-template oracle (PVC_GAP_TRUTH).

usage: gap_truth_haplotypes.py truth.vcf.gz reference.fa.fai > truth_haplotypes.tsv
Rows: contig index (the .fai's order), position, then one 0/1 per sample copy (sample order of
the truth VCF, which is the calls' order).
"""
import gzip
import sys

order = {line.split("\t")[0]: i for i, line in enumerate(open(sys.argv[2]))}
for line in gzip.open(sys.argv[1], "rt"):
    if line.startswith("#"):
        continue
    f = line.rstrip("\n").split("\t")
    if len(f[3]) != 1 or "," in f[4] or len(f[4]) != 1:
        continue
    print(f"{order[f[0]]}\t{f[1]}\t" + "".join(c[0] + c[2] for c in f[9:]))
