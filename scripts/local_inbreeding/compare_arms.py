# /// script
# dependencies = []
# ///
"""Genotype changes between two pvc call runs, per sample and per introgression-block class.

usage: uv run compare_arms.py A.vcf.gz B.vcf.gz OUT.tsv SAMPLE [SAMPLE ...]

Records are matched on (chrom, pos, ref, alts). Only records with FILTER PASS in the run they come
from count as calls; a record PASS in one run only counts as a no-call in the other. For each listed
sample and each class of its sites (inside a het, hom or mixed block of the owner's tomato25 calls,
or none), writes the number of genotypes in each (A, B) pair of zygosities: ref (0/0), het (two
different alleles), hom (two copies of one non-reference allele), nc (no call, or not PASS).
Records are split into SNP (all alleles one base), STR (INFO flag STR) and other (indels).
"""
import csv
import gzip
import sys
from collections import Counter, defaultdict

BLOCKS = "/Users/jose/devel/pop_var_caller/tmp/introgressions/work/blocks.tsv"


def zyg(gt):
    a = gt.replace("|", "/").split("/")
    if len(a) != 2 or "." in a:
        return "nc"
    if a[0] == a[1]:
        return "ref" if a[0] == "0" else "hom"
    return "het"


def load(path, samples):
    out = {}
    with gzip.open(path, "rt") as fh:
        for line in fh:
            if line.startswith("##"):
                continue
            f = line.rstrip("\n").split("\t")
            if line.startswith("#"):
                idx = [f.index(s) for s in samples]
                continue
            alleles = [f[3]] + f[4].split(",")
            kind = "STR" if "STR" in f[7].split(";") else ("SNP" if all(len(a) == 1 for a in alleles) else "other")
            gts = [zyg(f[i].split(":", 1)[0]) if f[6] == "PASS" else "nc" for i in idx]
            out[(f[0], int(f[1]), f[3], f[4])] = (kind, gts)
    return out


def main(a_path, b_path, out_path, samples):
    blocks = defaultdict(list)
    with open(BLOCKS) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            blocks[(r["sample"], r["chrom"])].append((int(r["start"]), int(r["end"]), r["state"]))
    A, B = load(a_path, samples), load(b_path, samples)
    counts = Counter()
    for key in set(A) | set(B):
        kind, ga = A.get(key, (None, ["nc"] * len(samples)))
        kb, gb = B.get(key, (kind, ["nc"] * len(samples)))
        kind = kind or kb
        c, p = key[0], key[1]
        for j, s in enumerate(samples):
            cl = "none"
            for bs, be, st in blocks.get((s.split("_")[0], c), []):
                if bs < p <= be:
                    cl = st
                    break
            counts[(s, cl, kind, ga[j], gb[j])] += 1
    with open(out_path, "w") as fo:
        fo.write("sample\tclass\tkind\tA\tB\tn\n")
        for k in sorted(counts):
            fo.write("\t".join(map(str, k)) + f"\t{counts[k]}\n")


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4:])
