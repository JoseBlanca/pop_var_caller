# /// script
# requires-python = ">=3.10"
# dependencies = ["pysam"]
# ///
"""het_tracts.py TRUTH_VCF ARM=VERDICTS.tsv ...: the tract scorer's verdicts split by the truth's
zygosity at each tract.

A tract is heterozygous in the truth when some truth record within it (the tract's BED span, one
base either side) is heterozygous. For each arm it prints, for the heterozygous tracts and for the
homozygous-variant ones: how many the arm calls right, and its verdicts on the rest. With two or
more arms, also how many heterozygous tracts the first arm calls right and each other arm does not,
and the reverse.
"""
import collections
import sys

import pysam


def load_verdicts(path):
    out = {}
    with open(path) as fh:
        head = fh.readline().rstrip("\n").split("\t")
        ix = {h: i for i, h in enumerate(head)}
        for line in fh:
            f = line.rstrip("\n").split("\t")
            out[(f[ix["contig"]], int(f[ix["start"]]), int(f[ix["end"]]))] = (f[ix["period_class"]], f[ix["verdict"]])
    return out


def zygosity(vcf, contig, start, end):
    het = hom = False
    for rec in vcf.fetch(contig, max(0, start - 1), end + 1):
        gt = rec.samples[0]["GT"]
        if gt is None or None in gt:
            continue
        if gt[0] != gt[1]:
            het = True
        elif gt[0] != 0:
            hom = True
    return "het" if het else ("hom" if hom else "ref")


def main():
    vcf = pysam.VariantFile(sys.argv[1])
    arms = [a.split("=", 1) for a in sys.argv[2:]]
    verdicts = {name: load_verdicts(path) for name, path in arms}
    first = arms[0][0]
    zyg = {key: zygosity(vcf, *key) for key in verdicts[first]}
    print("arm\ttruth\ttracts\tright\tother verdicts")
    for name, _ in arms:
        for z in ("het", "hom"):
            keys = [k for k in zyg if zyg[k] == z and k in verdicts[name]]
            right = sum(verdicts[name][k][1] == "right" for k in keys)
            other = collections.Counter(verdicts[name][k][1] for k in keys if verdicts[name][k][1] != "right")
            print(f"{name}\t{z}\t{len(keys)}\t{right}\t" + " ".join(f"{v}:{n}" for v, n in sorted(other.items())))
    for name, _ in arms[1:]:
        for z in ("het", "hom"):
            keys = [k for k in zyg if zyg[k] == z and k in verdicts[name]]
            lost = sum(verdicts[first][k][1] == "right" and verdicts[name][k][1] != "right" for k in keys)
            won = sum(verdicts[first][k][1] != "right" and verdicts[name][k][1] == "right" for k in keys)
            print(f"{first}->{name}\t{z}\tright in {first} only {lost}\tright in {name} only {won}")


if __name__ == "__main__":
    main()
