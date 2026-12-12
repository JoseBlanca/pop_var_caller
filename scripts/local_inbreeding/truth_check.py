# /// script
# dependencies = []
# ///
"""Score two call runs of one sample against a deeper run of the same plant, per block class.

usage: uv run truth_check.py TRUTH1.vcf.gz TRUTH2.vcf.gz TRUTH_SAMPLE A.vcf.gz B.vcf.gz TEST_SAMPLE [MIN_GQ]

Truth: the deep sample's genotype where both truth runs (made with different inbreeding
coefficients) give the same PASS genotype with GQ >= MIN_GQ (default 20) in both, so the truth does
not lean on either prior. Records matched on (chrom, pos, ref, alts); SNP and indel records only
(STR records left out, their alleles differ between runs too often to match).

For each class of the test sample's sites (inside its het, mixed or hom blocks, or none) prints:
  truth_het: confident truth hets; A_found / B_found: of those, called het in A / B;
  truth_hom: confident truth non-reference homozygotes; A_false_het / B_false_het: of those called het;
  changed: confident sites where A and B disagree, and how many of those A / B got right.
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


def load(path, sample, min_gq=None):
    out = {}
    with gzip.open(path, "rt") as fh:
        for line in fh:
            if line.startswith("##"):
                continue
            f = line.rstrip("\n").split("\t")
            if line.startswith("#"):
                i = f.index(sample)
                continue
            if "STR" in f[7].split(";"):
                continue
            key = (f[0], int(f[1]), f[3], f[4])
            if f[6] != "PASS":
                out[key] = ("nc", 0)
                continue
            fmt = f[8].split(":")
            v = f[i].split(":")
            gq = v[fmt.index("GQ")]
            out[key] = (zyg(v[0]), int(gq) if gq != "." else 0)
    return out


def main(t1, t2, ts, a, b, s, min_gq):
    blocks = defaultdict(list)
    with open(BLOCKS) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            if r["sample"] == s.split("_")[0]:
                blocks[r["chrom"]].append((int(r["start"]), int(r["end"]), r["state"]))
    T1, T2 = load(t1, ts), load(t2, ts)
    A, B = load(a, s), load(b, s)
    c = Counter()
    for key, (g1, q1) in T1.items():
        g2, q2 = T2.get(key, ("nc", 0))
        if g1 != g2 or g1 == "nc" or min(q1, q2) < min_gq:
            continue
        cl = "none"
        for bs, be, st in blocks.get(key[0], []):
            if bs < key[1] <= be:
                cl = st
                break
        ga, gb = A.get(key, ("nc", 0))[0], B.get(key, ("nc", 0))[0]
        if g1 == "het":
            c[(cl, "truth_het")] += 1
            c[(cl, "A_found")] += ga == "het"
            c[(cl, "B_found")] += gb == "het"
        if g1 == "hom":
            c[(cl, "truth_hom")] += 1
            c[(cl, "A_false_het")] += ga == "het"
            c[(cl, "B_false_het")] += gb == "het"
        if ga != gb:
            c[(cl, "changed")] += 1
            c[(cl, "A_right")] += ga == g1
            c[(cl, "B_right")] += gb == g1
    cols = ["truth_het", "A_found", "B_found", "truth_hom", "A_false_het", "B_false_het", "changed", "A_right", "B_right"]
    print("test\tclass\t" + "\t".join(cols))
    for cl in ("het", "mixed", "hom", "none"):
        if c[(cl, "truth_het")] + c[(cl, "truth_hom")] == 0:
            continue
        print(f"{s}\t{cl}\t" + "\t".join(str(c[(cl, k)]) for k in cols))


if __name__ == "__main__":
    main(*sys.argv[1:7], int(sys.argv[7]) if len(sys.argv) > 7 else 20)
