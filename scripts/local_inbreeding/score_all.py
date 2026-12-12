# /// script
# dependencies = []
# ///
"""Score two call runs of every sample against a deeper run of the same samples, per block class.

usage: uv run score_all.py TRUTH1.vcf.gz TRUTH2.vcf.gz A.vcf.gz B.vcf.gz OUT.tsv [MIN_GQ]

Same rules as truth_check.py, for every sample the four files share: truth is the deep genotype
where both truth runs (different inbreeding coefficients) give the same PASS genotype at
GQ >= MIN_GQ (default 20); SNP and indel records only. Writes one row per (sample, class) with
truth_het, A_found, B_found (truth hets called het), truth_hom, A_false_het, B_false_het (truth
non-reference homozygotes called het), truth_ref, A_ref_het, B_ref_het (truth 0/0 called het),
changed, A_right, B_right (confident sites where A and B differ, and which matched the truth).
"""
import csv
import gzip
import sys
from collections import Counter, defaultdict

BLOCKS = "/Users/jose/devel/pop_var_caller/tmp/introgressions/work/blocks.tsv"
COLS = ["truth_het", "A_found", "B_found", "truth_hom", "A_false_het", "B_false_het",
        "truth_ref", "A_ref_het", "B_ref_het", "changed", "A_right", "B_right"]


def zyg(gt):
    a = gt.replace("|", "/").split("/")
    if len(a) != 2 or "." in a:
        return "nc"
    if a[0] == a[1]:
        return "ref" if a[0] == "0" else "hom"
    return "het"


def load(path, gq_needed):
    out, samples = {}, None
    with gzip.open(path, "rt") as fh:
        for line in fh:
            if line.startswith("##"):
                continue
            f = line.rstrip("\n").split("\t")
            if line.startswith("#"):
                samples = f[9:]
                continue
            if "STR" in f[7].split(";"):
                continue
            key = (f[0], int(f[1]), f[3], f[4])
            if f[6] != "PASS":
                out[key] = None
                continue
            fmt = f[8].split(":")
            igq = fmt.index("GQ")
            row = []
            for v in f[9:]:
                v = v.split(":")
                g = zyg(v[0])
                if gq_needed:
                    q = int(v[igq]) if v[igq] != "." else 0
                    row.append((g, q))
                else:
                    row.append(g)
            out[key] = row
    return samples, out


def main(t1, t2, a, b, out, min_gq):
    s1, T1 = load(t1, True)
    s2, T2 = load(t2, True)
    sa, A = load(a, False)
    sb, B = load(b, False)
    samples = [s for s in s1 if s in s2 and s in sa and s in sb]
    i1, i2, ia, ib = ({s: k for k, s in enumerate(x)} for x in (s1, s2, sa, sb))
    blocks = defaultdict(list)
    bases = {s.split("_")[0] for s in samples}
    with open(BLOCKS) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            if r["sample"] in bases:
                blocks[(r["sample"], r["chrom"])].append((int(r["start"]), int(r["end"]), r["state"]))
    c = Counter()
    for key, row1 in T1.items():
        row2 = T2.get(key)
        if row1 is None or row2 is None:
            continue
        ra, rb = A.get(key), B.get(key)
        for s in samples:
            g1, q1 = row1[i1[s]]
            g2, q2 = row2[i2[s]]
            if g1 != g2 or g1 == "nc" or min(q1, q2) < min_gq:
                continue
            cl = "none"
            for bs, be, st in blocks.get((s.split("_")[0], key[0]), []):
                if bs < key[1] <= be:
                    cl = st
                    break
            ga = ra[ia[s]] if ra else "nc"
            gb = rb[ib[s]] if rb else "nc"
            k = (s, cl)
            if g1 == "het":
                c[k, "truth_het"] += 1
                c[k, "A_found"] += ga == "het"
                c[k, "B_found"] += gb == "het"
            elif g1 == "hom":
                c[k, "truth_hom"] += 1
                c[k, "A_false_het"] += ga == "het"
                c[k, "B_false_het"] += gb == "het"
            else:
                c[k, "truth_ref"] += 1
                c[k, "A_ref_het"] += ga == "het"
                c[k, "B_ref_het"] += gb == "het"
            if ga != gb:
                c[k, "changed"] += 1
                c[k, "A_right"] += ga == g1
                c[k, "B_right"] += gb == g1
    keys = sorted({k for k, _ in c})
    with open(out, "w") as fo:
        fo.write("sample\tclass\t" + "\t".join(COLS) + "\n")
        for k in keys:
            fo.write(f"{k[0]}\t{k[1]}\t" + "\t".join(str(c[k, col]) for col in COLS) + "\n")


if __name__ == "__main__":
    main(*sys.argv[1:6], int(sys.argv[6]) if len(sys.argv) > 6 else 20)
