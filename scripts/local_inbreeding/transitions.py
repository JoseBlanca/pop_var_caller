# /// script
# dependencies = []
# ///
"""Which genotype moves make up score_all.py's 'changed' column: counts of (A, B, truth) zygosity
triples at confident truth sites where A and B differ, with the test sample's read depth there.

usage: uv run transitions.py TRUTH1.vcf.gz TRUTH2.vcf.gz A.vcf.gz B.vcf.gz [MIN_GQ]
"""
import gzip
import sys
from collections import Counter

sys.path.insert(0, __file__.rsplit("/", 1)[0])
from score_all import zyg  # noqa: E402


def load(path, with_gq):
    out, samples = {}, None
    with gzip.open(path, "rt") as fh:
        for line in fh:
            if line.startswith("##"):
                continue
            f = line.rstrip("\n").split("\t")
            if line.startswith("#"):
                samples = f[9:]
                continue
            if "STR" in f[7].split(";") or f[6] != "PASS":
                continue
            fmt = f[8].split(":")
            igq, idp = fmt.index("GQ"), fmt.index("DP")
            row = []
            for v in f[9:]:
                v = v.split(":")
                q = v[igq] if with_gq else v[idp]
                row.append((zyg(v[0]), int(q) if q != "." else 0))
            out[(f[0], int(f[1]), f[3], f[4])] = row
    return samples, out


def main(t1, t2, a, b, min_gq):
    s1, T1 = load(t1, True)
    s2, T2 = load(t2, True)
    sa, A = load(a, False)
    sb, B = load(b, False)
    i2, ia, ib = ({s: k for k, s in enumerate(x)} for x in (s2, sa, sb))
    c = Counter()
    for key, row1 in T1.items():
        row2, ra, rb = T2.get(key), A.get(key), B.get(key)
        if row2 is None:
            continue
        for k1, s in enumerate(s1):
            g1, q1 = row1[k1]
            g2, q2 = row2[i2[s]]
            if g1 != g2 or g1 == "nc" or min(q1, q2) < min_gq:
                continue
            ga, dp = ra[ia[s]] if ra else ("nc", 0)
            gb, _ = rb[ib[s]] if rb else ("nc", 0)
            if ga != gb:
                c[(ga, gb, g1, "0 reads" if dp == 0 else "1 read" if dp == 1 else "2+ reads")] += 1
    print("A\tB\ttruth\ttest_depth\tn")
    for k, v in c.most_common():
        print("\t".join(k) + f"\t{v}")


if __name__ == "__main__":
    main(*sys.argv[1:5], int(sys.argv[5]) if len(sys.argv) > 5 else 20)
