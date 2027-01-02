"""Score pvc's HG002 chr20 calls against the GIAB v4.2.1 truth inside its confident regions.

    uv run --no-project python score_hg002.py <truth.vcf.gz> <confident.bed> <calls.vcf.gz> [<calls2.vcf.gz> ...]

SNPs only, matched on position, REF and ALT; PASS calls, STR records left out. For each call set:
true heterozygotes called heterozygous, true non-reference homozygotes called homozygous, and false
calls (a non-reference genotype where the truth has none), by called zygosity. With two call sets,
also the genotypes that differ between them and which one the truth backs.
"""

import bisect
import gzip
import sys


def read_bed(path):
    spans = []
    with open(path) as fh:
        for line in fh:
            c, a, b = line.split("\t")[:3]
            if c == "chr20":
                spans.append((int(a), int(b)))
    spans.sort()
    return spans


def inside(spans, starts, pos0):
    i = bisect.bisect_right(starts, pos0) - 1
    return i >= 0 and spans[i][0] <= pos0 < spans[i][1]


def zygosity(gt):
    a = gt.replace("|", "/").split("/")
    if "." in a:
        return "nocall"
    if a[0] == a[1]:
        return "ref" if a[0] == "0" else "hom"
    return "het"


def read_snps(path, pass_only, spans, starts):
    out = {}
    with gzip.open(path, "rt") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.split("\t", 10)
            if f[0] != "chr20":
                continue
            pos = int(f[1])
            if not inside(spans, starts, pos - 1):
                continue
            if pass_only and (f[6] != "PASS" or "STR" in f[7].split(";")):
                continue
            alts = f[4].split(",")
            if len(f[3]) != 1 or len(alts) != 1 or len(alts[0]) != 1:
                continue
            gt = f[9].split(":")[f[8].split(":").index("GT")]
            out[(pos, f[3], alts[0])] = zygosity(gt)
    return out


def main():
    truth_path, bed, *calls = sys.argv[1:]
    spans = read_bed(bed)
    starts = [a for a, _ in spans]
    truth = read_snps(truth_path, False, spans, starts)
    sets = [read_snps(p, True, spans, starts) for p in calls]
    print("calls\ttrue_het\thet_found\ttrue_hom\thom_found\tfalse_het\tfalse_hom")
    for path, c in zip(calls, sets):
        th = sum(1 for z in truth.values() if z == "het")
        tm = sum(1 for z in truth.values() if z == "hom")
        hf = sum(1 for k, z in truth.items() if z == "het" and c.get(k) == "het")
        mf = sum(1 for k, z in truth.items() if z == "hom" and c.get(k) == "hom")
        fh = sum(1 for k, z in c.items() if z == "het" and k not in truth)
        fm = sum(1 for k, z in c.items() if z == "hom" and k not in truth)
        print(f"{path}\t{th}\t{hf}\t{tm}\t{mf}\t{fh}\t{fm}")
    if len(sets) == 2:
        a, b = sets
        changed = right_a = right_b = 0
        for k in set(a) | set(b):
            za, zb = a.get(k, "ref"), b.get(k, "ref")
            if za == zb:
                continue
            changed += 1
            t = truth.get(k, "ref")
            right_a += za == t
            right_b += zb == t
        print(f"differ\t{changed}\tfirst right {right_a}\tsecond right {right_b}")


if __name__ == "__main__":
    main()
