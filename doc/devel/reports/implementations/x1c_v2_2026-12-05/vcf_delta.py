"""Count records that differ between two VCFs: alleles or genotypes, QUAL only, present in one only.

usage: vcf_delta.py <a.vcf> <b.vcf> [--show]
Records are keyed by (CHROM, POS); the STR flag says which path wrote them.
"""
import gzip
import sys


def records(path):
    opener = gzip.open if path.endswith(".gz") else open
    out = {}
    with opener(path, "rt") as fh:
        for line in fh:
            if line[0] == "#":
                continue
            f = line.rstrip("\n").split("\t")
            gts = tuple(s.split(":")[0] for s in f[9:])
            is_str = "STR" in f[7].split(";")
            out[(f[0], int(f[1]))] = (f[3], f[4], gts, f[5], is_str)
    return out


a, b = records(sys.argv[1]), records(sys.argv[2])
show = "--show" in sys.argv
counts = {}
for key in sorted(set(a) | set(b)):
    ra, rb = a.get(key), b.get(key)
    if ra == rb:
        continue
    path = "STR" if (ra or rb)[4] else "generic"
    if ra is None or rb is None:
        kind = "only in " + ("second" if ra is None else "first")
    elif ra[:3] != rb[:3]:
        n_gt = sum(x != y for x, y in zip(ra[2], rb[2]))
        kind = "alleles or genotypes" if ra[:2] != rb[:2] else "genotypes only"
        if show:
            print(key, path, ra[0], ra[1], "->", rb[0], rb[1], f"{n_gt} genotypes differ", ra[3], "->", rb[3])
    else:
        kind = "QUAL only"
    counts[(kind, path)] = counts.get((kind, path), 0) + 1
print(f"records: {len(a)} / {len(b)}; samples: {len(next(iter(a.values()))[2]) if a else 0}")
for k in sorted(counts):
    print(f"  {k[0]:22s} {k[1]:8s} {counts[k]}")
