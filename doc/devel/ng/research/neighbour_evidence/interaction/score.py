"""Genotype outcomes of one call set against the simulation's truth, per sample group.

usage: score.py truth.vcf.gz calls.vcf.gz depth.tsv.gz groups.tsv > scores.tsv

Counted over every sample at the truth's biallelic SNPs and short indels (alleles of at most 50
bases). A call matches a truth site when a record starts at the same position with the same
reference allele; genotypes are compared as sorted allele strings. "with reads" means the sample has
at least one read over the site's first base (samtools depth -a -J, in samples.txt order).

Output rows: group, kind (SNP/indel), reads (with/without), truth (het/alt/ref), outcome, count.
Outcomes: right; called_ref, called_alt, called_het (wrong, by what was called); other (wrong, an
allele outside the truth's two); missing (./.); no_record. Plus, per group, `false_site`: non-ref
genotypes in records that overlap no truth record and no simulated STR segment or bundle (reads
column `.`, truth `none`). Wrong genotypes are split by outcome; `missing` and `no_record` stay apart.
"""
import bisect
import gzip
import sys
from collections import Counter


def records(path):
    samples = None
    for line in gzip.open(path, "rt"):
        if line.startswith("##"):
            continue
        f = line.rstrip("\n").split("\t")
        if line.startswith("#"):
            samples = f[9:]
            continue
        yield samples, f


def genotype(field, keys):
    gt = field.split(":")[keys.index("GT")] if "GT" in keys else "."
    parts = gt.replace("|", "/").split("/")
    if any(p in (".", "") for p in parts):
        return None
    return [int(p) for p in parts]


def main():
    truth_path, calls_path, depth_path, groups_path = sys.argv[1:5]
    group = dict(line.rstrip("\n").split("\t")[:2] for line in open(groups_path) if line.strip())

    truth = {}
    spans = {}
    samples = None
    for samples, f in records(truth_path):
        spans.setdefault(f[0], []).append((int(f[1]), int(f[1]) + len(f[3]) - 1))
        alleles = [f[3]] + f[4].split(",")
        if len(alleles) != 2 or max(map(len, alleles)) > 50:
            continue
        kind = "SNP" if len(alleles[0]) == len(alleles[1]) == 1 else "indel"
        keys = f[8].split(":")
        gts = [genotype(c, keys) for c in f[9:]]
        truth[(f[0], int(f[1]))] = (alleles, kind, gts)
    truth_samples = samples
    # The simulator's STR segments and bundles, beside the truth file: padded 10 bases each side.
    sim_dir = truth_path.rsplit("/", 1)[0]
    for bed in ("segments.bed", "bundles.bed"):
        for line in open(f"{sim_dir}/{bed}"):
            if line.startswith("#"):
                continue
            c, a, b = line.split("\t")[:3]
            spans.setdefault(c, []).append((int(a) + 1 - 10, int(b) + 10))
    for chrom in spans:
        spans[chrom].sort()
    starts = {c: [a for a, _ in v] for c, v in spans.items()}
    longest = {c: max(b - a for a, b in v) for c, v in spans.items()}

    def overlaps_truth(chrom, start, end):
        if chrom not in spans:
            return False
        lo = bisect.bisect_left(starts[chrom], start - longest[chrom])
        hi = bisect.bisect_right(starts[chrom], end)
        return any(b >= start for _, b in spans[chrom][lo:hi])

    reads = {}
    for line in gzip.open(depth_path, "rt"):
        f = line.rstrip("\n").split("\t")
        key = (f[0], int(f[1]))
        if key in truth:
            reads[key] = [int(x) > 0 for x in f[2:]]

    n = Counter()
    seen = set()
    for samples, f in records(calls_path):
        key = (f[0], int(f[1]))
        alleles = [f[3]] + f[4].split(",")
        keys = f[8].split(":")
        column = {s: c for s, c in zip(samples, f[9:])}
        if key not in truth:
            if overlaps_truth(f[0], key[1], key[1] + len(f[3]) - 1):
                continue
            for s in samples:
                g = genotype(column[s], keys)
                if g and any(g):
                    n[(group.get(s, "?"), "all", ".", "none", "false_site")] += 1
            continue
        t_alleles, kind, t_gts = truth[key]
        if alleles[0] != t_alleles[0] or key in seen:
            continue
        seen.add(key)
        for i, s in enumerate(truth_samples):
            t = sorted(t_alleles[x] for x in t_gts[i])
            tclass = "het" if t[0] != t[1] else ("ref" if t[0] == t_alleles[0] else "alt")
            r = "with" if reads[key][i] else "without"
            g = genotype(column[s], keys) if s in column else None
            if g is None:
                outcome = "missing"
            else:
                c = sorted(alleles[x] for x in g)
                if c == t:
                    outcome = "right"
                elif any(a not in t_alleles for a in c):
                    outcome = "other"
                else:
                    outcome = ("called_het" if c[0] != c[1]
                               else "called_ref" if c[0] == t_alleles[0] else "called_alt")
            n[(group.get(s, "?"), kind, r, tclass, outcome)] += 1
    for key, (t_alleles, kind, t_gts) in truth.items():
        if key in seen:
            continue
        for i, s in enumerate(truth_samples):
            t = sorted(t_alleles[x] for x in t_gts[i])
            tclass = "het" if t[0] != t[1] else ("ref" if t[0] == t_alleles[0] else "alt")
            r = "with" if reads.get(key, [False] * len(truth_samples))[i] else "without"
            n[(group.get(s, "?"), kind, r, tclass, "no_record")] += 1

    print("group\tkind\treads\ttruth\toutcome\tcount")
    for k in sorted(n):
        print("\t".join(k) + f"\t{n[k]}")


if __name__ == "__main__":
    main()
