"""One row per (truth biallelic SNP, sample): the truth, the sample's read depth there, and the
genotype each call set wrote, for the imputation-gap diagnosis (imputation_gap.md).

usage: gap_join.py truth.vcf.gz depth.tsv.gz name=calls.vcf.gz [name=calls.vcf.gz ...] > rows.tsv.gz

Columns: chrom, pos, alt_freq (truth, over the cohort's 2N copies), sample, depth, truth (alt
copies 0/1/2), then per call set: its alt-copy count (-1 uncalled or no record, 9 an allele
outside the truth's two) and its GQ (-1 where absent; from GP where there is no GQ). A call set
named with a trailing `+` (e.g. `stitch+=calls.vcf.gz`) is read as the GP's most probable genotype
with its GQ from that GP, uncalled genotypes included. A call matches a truth site when a record
starts at the same position with the same reference allele, as in score.py.
"""
import gzip
import math
import sys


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


def alt_copies(field, keys, alleles, truth_alleles):
    parts = field.split(":")
    gt = parts[keys.index("GT")] if "GT" in keys else "."
    calls = gt.replace("|", "/").split("/")
    if any(p in (".", "") for p in calls):
        return -1
    out = 0
    for p in calls:
        a = alleles[int(p)]
        if a == truth_alleles[1]:
            out += 1
        elif a != truth_alleles[0]:
            return 9
    return out


def from_gp(field, keys):
    """(argmax-GP alt copies, phred of 1 - max GP) of a biallelic call; (-1, -1) without GP."""
    parts = field.split(":")
    if "GP" not in keys or keys.index("GP") >= len(parts) or parts[keys.index("GP")] in (".", ""):
        return -1, -1
    gp = [float(x) for x in parts[keys.index("GP")].split(",")]
    if len(gp) != 3:
        return -1, -1
    best = max(range(3), key=gp.__getitem__)
    rest = max(1e-10, 1 - gp[best])
    return best, int(-10 * math.log10(rest))


def quality(field, keys):
    if "GQ" not in keys:
        return from_gp(field, keys)[1]
    parts = field.split(":")
    i = keys.index("GQ")
    if i >= len(parts) or parts[i] in (".", ""):
        return -1
    return int(float(parts[i]))


def main():
    truth_path, depth_path = sys.argv[1:3]
    sets = [a.split("=", 1) for a in sys.argv[3:]]
    truth = {}
    for samples, f in records(truth_path):
        alleles = [f[3]] + f[4].split(",")
        if len(alleles) != 2 or len(alleles[0]) != 1 or len(alleles[1]) != 1:
            continue
        gts = []
        for c in f[9:]:
            gts.append(sum(int(x) for x in c.split(":")[0].replace("|", "/").split("/")))
        truth[(f[0], int(f[1]))] = (alleles, gts)
        truth_samples = samples
    depth = {}
    for line in gzip.open(depth_path, "rt"):
        f = line.rstrip("\n").split("\t")
        key = (f[0], int(f[1]))
        if key in truth:
            depth[key] = f[2:]
    calls = []
    for name, path in sets:
        by_gp = name.endswith("+")
        found = {}
        for samples, f in records(path):
            key = (f[0], int(f[1]))
            if key not in truth or key in found:
                continue
            t_alleles = truth[key][0]
            alleles = [f[3]] + f[4].split(",")
            if alleles[0] != t_alleles[0]:
                continue
            keys = f[8].split(":")
            col = dict(zip(samples, f[9:]))
            if by_gp and len(alleles) == 2 and alleles[1] == t_alleles[1]:
                found[key] = [from_gp(col[s], keys) if s in col else (-1, -1) for s in truth_samples]
            else:
                found[key] = [
                    (alt_copies(col[s], keys, alleles, t_alleles), quality(col[s], keys)) if s in col else (-1, -1)
                    for s in truth_samples
                ]
        calls.append(found)
    out = sys.stdout
    out.write("chrom\tpos\talt_freq\tsample\tdepth\ttruth")
    for name, _ in sets:
        out.write(f"\t{name}\t{name}_gq")
    out.write("\n")
    n = len(truth_samples)
    absent = [(-1, -1)] * n
    for key in sorted(truth):
        alleles, gts = truth[key]
        freq = sum(gts) / (2 * n)
        d = depth.get(key, ["0"] * n)
        per = [c.get(key, absent) for c in calls]
        for i in range(n):
            row = [key[0], str(key[1]), f"{freq:.4f}", truth_samples[i], d[i], str(gts[i])]
            for p in per:
                row += [str(p[i][0]), str(p[i][1])]
            out.write("\t".join(row) + "\n")


if __name__ == "__main__":
    main()
