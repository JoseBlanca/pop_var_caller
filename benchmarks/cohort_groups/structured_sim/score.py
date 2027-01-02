"""Score a call set against a simulation's truth, per sample and stretch.

Copied from `benchmarks/stray_reads_sim/score.py` (branch `stray-reads`); a simulation without
`regions.tsv` (this one) scores every sample's genome as `elsewhere`.

    uv run python score.py <sim dir> <reference.fa> <calls.vcf.gz> <out.tsv>

Calls (FILTER PASS or `.`) and truth are split into one record per alternative allele and
left-aligned (`bcftools norm -m -any -a`), so the unit is one sample's genotype for one allele.
Per sample and per stretch of that sample (`het_region`: a tile or block heterozygous by design;
`stray_window`: a window carrying a stray genome; `elsewhere`), and per SNP or indel:

| metric | truth | call |
|---|---|---|
| `true_het` | heterozygous | anything |
| `true_het_found` | heterozygous | heterozygous |
| `true_het_called_hom` | heterozygous | homozygous (reference or alternative) |
| `true_het_no_call` | heterozygous | no record, or a missing genotype |
| `homalt_called_het` | homozygous alternative | heterozygous |
| `ref_called_het` | homozygous reference, or not a variant | heterozygous |
| `true_homalt_found` | homozygous alternative | homozygous alternative |
"""

import bisect
import subprocess
import sys
from collections import defaultdict


def query(cmd):
    return subprocess.run(cmd, shell=True, capture_output=True, text=True, check=True,
                          executable="/bin/bash").stdout.splitlines()


def dosage(gt):
    parts = gt.replace("|", "/").split("/")
    if any(a == "." for a in parts):
        return None
    return sum(a == "1" for a in parts)


def alleles(vcf, reference, filters):
    flt = f"-f {filters}" if filters else ""
    cmd = (f"bcftools view --no-version {flt} {vcf} | bcftools norm --no-version -f {reference} "
           f"-m -any -a --atom-overlaps . 2>/dev/null | bcftools query -H -f '%POS\\t%REF\\t%ALT[\\t%GT]\\n'")
    lines = query(cmd)
    header = lines[0].lstrip("# ").split("\t")
    samples = [h.split("]", 1)[1].rsplit(":", 1)[0] for h in header[3:]]
    out = {}
    for line in lines[1:]:
        pos, ref, alt, *gts = line.split("\t")
        if alt in (".", "*"):
            continue
        key = (int(pos), ref, alt)
        d = [dosage(g) for g in gts]
        seen = out.get(key)
        if seen is not None:  # two records of one allele: keep the larger dosage
            d = [a if b is None else b if a is None else max(a, b) for a, b in zip(d, seen)]
        out[key] = d
    return samples, out


def stretches(sim_dir):
    by = defaultdict(list)
    import os
    if not os.path.exists(f"{sim_dir}/regions.tsv"):
        return {}
    with open(f"{sim_dir}/regions.tsv") as fh:
        next(fh)
        for line in fh:
            s, kind, a, b, *_ = line.rstrip("\n").split("\t")
            label = "stray_window" if kind == "stray_window" else "het_region"
            by[s].append((int(a), int(b), label))
    return {s: (sorted(v), [x[0] for x in sorted(v)]) for s, v in by.items()}


def stretch_of(table, sample, pos0):
    if sample not in table:
        return "elsewhere"
    iv, starts = table[sample]
    i = bisect.bisect_right(starts, pos0) - 1
    if i >= 0 and iv[i][0] <= pos0 < iv[i][1]:
        return iv[i][2]
    return "elsewhere"


def main(sim_dir, reference, calls, out):
    t_samples, truth = alleles(f"{sim_dir}/truth.vcf.gz", reference, None)
    c_samples, called = alleles(calls, reference, "PASS,.")
    table = stretches(sim_dir)
    col = {s: i for i, s in enumerate(c_samples)}
    counts = defaultdict(int)
    for key in set(truth) | set(called):
        pos, ref, alt = key
        vtype = "snp" if len(ref) == len(alt) == 1 else "indel"
        t = truth.get(key)
        c = called.get(key)
        for ti, s in enumerate(t_samples):
            if s not in col:  # a sample of the truth this cohort does not hold
                continue
            td = t[ti] if t else 0
            cd = c[col[s]] if c else None
            if c is None and td == 0:
                continue
            k = (s, stretch_of(table, s, pos - 1), vtype)
            if td == 1:
                counts[k + ("true_het",)] += 1
                if cd == 1:
                    counts[k + ("true_het_found",)] += 1
                elif cd is None:
                    counts[k + ("true_het_no_call",)] += 1
                else:
                    counts[k + ("true_het_called_hom",)] += 1
            elif td == 2:
                if cd == 1:
                    counts[k + ("homalt_called_het",)] += 1
                elif cd == 2:
                    counts[k + ("true_homalt_found",)] += 1
            elif cd == 1:
                counts[k + ("ref_called_het",)] += 1
    with open(out, "w") as fh:
        fh.write("sample\tstretch\tvariant_type\tmetric\tvalue\n")
        for k in sorted(counts):
            fh.write("\t".join(k) + f"\t{counts[k]}\n")


if __name__ == "__main__":
    main(*sys.argv[1:5])
