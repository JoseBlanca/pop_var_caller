"""Genotype changes between two VCFs of one cohort (no truth): per record, how many samples'
called allele sequences differ.

    uv run --with pysam python gtdiff.py BASE.vcf.gz TEST.vcf.gz [--show N]
"""
import argparse

import pysam


def calls(path):
    vf = pysam.VariantFile(path)
    samples = list(vf.header.samples)
    out = {}
    for rec in vf:
        alleles = [rec.ref] + list(rec.alts or [])
        gts = []
        for s in samples:
            gt = rec.samples[s]["GT"]
            gts.append(tuple(sorted("." if a is None else alleles[a] for a in gt)))
        out[(rec.chrom, rec.pos)] = (rec.ref, ",".join(rec.alts or []), gts)
    return samples, out


ap = argparse.ArgumentParser()
ap.add_argument("base")
ap.add_argument("test")
ap.add_argument("--show", type=int, default=15)
a = ap.parse_args()
samples, base = calls(a.base)
_, test = calls(a.test)
changed = []
for key in sorted(set(base) | set(test)):
    b, t = base.get(key), test.get(key)
    if b is None or t is None:
        changed.append((len(samples), key, "only in " + ("test" if b is None else "base"),
                        b or t))
        continue
    n = sum(1 for x, y in zip(b[2], t[2]) if x != y)
    if n or b[1] != t[1]:
        changed.append((n, key, f"{b[0]} {b[1]} -> {t[1]}", None))
print(f"records changed {len(changed)}\tgenotypes changed "
      f"{sum(c[0] for c in changed if not c[2].startswith('only'))}"
      f"\trecords only in one {sum(1 for c in changed if c[2].startswith('only'))}")
for n, key, what, _ in sorted(changed, reverse=True)[: a.show]:
    print(f"{key[0]}:{key[1]}\t{n}\t{what}")
