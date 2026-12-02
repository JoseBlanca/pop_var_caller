"""Truth haplotypes over a window, from a phased truth VCF.

`truth_haplotypes(vcf, fasta, chrom, start, end, sample)` returns the window widened to cover
every truth record that overlaps it, and the sample's two haplotype sequences over the widened
window. The truth VCFs used here (GIAB HG002 tandem-repeat v1.0.1, the reporter's issue-1 truth)
are phased per record, so the two haplotypes are built record by record from the phased genotype.
"""

import pysam

_UNINDEXED = {}


def _overlapping(vcf, chrom, start, end):
    out = []
    try:
        recs = vcf.fetch(chrom, max(0, start - 200), end + 200)
    except ValueError:  # a small VCF without an index: read it whole, once
        key = vcf.filename
        if key not in _UNINDEXED:
            _UNINDEXED[key] = list(vcf)
        recs = [r for r in _UNINDEXED[key] if r.chrom == chrom]
    for rec in recs:
        s, e = rec.pos - 1, rec.pos - 1 + len(rec.ref)
        if e > start and s < end:
            out.append(rec)
    return out


def widen(vcf, chrom, start, end):
    s, e = start, end
    while True:
        recs = _overlapping(vcf, chrom, s, e)
        ns = min([s] + [r.pos - 1 for r in recs])
        ne = max([e] + [r.pos - 1 + len(r.ref) for r in recs])
        if (ns, ne) == (s, e):
            return s, e, recs
        s, e = ns, ne


def truth_haplotypes(vcf, fasta, chrom, start, end, sample):
    s, e, recs = widen(vcf, chrom, start, end)
    ref = fasta.fetch(chrom, s, e).upper()
    haps = []
    for h in range(2):
        seq, pos = [], s
        for rec in sorted(recs, key=lambda r: r.pos):
            gt = rec.samples[sample]["GT"]
            if gt is None or gt[h] is None or gt[h] == 0:
                continue
            allele = ([rec.ref] + list(rec.alts))[gt[h]].upper()
            rs = rec.pos - 1
            if rs < pos:
                raise ValueError(f"overlapping truth records on one haplotype at {chrom}:{rec.pos}")
            seq.append(ref[pos - s:rs - s])
            seq.append(allele)
            pos = rs + len(rec.ref)
        seq.append(ref[pos - s:])
        haps.append("".join(seq))
    return s, e, tuple(haps)
