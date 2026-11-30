"""Per-site comparison of two pvc VCFs of one sample against a truth VCF.

    uv run --with pysam python sitecmp.py --ref REF.fa --truth TRUTH.vcf.gz \
        --base BASE.vcf.gz --test TEST.vcf.gz [--sample-truth N] [--tsv OUT.tsv]

Only the records the two call sets do not write identically are scored (identical = same
position, REF, and the same called allele sequences; QUAL, GQ and FILTER are ignored, and a
record whose GT has no called allele counts as absent). Each such record is widened to every
overlapping record of either call set and of the truth, until nothing more overlaps, so that a
site is one stretch of reference all three sets describe whole. On that stretch each set's two
haplotype sequences are rebuilt; an unphased genotype offers every assignment of its alleles to
the two haplotypes, and the assignment that matches the truth best is taken. A site's score is
how many of the two called haplotypes are a truth haplotype (`right`, 0-2) and how many are
called but are not (`false`; a missing allele `.` is neither). The test set is *better* at a site
when it has more right, or as many right and fewer false; *worse* the other way round.
"""

import argparse
import itertools
import sys

import pysam


def called_alleles(rec, sample):
    gt = rec.samples[sample]["GT"]
    if gt is None or all(a is None for a in gt):
        return None
    alleles = [rec.ref] + list(rec.alts or [])
    out = []
    for a in gt:
        out.append(None if a is None else alleles[a])
    return tuple(out), rec.samples[sample].phased


def load(path, sample=0):
    vf = pysam.VariantFile(path)
    s = list(vf.header.samples)[sample]
    recs = []
    for rec in vf:
        ca = called_alleles(rec, s)
        if ca is None:
            continue
        alleles, phased = ca
        if all(a == rec.ref for a in alleles if a is not None) and None not in alleles:
            continue  # hom-ref: nothing to apply
        recs.append(
            dict(chrom=rec.chrom, start=rec.pos - 1, end=rec.pos - 1 + len(rec.ref), ref=rec.ref,
                 alleles=alleles, phased=phased, key=(rec.chrom, rec.pos, rec.ref, tuple(sorted(
                     a or "." for a in alleles))),
                 text=f"{rec.chrom}:{rec.pos} {rec.ref} {'/'.join(a or '.' for a in alleles)}"))
    return recs


class Index:
    def __init__(self, recs):
        self.by_chrom = {}
        for r in recs:
            self.by_chrom.setdefault(r["chrom"], []).append(r)
        for v in self.by_chrom.values():
            v.sort(key=lambda r: r["start"])
        self.starts = {c: [r["start"] for r in v] for c, v in self.by_chrom.items()}
        self.maxlen = {c: max((r["end"] - r["start"]) for r in v) for c, v in self.by_chrom.items()}

    def overlapping(self, chrom, s, e):
        import bisect
        v = self.by_chrom.get(chrom, [])
        if not v:
            return []
        lo = bisect.bisect_left(self.starts[chrom], s - self.maxlen[chrom])
        out = []
        for r in v[lo:]:
            if r["start"] >= e:
                break
            if r["end"] > s or (r["start"] == s and r["end"] == s):
                out.append(r)
        return out


def haplotype_pairs(recs, s, e, refseq, max_records=12):
    """Every (hap1, hap2) the records allow over [s, e), as sequences."""
    recs = sorted(recs, key=lambda r: r["start"])
    if len(recs) > max_records:
        recs = recs[:max_records]
    choices = []
    for i, r in enumerate(recs):
        a = r["alleles"] if len(r["alleles"]) == 2 else (r["alleles"][0], r["alleles"][0])
        if r["phased"] or a[0] == a[1] or i == 0:
            choices.append([a])
        else:
            choices.append([a, (a[1], a[0])])
    pairs = set()
    for combo in itertools.product(*choices):
        haps = []
        ok = True
        for h in range(2):
            seq = []
            pos = s
            for r, a in zip(recs, combo):
                allele = a[h]
                if allele is None:
                    allele = "N?"  # a missing allele: a marker no truth haplotype holds
                if allele == r["ref"]:
                    continue
                if r["start"] < pos:
                    ok = False
                    break
                seq.append(refseq[pos - s:r["start"] - s])
                seq.append(allele)
                pos = r["end"]
            if not ok:
                break
            seq.append(refseq[pos - s:e - s])
            haps.append("".join(seq))
        if ok:
            pairs.add(tuple(haps))
    return pairs or {("<conflict>", "<conflict>")}


def score(call_pairs, truth_pairs):
    best = None
    for c in call_pairs:
        for t in truth_pairs:
            tl = list(t)
            right = 0
            missing = 0
            for h in c:
                if "N?" in h:
                    missing += 1
                elif h in tl:
                    tl.remove(h)
                    right += 1
            false = 2 - right - missing
            cand = (right, -false)
            if best is None or cand > best:
                best = cand
    return best[0], -best[1]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--ref", required=True)
    ap.add_argument("--truth", required=True)
    ap.add_argument("--base", required=True)
    ap.add_argument("--test", required=True)
    ap.add_argument("--tsv")
    args = ap.parse_args()
    fa = pysam.FastaFile(args.ref)
    base = load(args.base)
    test = load(args.test)
    truth = load(args.truth)
    bk = {r["key"] for r in base}
    tk = {r["key"] for r in test}
    seeds = [r for r in base if r["key"] not in tk] + [r for r in test if r["key"] not in bk]
    ib, it, itr = Index(base), Index(test), Index(truth)
    # Widen each seed to a stable interval, then merge overlapping intervals.
    intervals = []
    for r in seeds:
        c, s, e = r["chrom"], r["start"], max(r["end"], r["start"] + 1)
        while True:
            ns, ne = s, e
            for idx in (ib, it, itr):
                for o in idx.overlapping(c, s, e):
                    ns, ne = min(ns, o["start"]), max(ne, o["end"])
            if (ns, ne) == (s, e):
                break
            s, e = ns, ne
        intervals.append((c, s, e))
    intervals.sort()
    merged = []
    for c, s, e in intervals:
        if merged and merged[-1][0] == c and s < merged[-1][2]:
            merged[-1] = (c, merged[-1][1], max(e, merged[-1][2]))
        else:
            merged.append((c, s, e))
    better = worse = same = 0
    lines = []
    for c, s, e in merged:
        refseq = fa.fetch(c, s, e)
        tp = haplotype_pairs(itr.overlapping(c, s, e), s, e, refseq)
        bs = score(haplotype_pairs(ib.overlapping(c, s, e), s, e, refseq), tp)
        ts = score(haplotype_pairs(it.overlapping(c, s, e), s, e, refseq), tp)
        if ts[0] > bs[0] or (ts[0] == bs[0] and ts[1] < bs[1]):
            verdict = "better"
            better += 1
        elif ts == bs:
            verdict = "same"
            same += 1
        else:
            verdict = "worse"
            worse += 1
        desc = lambda idx: "; ".join(o["text"] for o in idx.overlapping(c, s, e)) or "-"
        lines.append(f"{c}\t{s + 1}\t{e}\t{verdict}\tbase {bs[0]}r{bs[1]}f\ttest {ts[0]}r{ts[1]}f"
                     f"\tbase: {desc(ib)}\ttest: {desc(it)}\ttruth: {desc(itr)}")
    if args.tsv:
        with open(args.tsv, "w") as fh:
            fh.write("\n".join(lines) + ("\n" if lines else ""))
    print(f"sites\t{len(merged)}\tbetter\t{better}\tworse\t{worse}\tsame\t{same}")


if __name__ == "__main__":
    sys.exit(main())
