"""Score a pvc VCF against the catalogue's expected haplotypes.

    uv run --with pysam python score.py --cases CASES.tsv --expected EXPECTED.tsv \
        --ref REF.fa --vcf CALLS.vcf[.gz] --mode direct|psp --out RESULTS.tsv

CASES.tsv: case, category, chrom, start, end (0-based, half-open window), plus any further
columns (ignored here). EXPECTED.tsv: case, sample, haplotype1, haplotype2 — the sample's two
true sequences over the window.

**How a sample is scored at a case.** Every record of the call set whose reference span overlaps
the window is taken, and the window is widened to cover them (repeatedly, until no further record
overlaps). Over the widened window the sample's two called haplotypes are rebuilt from its
genotypes: records in one phase set keep their order, every other record may go either way, and
the assignment that matches the expected pair best is kept. The expected haplotypes are extended
with the reference over the widening, which assumes no true variant lies in it (the cases were
chosen with no truth record within 25 bases of a window). The sample is

  right    both called haplotypes are the expected ones;
  nocall   every record it has in the window is `./.` (or a missing allele);
  ambiguous  the expected answer itself is ambiguous: its reads fit stutter and a second
           haplotype alike (tomato's read-bases answers); counted apart, never right or wrong.

Expected rows with sample `*` name haplotypes the cohort carries though no scored sample is known
to; a call of one is not counted as invented.
  split    the expected haplotypes are one of several the genotypes allow: the true haplotype is
           written as pieces in unphased records, and another assignment of them is as likely;
  wrong    otherwise — a wrong allele, a missing one, or records that overlap on one haplotype.

A sample with no record in the window is called homozygous reference.

**Alleles.** Over all samples of a case, the called haplotypes no sample truly carries are
*invented*; the true non-reference haplotypes no sample is called with are *missed*.

A case is right when every sample is right, and split when every sample is right or split. Output: one row per case, then totals per category.
"""

import argparse
import itertools
import sys
from collections import Counter, defaultdict

import pysam

# The expected-haplotype value of a sample whose reads cannot tell stutter from a real allele
# (lib/stutter.py): it is counted apart, neither right nor wrong.
AMBIGUOUS = "AMBIGUOUS"


def load_calls(path):
    vf = pysam.VariantFile(path)
    samples = list(vf.header.samples)
    by_chrom = defaultdict(list)
    for rec in vf:
        alleles = [rec.ref.upper()] + [a.upper() for a in (rec.alts or [])]
        gts = {}
        for s in samples:
            smp = rec.samples[s]
            gt = smp.get("GT")
            ps = smp.get("PS") if "PS" in rec.format else None
            gts[s] = (gt, bool(smp.phased), ps)
        by_chrom[rec.chrom].append(dict(start=rec.pos - 1, end=rec.pos - 1 + len(rec.ref),
                                        alleles=alleles, gts=gts,
                                        text=f"{rec.pos}:{rec.ref}>{','.join(rec.alts or [])}"))
    for v in by_chrom.values():
        v.sort(key=lambda r: r["start"])
    return samples, by_chrom


def overlapping(recs, s, e):
    return [r for r in recs if r["end"] > s and r["start"] < e
            or (r["start"] == r["end"] == s)]


def widen(recs, s, e):
    while True:
        ov = overlapping(recs, s, e)
        ns = min([s] + [r["start"] for r in ov])
        ne = max([e] + [r["end"] for r in ov])
        if (ns, ne) == (s, e):
            return s, e, ov
        s, e = ns, ne


def called_pairs(recs, sample, s, e, refseq, max_records=10):
    """Every (hap1, hap2) the sample's genotypes allow over [s, e). None if every record is a
    no-call."""
    entries = []
    any_called = False
    for r in recs:
        gt, phased, ps = r["gts"][sample]
        if gt is None or len(gt) == 0:
            continue
        if any(a is not None for a in gt):
            any_called = True
        gt = tuple(gt) if len(gt) == 2 else (gt[0], gt[0])
        alleles = tuple("N?" if a is None else r["alleles"][a] for a in gt)
        if all(a == r["alleles"][0] for a in alleles):
            continue
        group = ("ps", ps) if phased and ps is not None else ("rec", id(r))
        entries.append((r, alleles, group))
    if not any_called and recs:
        return None
    entries = entries[:max_records]
    groups = list(dict.fromkeys(g for _, _, g in entries))
    pairs = set()
    for flips in itertools.product((False, True), repeat=max(0, len(groups) - 1)):
        flip_of = {g: (False if i == 0 else flips[i - 1]) for i, g in enumerate(groups)}
        haps = []
        ok = True
        for h in range(2):
            seq, pos = [], s
            for r, alleles, g in entries:
                a = alleles[1 - h] if flip_of[g] else alleles[h]
                if a == r["alleles"][0]:
                    continue
                if r["start"] < pos:
                    ok = False
                    break
                seq.append(refseq[pos - s:r["start"] - s])
                seq.append(a)
                pos = r["end"]
            if not ok:
                break
            seq.append(refseq[pos - s:])
            haps.append("".join(seq))
        if ok:
            pairs.add(tuple(haps))
    return pairs or {("<overlap>", "<overlap>")}


def score_pair(pairs, expected):
    """The assignment with the most expected haplotypes; ties go to the first in sorted order,
    so that the same call set always scores the same (a set's order varies between runs)."""
    best = None
    for p in sorted(pairs):
        left = list(expected)
        right = 0
        for h in p:
            if h in left:
                left.remove(h)
                right += 1
        cand = (right, p)
        if best is None or cand[0] > best[0]:
            best = cand
    return best


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cases", required=True)
    ap.add_argument("--expected", required=True)
    ap.add_argument("--ref", required=True)
    ap.add_argument("--vcf", required=True)
    ap.add_argument("--mode", default="direct")
    ap.add_argument("--out", required=True)
    ap.add_argument("--details", help="one row per case and sample")
    args = ap.parse_args()
    fasta = pysam.FastaFile(args.ref)
    samples, calls = load_calls(args.vcf)
    expected = defaultdict(dict)
    with open(args.expected) as fh:
        next(fh)
        for line in fh:
            case, sample, h1, h2 = line.rstrip("\n").split("\t")[:4]
            expected[case][sample] = (h1.upper(), h2.upper())
    cases = []
    with open(args.cases) as fh:
        header = next(fh).rstrip("\n").split("\t")
        for line in fh:
            f = dict(zip(header, line.rstrip("\n").split("\t")))
            cases.append(f)
    out = open(args.out, "w")
    out.write("mode\tcategory\tcase\tverdict\tsamples_right\tsamples_split\tsamples_wrong\t"
              "samples_nocall\tsamples_ambiguous\t"
              "haplotypes_right\tinvented\tmissed\tcalled_records\n")
    det = open(args.details, "w") if args.details else None
    if det:
        det.write("mode\tcase\tsample\tverdict\texpected\tcalled\n")
    for c in cases:
        case, chrom = c["case"], c["chrom"]
        ws, we = int(c["start"]), int(c["end"])
        recs = calls.get(chrom, [])
        s, e, ov = widen(recs, ws, we)
        ref_full = fasta.fetch(chrom, s, e).upper()
        lpad, rpad = ref_full[:ws - s], ref_full[len(ref_full) - (e - we):] if e > we else ""
        counts = Counter()
        hap_right = 0
        called_haps, true_haps = set(), set()
        refwin = ref_full
        known = set()
        for sample, (h1, h2) in sorted(expected[case].items()):
            if sample == "*":
                # a haplotype the cohort carries, though no scored sample is known to: a call of
                # it is not invented
                known.add(lpad + h1 + rpad)
                continue
            if h1 == AMBIGUOUS:
                counts["ambiguous"] += 1
                if det:
                    det.write(f"{args.mode}\t{case}\t{sample}\tambiguous\t-\t-\n")
                continue
            exp = (lpad + h1 + rpad, lpad + h2 + rpad)
            true_haps.update(exp)
            if sample not in samples:
                counts["wrong"] += 1
                continue
            pairs = called_pairs(ov, sample, s, e, ref_full)
            if pairs is None:
                verdict, called = "nocall", "./."
            else:
                right, best = score_pair(pairs, exp)
                hap_right += right
                called_haps.update(best)
                verdict = "right" if right == 2 else "wrong"
                if verdict == "right" and len({tuple(sorted(p)) for p in pairs}) > 1:
                    verdict = "split"
                called = "/".join(best)
            counts[verdict] += 1
            if det:
                det.write(f"{args.mode}\t{case}\t{sample}\t{verdict}\t{exp[0]}/{exp[1]}\t{called}\n")
        invented = len({h for h in called_haps if h not in true_haps and h not in known})
        missed = len({h for h in true_haps if h != refwin and h not in called_haps})
        n = sum(v for k, v in counts.items() if k != "ambiguous")
        verdict = ("ambiguous" if n == 0 else "right" if counts["right"] == n else
                   "split" if counts["right"] + counts["split"] == n else "wrong")
        out.write(f"{args.mode}\t{c['category']}\t{case}\t{verdict}\t{counts['right']}\t"
                  f"{counts['split']}\t{counts['wrong']}\t{counts['nocall']}\t{counts['ambiguous']}\t{hap_right}/{2 * n}\t{invented}\t"
                  f"{missed}\t{'; '.join(r['text'] for r in ov) or '-'}\n")
    out.close()
    if det:
        det.close()


if __name__ == "__main__":
    sys.exit(main())
