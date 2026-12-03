"""For every call of a classified table, the read pairs that join it to a confident heterozygous
neighbour, tabulated by the neighbour's copy, and the score that says whether the variant's reads
look like one copy's or like reads spread over both.

    uv run --with pysam --with rapidfuzz python read_linkage.py --ref REF.fa --bam ALN.bam \
        --calls CALLS.vcf.gz --classified CLASSIFIED.tsv --out OUT.tsv [--max-distance 1000]

**Neighbours.** A neighbour is a record of the same call set that is a biallelic SNP, PASS, GQ 30
or more, genotype 0/1, not an STR record, within `--max-distance` bases of the call and outside its
REF span. These are the genotypes pvc itself links when it writes phase from reads.

**Reads.** Reads are kept as pvc keeps them for calling: no duplicates, QC failures, secondary,
supplementary or unmapped reads, mapping quality 20 or more. A *fragment* is a read pair (one read
when its mate is absent). A fragment's allele at a site comes from whichever mate covers the site;
when both do and disagree, the fragment says nothing there.

- At a neighbour, the base aligned to its position, with base quality 20 or more, gives copy 1
  (the neighbour's reference base) or copy 2 (its alternative base). Any other base: unknown.
- At the call, each allele of the called genotype and the reference is written out as a stretch
  of haplotype sequence, with the reference around it. The stretch is widened until every allele's
  sequence agrees on three bases each side, so an indel the aligner placed anywhere inside a repeat
  is still found. The read's bases between those anchor bases are compared with each allele's; the
  allele at the smallest edit distance, if unique and at most 2 + 1 per 10 bases, is the read's
  (another variant of the sample a few bases away puts the read one or two edits from every allele).
  At a SNP the base must also have quality 13 or more. A read that does not reach both anchors with
  aligned bases says nothing.

**Table.** Per call and neighbour: variant fragments (any called non-reference allele) and
reference fragments on copy 1 and on copy 2 — `v1 r1 v2 r2`. The neighbour kept is the one with the
most fragments informative at both sites (nearest on a tie).

**Score.** `spread_score` is a log10 likelihood ratio. Its numerator: the variant's reads are spread
over both copies in one proportion f, scored only when at least one linked fragment shows
the variant (otherwise 0), (fitted, f = variant / all), independently of the copy — what
a sequencing error or a third, collapsed copy gives. Its denominator: the best of three genotypes
read through the copies — variant on copy 1 only, variant on copy 2 only, variant on both (hom-alt)
— each with a per-fragment allowance `--error` for a misread at either site. Positive means the
spread explains the reads better.
"""

import argparse
import math
import sys
from collections import defaultdict

import pysam
from rapidfuzz.distance import Levenshtein


def read_ok(r):
    return not (r.is_unmapped or r.is_duplicate or r.is_qcfail or r.is_secondary
                or r.is_supplementary) and r.mapping_quality >= 20


def neighbours_from(calls_path):
    vf = pysam.VariantFile(calls_path)
    sample = list(vf.header.samples)[0]
    out = defaultdict(list)
    for rec in vf:
        if list(rec.filter.keys()) not in ([], ["PASS"]):
            continue
        if "STR" in rec.info or len(rec.ref) != 1 or not rec.alts or len(rec.alts) != 1 \
                or len(rec.alts[0]) != 1:
            continue
        call = rec.samples[sample]
        gt = call["GT"]
        if gt is None or None in gt or sorted(gt) != [0, 1]:
            continue
        if (call.get("GQ") or 0) < 30:
            continue
        out[rec.chrom].append((rec.pos - 1, rec.ref, rec.alts[0]))
    return out


def allele_window(fa, chrom, start, end, alleles, flank=3, pad=300):
    """The reference window and each allele's expected sequence between the anchors."""
    w0 = max(0, start - pad)
    w1 = end + pad
    ref = fa.fetch(chrom, w0, w1)
    w1 = w0 + len(ref)
    haps = [ref[:start - w0] + a + ref[end - w0:] for a in alleles]
    def common_ends(pair):
        shortest = min(len(h) for h in pair)
        prefix = suffix = shortest
        for i in range(shortest):
            if len({h[i] for h in pair}) > 1:
                prefix = i
                break
        for i in range(shortest):
            if len({h[-1 - i] for h in pair}) > 1:
                suffix = i
                break
        # Prefix and suffix are measured independently, so inside a repeat they overlap; the
        # window then runs from where the suffix starts to where the prefix ends, which is every
        # place the aligner could have put the indel.
        return min(prefix, shortest - suffix), min(suffix, shortest - prefix)

    # Each allele against the reference, so that one allele's difference near the end of a repeat
    # does not hide another's indel that could sit at its start; the window is their union.
    ends = [common_ends((haps[0], h)) for h in haps[1:] if h != haps[0]] or [common_ends(haps)]
    lead = min(e[0] for e in ends)  # reference bases before the window, all haplotypes agree
    tail = min(e[1] for e in ends)  # reference bases after it
    # Widen through any tandem repeat of period 1-6 that touches the window, on both sides.
    for p in range(1, 7):
        while lead - 1 >= 0 and lead - 1 + p < len(ref) and ref[lead - 1] == ref[lead - 1 + p]:
            lead -= 1
        k = len(ref) - tail  # first reference index after the window
        while k < len(ref) and k - p >= 0 and ref[k] == ref[k - p]:
            k += 1
        tail = len(ref) - k
    left = w0 + lead - flank  # first anchor base, reference coordinate
    right = w1 - tail + flank - 1  # last anchor base, reference coordinate
    if left < w0 or right >= w1:
        return None
    expected = [h[lead - flank:len(h) - tail + flank] for h in haps]
    return left, right, expected


def read_allele(read, qpos_of, win, snp_pos, snp_min_bq=13):
    left, right, expected = win
    ql, qr = qpos_of.get(left), qpos_of.get(right)
    if ql is None or qr is None or qr < ql:
        return None
    if snp_pos is not None:
        q = qpos_of.get(snp_pos)
        if q is None or read.query_qualities[q] < snp_min_bq:
            return None
    seg = read.query_sequence[ql:qr + 1]
    d = [Levenshtein.distance(seg, e) for e in expected]
    best = min(d)
    if d.count(best) > 1 or best > 2 + len(seg) // 10:
        return None
    return d.index(best)


def score(v1, r1, v2, r2, e):
    le, l1e = math.log10(e), math.log10(1 - e)
    het1 = v1 * l1e + r1 * le + v2 * le + r2 * l1e
    het2 = v1 * le + r1 * l1e + v2 * l1e + r2 * le
    hom = (v1 + v2) * l1e + (r1 + r2) * le
    v, n = v1 + v2, v1 + v2 + r1 + r2
    if v == 0:
        # No linked variant read: the table says nothing about where the variant's reads lie.
        return 0.0, "none"
    f = min(max(v / n, e), 1 - e)
    spread = v * math.log10(f) + (n - v) * math.log10(1 - f)
    best = max((het1, "cis1"), (het2, "cis2"), (hom, "hom"))
    return spread - best[0], best[1]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--ref", required=True)
    ap.add_argument("--bam", required=True)
    ap.add_argument("--calls", required=True)
    ap.add_argument("--classified", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--max-distance", type=int, default=1000)
    ap.add_argument("--error", type=float, default=0.03)
    args = ap.parse_args()
    fa = pysam.FastaFile(args.ref)
    bam = pysam.AlignmentFile(args.bam, reference_filename=args.ref)
    neigh = neighbours_from(args.calls)
    for v in neigh.values():
        v.sort()
    rows = []
    with open(args.classified) as fh:
        header = fh.readline().rstrip("\n").split("\t")
        for line in fh:
            rows.append(dict(zip(header, line.rstrip("\n").split("\t"))))
    out = open(args.out, "w")
    out.write("\t".join(header + ["n_neighbours", "neighbour_pos", "distance", "frag_var",
                                  "frag_ref", "v1", "r1", "v2", "r2", "best_genotype",
                                  "spread_score"]) + "\n")
    for row in rows:
        chrom, pos, ref = row["chrom"], int(row["pos"]), row["ref"]
        start, end = pos - 1, pos - 1 + len(ref)
        alts = [a for a in row["alts"].split(",") if a]
        gt = [int(x) for x in row["gt"].split("/") if x != "."]
        all_alleles = [ref] + alts
        called = sorted(set(gt) | {0})
        alleles = [all_alleles[i] for i in called]
        is_var = [i != 0 for i in called]
        nb = [n for n in neigh.get(chrom, [])
              if abs(n[0] - start) <= args.max_distance and not (start - 1 <= n[0] <= end)]
        frag_var = frag_ref = 0
        tables = {}
        win = allele_window(fa, chrom, start, end, alleles)
        if win is not None:
            snp_pos = start if row["kind"] == "snp" and len(ref) == 1 else None
            lo = min([win[0]] + [n[0] for n in nb]) - 1
            hi = max([win[1]] + [n[0] for n in nb]) + 1
            at_var = {}
            at_nb = defaultdict(dict)
            for read in bam.fetch(chrom, max(0, lo), hi):
                if not read_ok(read) or read.query_sequence is None:
                    continue
                qpos_of = {r: q for q, r in read.get_aligned_pairs(matches_only=True)}
                name = read.query_name
                if win[0] >= read.reference_start and win[1] < read.reference_end:
                    a = read_allele(read, qpos_of, win, snp_pos)
                    if a is not None:
                        prev = at_var.get(name, a)
                        at_var[name] = a if prev == a else -1
                for npos, nref, nalt in nb:
                    q = qpos_of.get(npos)
                    if q is None or read.query_qualities[q] < 20:
                        continue
                    b = read.query_sequence[q]
                    copy = 1 if b == nref else 2 if b == nalt else None
                    if copy is None:
                        continue
                    prev = at_nb[npos].get(name, copy)
                    at_nb[npos][name] = copy if prev == copy else -1
            for name, a in at_var.items():
                if a < 0:
                    continue
                if is_var[a]:
                    frag_var += 1
                else:
                    frag_ref += 1
            for npos, _, _ in nb:
                t = [0, 0, 0, 0]
                for name, a in at_var.items():
                    c = at_nb[npos].get(name)
                    if a < 0 or c is None or c < 0:
                        continue
                    t[(0 if c == 1 else 2) + (0 if is_var[a] else 1)] += 1
                tables[npos] = t
        if tables:
            npos = max(tables, key=lambda p: (sum(tables[p]), -abs(p - start)))
            v1, r1, v2, r2 = tables[npos]
            s, best = score(v1, r1, v2, r2, args.error)
            extra = [len(nb), npos + 1, npos - start, frag_var, frag_ref, v1, r1, v2, r2, best,
                     f"{s:.2f}"]
        else:
            extra = [len(nb), ".", ".", frag_var, frag_ref, 0, 0, 0, 0, "none", "0.00"]
        out.write("\t".join([row[h] for h in header] + [str(x) for x in extra]) + "\n")
    out.close()
    return 0


if __name__ == "__main__":
    sys.exit(main())
