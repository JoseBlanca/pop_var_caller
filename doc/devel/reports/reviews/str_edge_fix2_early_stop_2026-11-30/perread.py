"""Per-read evidence at the loci where fix 2's ratio was asked, read from the alignments.

    uv run --with pysam python perread.py --ref REF.fa --contigs contigs.tsv --log fix2.log \
        --bam A.bam [--bam B.bam ...] [--margin 3] [--min-confirmed 2] --keep OUT.tsv > report.tsv

Three per-read rules, chosen with --rule (the report's section 4 has the measurements):
`match` the read's alignment runs on past the stretch matching the reference with no indel;
`contra` its bases past the border (soft clips included) differ from a deletion carrier's at two
or more positions; `extent` it reaches past the stretch plus the gap reach (5 + deleted bases),
soft clips included. Reads are counted from the BAM, so the STR-edge rewrites the merge applies
are not replayed (chr10:28,797,709 shows 2 spelling reads here against the merge's 7).

`fix2.log` is the research build's log (src/run/records/fix2_research.rs): one line per asked
(locus, border). For each locus, every read that lays the spelling straight across the locus
(no indel or clip inside it, the locus's bases equal to the spelling) is a *spelling read*. It is
*confirmed* when its alignment carries on, matching the reference with no indel, past the
stretch a deletion carrier would still match (the log's `m`) by at least `--margin` bases, on
every border the spelling could be cut short at. A deletion carrier cannot do that: past the
stretch its bases no longer match the reference shifted by nothing.

Writes, per locus: spelling reads, confirmed, deletion reads in the log; and `--keep`, the list
the research build's `list` mode reads (the loci where some sample has `--min-confirmed`
confirmed reads, and fix 2's ratio also holds over the cohort).
"""

import argparse
import collections

import pysam

M_OPS = (0, 7, 8)  # M, =, X


def read_profile(read, start0, end0):
    """(the read's bases over [start0, end0), its aligned pairs), or None if the read does not
    lay the locus straight (an indel or clip inside it, or it does not cover it)."""
    if read.reference_start > start0 or read.reference_end < end0:
        return None
    pairs = read.get_aligned_pairs(matches_only=False)
    seq = read.query_sequence
    if seq is None:
        return None
    by_ref = {}
    for q, r in pairs:
        if r is not None and start0 <= r < end0:
            if q is None:
                return None
            by_ref[r] = q
    # Consecutive query positions: no insertion inside the locus.
    qs =[by_ref.get(r) for r in range(start0, end0)]
    if any(q is None for q in qs) or any(b - a != 1 for a, b in zip(qs, qs[1:])):
        return None
    return "".join(seq[q] for q in qs), pairs


def run_on(pairs, seq, fa_seq, fa_off, start0, end0, right):
    """Bases past the border the read keeps matching the reference, with no indel."""
    if right:
        idx = [i for i, (q, r) in enumerate(pairs) if r == end0 - 1]
        if not idx:
            return 0
        i = idx[0] + 1
        k = 0
        while i < len(pairs):
            q, r = pairs[i]
            if q is None or r is None or r != end0 + k:
                break
            if seq[q] != fa_seq[r - fa_off]:
                break
            k += 1
            i += 1
        return k
    idx = [i for i, (q, r) in enumerate(pairs) if r == start0]
    if not idx:
        return 0
    i = idx[0] - 1
    k = 0
    while i >= 0:
        q, r = pairs[i]
        if q is None or r is None or r != start0 - 1 - k:
            break
        if seq[q] != fa_seq[r - fa_off]:
            break
        k += 1
        i -= 1
    return k


def query_beyond(read, pairs, start0, end0, right):
    """The read's query bases past the border, soft clips included, nearest first."""
    seq = read.query_sequence
    if right:
        q_last = [q for q, r in pairs if r == end0 - 1][0]
        return seq[q_last + 1:]
    q_first = [q for q, r in pairs if r == start0][0]
    return seq[:q_first][::-1]


def carrier_mismatches(beyond, fa_seq, fa_off, start0, end0, shift, right):
    """Positions where the read's bases past the border differ from a deletion carrier's."""
    n = 0
    for k, b in enumerate(beyond):
        if right:
            r = end0 + shift + k
        else:
            r = start0 - 1 - shift - k
        i = r - fa_off
        if i < 0 or i >= len(fa_seq):
            break
        if b != fa_seq[i]:
            n += 1
    return n


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--ref", required=True)
    ap.add_argument("--contigs", required=True)
    ap.add_argument("--log", required=True)
    ap.add_argument("--bam", action="append", required=True)
    ap.add_argument("--margin", type=int, default=3)
    ap.add_argument("--min-confirmed", type=int, default=2)
    ap.add_argument("--keep")
    ap.add_argument("--rule", choices=["match", "contra", "extent"], default="contra")
    args = ap.parse_args()
    names = dict(line.rstrip("\n").split("\t") for line in open(args.contigs))
    fa = pysam.FastaFile(args.ref)
    loci = collections.OrderedDict()
    for line in open(args.log):
        f = line.rstrip("\n").split("\t")
        key = (f[0], int(f[1]), int(f[2]), f[4], f[5])
        d = loci.setdefault(key, dict(borders={}, s=int(f[7]), dl=int(f[8]), main=int(f[12])))
        d["borders"][f[3]] = int(f[9])
    bams = [pysam.AlignmentFile(b) for b in args.bam]
    keep = []
    print("contig\tstart\tend\tspelling\tdeletion\tborders\tlog_spelling\tlog_deletion\tmain"
          "\tbam_spelling\tconfirmed\tmax_confirmed_one_sample\tsamples_with_confirmed"
          "\tcontradicting\tmax_contradicting_one_sample\textending\tmax_extending_one_sample")
    for (cid, start, end, spelling, deletion), d in loci.items():
        chrom = names[cid]
        start0, end0 = start - 1, end
        fa_off = max(0, start0 - 400)
        fa_seq = fa.fetch(chrom, fa_off, end0 + 400)
        total = 0
        per_sample = []
        per_contra = []
        per_extent = []
        for bam in bams:
            conf = 0
            contra = 0
            extent = 0
            for read in bam.fetch(chrom, start0, end0):
                if read.is_unmapped or read.is_secondary or read.is_supplementary \
                        or read.is_duplicate or read.is_qcfail:
                    continue
                prof = read_profile(read, start0, end0)
                if prof is None or prof[0] != spelling:
                    continue
                total += 1
                pairs = prof[1]
                ok = True
                for border, m in d["borders"].items():
                    k = run_on(pairs, read.query_sequence, fa_seq, fa_off, start0, end0,
                               border == "R")
                    if k < m + args.margin:
                        ok = False
                if ok:
                    conf += 1
                shift = len(spelling) - len(deletion)
                c_ok = True
                e_ok = True
                for border, m in d["borders"].items():
                    beyond = query_beyond(read, pairs, start0, end0, border == "R")
                    if carrier_mismatches(beyond, fa_seq, fa_off, start0, end0, shift,
                                          border == "R") < 2:
                        c_ok = False
                    if len(beyond) < m + 5 + shift:
                        e_ok = False
                contra += c_ok
                extent += e_ok
            per_sample.append(conf)
            per_contra.append(contra)
            per_extent.append(extent)
        confirmed = sum(per_sample)
        best = max(per_sample)
        ratio = d["s"] * 2 >= d["dl"]
        rule = {"match": per_sample, "contra": per_contra, "extent": per_extent}[args.rule]
        decision = max(rule) >= args.min_confirmed and ratio
        if decision:
            for border in d["borders"]:
                keep.append(f"{cid}\t{start}\t{border}")
        print(f"{chrom}\t{start}\t{end}\t{spelling}\t{deletion}\t"
              f"{','.join(f'{b}{m}' for b, m in d['borders'].items())}\t{d['s']}\t{d['dl']}"
              f"\t{d['main']}\t{total}\t{confirmed}\t{best}\t{sum(1 for c in per_sample if c)}"
              f"\t{sum(per_contra)}\t{max(per_contra)}\t{sum(per_extent)}\t{max(per_extent)}")
    if args.keep:
        with open(args.keep, "w") as fh:
            fh.write("\n".join(keep) + ("\n" if keep else ""))


if __name__ == "__main__":
    main()
