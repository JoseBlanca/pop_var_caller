"""The read-bases check: what each read says over a window, and how the aligner wrote it.

**Spanning reads.** A read *spans* a window [start, end) (0-based, half-open) when its
alignment places a read base on the reference base just before the window and on the one just
after it. Its *bases* over the window are the read's bases between those two anchors, insertions
included. Two spanning reads with the same bases carry the same sequence there, whatever their
CIGARs say.

**Observed haplotypes.** In each sample, every bases string carried by at least two of its
spanning reads and at least a tenth of them (so that a misread does not make a haplotype, even
when it recurs in a deep cohort), and every one that meets the same test over all samples pooled.

**Partial reads.** A read that holds one anchor and stops inside the window. Its bases are
everything it read from the anchor onward, soft-clipped bases included (they are bases the
sequencer read; only the aligner chose not to place them). A partial read *belongs* to an
observed haplotype when its bases are a prefix (left anchor) or a suffix (right anchor) of that
haplotype's bases and of no other haplotype observed in its sample, nor of the reference.

**How a read was written.** Each read's alignment over the window is turned into two gapped rows
(reference, read), every indel is moved as far left as it goes past matching bases (GATK's
left-alignment, which pvc's generic path applies), and the result is listed as events
(`1012+TTTT`, `1013A>T`, `1010-AA`). A haplotype's *usual description* is the one most of its
spanning reads have. A read of the haplotype was written **another way** when:

- *spanning*: its description is not the usual one;
- *partial*: it has an event the usual description does not have (a mismatch in place of a gap,
  a gap of another length or kind). An event is matched to a usual one when it is the same kind
  and length and sits anywhere the usual one could slide to along the reference.

A partial read with no such event that lacks a usual event it reaches past (by more than two
bases beyond that event's slide range) is counted apart as **cut short**: the aligner laid it
straight, or clipped it, rather than open the gap. That is the early-stop effect of fix 2's
reports, not two alignments of one sequence, but it is reported because it splits a haplotype's
support the same way.

Reads that are secondary, supplementary, duplicates, unmapped or below mapping quality 20 are left
out, as pvc leaves them out.
"""

from collections import Counter, defaultdict

MIN_MAPQ = 20
END_SAFETY = 2


def left_align(ref_row, read_row):
    """Move every gap as far left as it goes past matching columns (GATK's rule: an indel moves
    only past bases that match both the reference and the read). The first column is an anchor
    and is never moved into. Rows are edited in place."""
    changed = True
    n = len(ref_row)
    while changed:
        changed = False
        for gap_row, other in ((read_row, ref_row), (ref_row, read_row)):
            i = 1
            while i < n:
                if gap_row[i] == "-" and gap_row[i - 1] != "-":
                    j = i
                    while j + 1 < n and gap_row[j + 1] == "-":
                        j += 1
                    if (i - 1 > 0 and ref_row[i - 1] == read_row[i - 1] and other[i - 1] != "-"
                            and other[i - 1] == other[j]):
                        gap_row[i - 1], gap_row[j] = "-", gap_row[i - 1]
                        changed = True
                        i = i - 1 if i > 1 else 1
                        continue
                    i = j + 1
                else:
                    i += 1


class Alignment:
    """A read's alignment over reference [first, last] (both aligned to read bases), as gapped
    rows after left-alignment, with the reference coordinate of every column."""

    def __init__(self, ref_row, read_row, first):
        left_align(ref_row, read_row)
        self.ref_row, self.read_row, self.first = ref_row, read_row, first
        coords, r = [], first - 1
        for c in ref_row:
            if c != "-":
                r += 1
            coords.append(r)  # an insertion column carries the coordinate of the base before it
        self.coords = coords

    def implied(self, x, y):
        """The read bases the alignment puts over reference [x, y): bases aligned to positions in
        the range, and insertions strictly inside it."""
        out = []
        for c, (rr, qq) in enumerate(zip(self.ref_row, self.read_row)):
            r = self.coords[c]
            if rr != "-":
                if x <= r < y and qq != "-":
                    out.append(qq)
            elif x <= r and r + 1 < y:
                out.append(qq)
        return "".join(out)

    def events(self, x, y):
        """Events as (kind, position, bases), 0-based: ('X', pos, read base), ('I', anchor,
        inserted bases), ('D', first deleted, deleted bases); only events inside [x, y), an
        insertion counted when its anchor is in [x - 1, y)."""
        out = []
        n = len(self.ref_row)
        i = 0
        while i < n:
            r, q, pos = self.ref_row[i], self.read_row[i], self.coords[i]
            if r != "-" and q != "-":
                if r != q and r != "N" and x <= pos < y:
                    out.append(("X", pos, q))
                i += 1
            elif r == "-":
                j = i
                while j < n and self.ref_row[j] == "-":
                    j += 1
                if x - 1 <= pos < y:
                    out.append(("I", pos, "".join(self.read_row[i:j])))
                i = j
            else:
                j = i
                while j < n and self.read_row[j] == "-":
                    j += 1
                if x <= pos < y:
                    out.append(("D", pos, "".join(self.ref_row[i:j])))
                i = j
        return out

    def describe(self, x, y):
        """Events inside reference [x, y), 1-based: `123A>G`, `123+TT` (after 123), `123-AA`
        (deleted bases starting at 123)."""
        events = []
        n = len(self.ref_row)
        i = 0
        while i < n:
            r, q, pos = self.ref_row[i], self.read_row[i], self.coords[i]
            if r != "-" and q != "-":
                if r != q and r != "N" and x <= pos < y:
                    events.append(f"{pos + 1}{r}>{q}")
                i += 1
            elif r == "-":
                j = i
                while j < n and self.ref_row[j] == "-":
                    j += 1
                if x - 1 <= pos < y:
                    events.append(f"{pos + 1}+{''.join(self.read_row[i:j])}")
                i = j
            else:
                j = i
                while j < n and self.read_row[j] == "-":
                    j += 1
                if x <= pos < y:
                    events.append(f"{pos + 1}-{''.join(self.ref_row[i:j])}")
                i = j
        return " ".join(events) if events else "ref"


def _rows(read, ref, ref_start, first, last):
    """Gapped rows of the read's alignment over reference [first, last] (inclusive), both ends
    aligned to read bases; `ref` holds the reference from `ref_start`. None if an end is not
    aligned to a read base."""
    pairs = read.get_aligned_pairs()
    seq = read.query_sequence
    qs, qe = read.query_alignment_start, read.query_alignment_end
    i0 = i1 = None
    for i, (q, r) in enumerate(pairs):
        if r == first and q is not None:
            i0 = i
        if r == last and q is not None:
            i1 = i
            break
    if i0 is None or i1 is None:
        return None
    ref_row, read_row = [], []
    for q, r in pairs[i0:i1 + 1]:
        if q is not None and not (qs <= q < qe):
            continue  # a soft clip
        if r is None:
            ref_row.append("-")
        else:
            ref_row.append(ref[r - ref_start].upper())
        read_row.append("-" if q is None else seq[q].upper())
    return ref_row, read_row


class WindowRead:
    __slots__ = ("sample", "name", "cigar", "kind", "bases", "aln", "lo", "hi", "desc")


def window_reads(bam, fasta, chrom, start, end, sample_of=None):
    """Every read that spans the window or holds one of its anchors, as WindowRead objects.

    kind: 'span', 'left' (holds the left anchor, stops inside), 'right' (holds the right anchor,
    starts inside). lo, hi: the reference stretch the comparison may use."""
    margin = 400
    ref_start = max(0, start - margin)
    ref = fasta.fetch(chrom, ref_start, end + margin).upper()
    out = []
    for read in bam.fetch(chrom, max(0, start - 1), end + 1):
        if (read.is_unmapped or read.is_secondary or read.is_supplementary or read.is_duplicate
                or read.mapping_quality < MIN_MAPQ or read.query_sequence is None):
            continue
        rs, re_ = read.reference_start, read.reference_end
        has_left = rs <= start - 1 < re_
        has_right = rs <= end < re_
        seq = read.query_sequence.upper()
        w = WindowRead()
        w.sample = sample_of(read) if sample_of else None
        w.name, w.cigar = read.query_name, read.cigarstring
        if has_left and has_right:
            rows = _rows(read, ref, ref_start, start - 1, end)
            if rows is None:
                continue
            w.kind = "span"
            w.bases = "".join(c for c in rows[1][1:-1] if c != "-")
            w.aln = Alignment(*rows, start - 1)
            w.lo, w.hi = start, end
            w.desc = w.aln.describe(start, end)
        elif has_left:
            rows = _rows(read, ref, ref_start, start - 1, re_ - 1)
            if rows is None:
                continue
            q_anchor = _query_at(read, start - 1)
            if q_anchor is None:
                continue
            w.kind = "left"
            w.bases = seq[q_anchor + 1:]
            w.aln = Alignment(*rows, start - 1)
            w.lo, w.hi = start, re_
            w.desc = None
        elif has_right:
            rows = _rows(read, ref, ref_start, rs, end)
            if rows is None:
                continue
            q_anchor = _query_at(read, end)
            if q_anchor is None:
                continue
            w.kind = "right"
            w.bases = seq[:q_anchor]
            w.aln = Alignment(*rows, rs)
            w.lo, w.hi = rs, end
            w.desc = None
        else:
            continue
        out.append(w)
    return out


def _query_at(read, refpos):
    for q, r in read.get_aligned_pairs():
        if r == refpos:
            return q
    return None


def slide_range(event, ref, ref_start):
    """Where an event may sit on the reference without changing the sequence it spells:
    (leftmost position, rightmost position, rightmost reference base it reaches)."""
    kind, p, seq = event
    at = lambda i: ref[i - ref_start] if 0 <= i - ref_start < len(ref) else "N"
    if kind == "X":
        return p, p, p
    k = len(seq)
    if kind == "D":
        lo = hi = p
        while at(lo - 1) == at(lo - 1 + k) != "N":
            lo -= 1
        while at(hi) == at(hi + k) != "N":
            hi += 1
        return lo, hi, hi + k - 1
    a, ins = p, seq
    while at(a + 1) == ins[0] != "N":
        ins = ins[1:] + at(a + 1)
        a += 1
    hi = a
    a, ins = p, seq
    while at(a) == ins[-1] != "N":
        ins = at(a) + ins[:-1]
        a -= 1
    return a, hi, hi + 1


def _matches(ev, usual_ev, rng):
    if ev[0] != usual_ev[0] or len(ev[2]) != len(usual_ev[2]):
        return False
    if ev[0] == "X":
        return ev[1] == usual_ev[1] and ev[2] == usual_ev[2]
    return rng[0] <= ev[1] <= rng[1]


def judge_partial(read, usual_events, ranges):
    """How a partial read of a haplotype was written, against the haplotype's usual description
    `usual_events` (with their slide ranges).

    The read's *free end* is where it stops inside the window. A usual event is *out of reach*
    when its slide range comes within two bases of the free end: the read cannot be expected to
    show it, and the aligner commonly writes such a read with a mismatch or two at its free end
    instead of the gap. The stretch from the nearest out-of-reach event to the free end is the
    read's *tail*.

    - 'other': the read has an event, outside its tail, that the usual description does not (a
      gap where the usual one has a mismatch, a mismatch in place of a gap, a gap of another
      length);
    - 'cut_short': otherwise, when it lacks a usual event within reach, or has an unmatched event
      in its tail;
    - 'usual': neither."""
    mine = read.aln.events(read.lo, read.hi)
    pairs = list(zip(usual_events, ranges))
    if read.kind == "left":
        reach = [(u, rg) for u, rg in pairs if rg[2] < read.hi - END_SAFETY]
        out_of_reach = [rg for u, rg in pairs if rg[2] >= read.hi - END_SAFETY]
        tail_from = min([rg[0] for rg in out_of_reach] + [read.hi - END_SAFETY])
        in_tail = lambda ev: ev[1] >= tail_from - 1
    else:
        reach = [(u, rg) for u, rg in pairs if rg[0] >= read.lo + END_SAFETY]
        out_of_reach = [rg for u, rg in pairs if rg[0] < read.lo + END_SAFETY]
        tail_to = max([rg[2] for rg in out_of_reach] + [read.lo + END_SAFETY])
        in_tail = lambda ev: ev[1] <= tail_to + 1
    extra = [e for e in mine if not any(_matches(e, u, rg) for u, rg in pairs)]
    missing = [u for u, rg in reach if not any(_matches(e, u, rg) for e in mine)]
    if any(not in_tail(e) for e in extra):
        return "other"
    if missing or extra:
        return "cut_short"
    return "usual"


MIN_SHARE = 0.1


def analyse(reads, refseq, ref_flank, ref_flank_start, min_reads=2):
    """Per observed haplotype: how its reads were written.

    A haplotype is *observed* in a sample when at least `min_reads` of the sample's spanning reads,
    and at least a tenth of them, carry its bases, or the same holds over all samples' reads
    pooled (which lets a shallow cohort's haplotypes be seen); the share keeps a misread that
    recurs in a deep cohort from passing as a haplotype. A partial read is assigned among its own
    sample's observed haplotypes and the reference. The usual description of a haplotype is the
    commonest over all samples.

    `refseq` is the window's reference; `ref_flank` the reference around it, starting at
    `ref_flank_start` (for the slide ranges). Returns {bases: dict(usual=description,
    span_usual=n, span_other=Counter(desc), partial_usual=n, cut_short=n, partial_other=n,
    samples=Counter, other_samples=Counter, partial_other_desc=Counter, is_reference=bool)}."""
    by_sample = defaultdict(list)
    for r in reads:
        by_sample[r.sample].append(r)
    def common(rs):
        counts = Counter(r.bases for r in rs if r.kind == "span")
        total = sum(counts.values())
        return {b for b, k in counts.items() if k >= min_reads and k >= MIN_SHARE * total}

    pooled = common(reads)
    observed = {smp: common(rs) | pooled for smp, rs in by_sample.items()}
    haps = set().union(*observed.values()) if observed else set()
    out = {}
    usual_events = {}
    for b in haps:
        descs = Counter(r.desc for r in reads if r.kind == "span" and r.bases == b)
        usual = descs.most_common(1)[0][0]
        first = next(r for r in reads if r.kind == "span" and r.bases == b and r.desc == usual)
        evs = first.aln.events(first.lo, first.hi)
        usual_events[b] = (evs, [slide_range(e, ref_flank, ref_flank_start) for e in evs])
        out[b] = dict(usual=usual, span_usual=0, span_other=Counter(),
                      partial_usual=0, cut_short=0, partial_other=0, samples=Counter(),
                      other_samples=Counter(), partial_other_desc=Counter(),
                      is_reference=(b == refseq))
    for smp, rs in by_sample.items():
        mine = observed[smp]
        for r in rs:
            if r.kind == "span":
                if r.bases in mine:
                    o = out[r.bases]
                    o["samples"][smp] += 1
                    if r.desc == o["usual"]:
                        o["span_usual"] += 1
                    else:
                        o["span_other"][r.desc] += 1
                        o["other_samples"][smp] += 1
                continue
            if r.hi - r.lo < 1:
                continue
            # The reference is always a candidate, observed or not, so that a read that stops
            # before anything tells a haplotype from the reference is left unassigned.
            candidates = mine | {refseq}
            if r.kind == "left":
                owners = [b for b in candidates if b.startswith(r.bases) or r.bases.startswith(b)]
            else:
                owners = [b for b in candidates if b.endswith(r.bases) or r.bases.endswith(b)]
            if len(owners) != 1 or owners[0] not in mine:
                continue
            b = owners[0]
            o = out[b]
            o["samples"][smp] += 1
            verdict = judge_partial(r, *usual_events[b])
            if verdict == "other":
                o["other_samples"][smp] += 1
                o["partial_other_desc"][r.aln.describe(r.lo, r.hi)] += 1
            o[{"usual": "partial_usual", "cut_short": "cut_short",
               "other": "partial_other"}[verdict]] += 1
    return out
