"""Atomised per-tract score: each tract judged by its repeat-length change and its flank changes, apart.

    uv run --with pysam python atomised_tract_score.py --ref REF.fa --truth TRUTH.vcf.gz \
        --tracts tracts.bed --truth-errors truth_errors.tsv --vcf CALLS.vcf.gz \
        --out-tracts PER_TRACT.tsv > SUMMARY.tsv

**Why.** The suite's tract scorer (`benchmarks/lib/tract_qual_experiment.py`) reads a tract's bases
out of each side's rebuilt haplotypes. When one record carries a flank SNP and the tract's length
change together, where the tract ends inside that record's allele is a guess, so one way of writing
a haplotype can score right and another, with the same DNA, wrong. This scorer removes the record
boundary from the question.

**How.** For each tract of the suite's list with a PASS truth record within 10 bases (the same
tracts the suite scorer counts; a tract overlapping a flagged truth error is counted apart):

1. A window: the tract and 15 bases a side, widened until no truth or call record crosses its edge.
2. Each side's haplotype pairs over the window, rebuilt from its records (truth: PASS only, phased
   where every record is phased; calls: every record, phased within a phase set, every other
   record either way — as the catalogue's `score.py` does).
3. **Each haplotype is atomised against the reference window**: the bases that differ are aligned
   (affine gaps), and the result is cut into primitive changes — one substitution per base, one
   insertion or deletion per gap run. Each indel's slide range (every position it can be written at
   with the same haplotype) is computed; **an indel whose slide range touches the tract is the
   tract's**, as is a substitution inside it; every other change within 10 bases of the tract is
   a flank change.
4. Per haplotype: the tract's length change (the sum of its indels' lengths), the tract's changes,
   and the flank changes.

Verdicts per tract (each takes any assignment the call's phase allows):

- `length_right`: the two tract length changes equal the truth's;
- `tract_right`: the tract's changes equal the truth's (length and any substitution inside);
- `flank_right`: the flank changes within 10 bases equal the truth's;
- `all_right`: both, on one assignment — the haplotypes over the tract and 10 bases a side.

Two haplotypes that are the same DNA give the same changes, however their records were written.
"""

import argparse
import bisect
import itertools
import sys
from collections import Counter, defaultdict

import pysam

FLANK = 15
REACH = 10
MAX_WIDEN = 2000
MAX_GROUPS = 10


def period_class(p):
    return "homopolymer" if p == 1 else "period2plus"


def load(path, pass_only):
    vf = pysam.VariantFile(path)
    sample = list(vf.header.samples)[0]
    by = defaultdict(list)
    for rec in vf:
        if pass_only and "PASS" not in rec.filter.keys():
            continue
        smp = rec.samples[sample]
        gt = smp.get("GT")
        ps = smp.get("PS") if "PS" in rec.format else None
        alleles = [rec.ref.upper()] + [a.upper() for a in (rec.alts or [])]
        by[rec.chrom].append((rec.pos - 1, rec.pos - 1 + len(rec.ref), alleles, gt, bool(smp.phased), ps,
                              f"{rec.pos}:{rec.ref}>{','.join(rec.alts or [])}:"
                              + ("|" if smp.phased else "/").join("." if a is None else str(a) for a in (gt or ()))))
    out = {}
    for c, v in by.items():
        v.sort(key=lambda r: r[0])
        longest = max(r[1] - r[0] for r in v)
        out[c] = (v, [r[0] for r in v], longest)
    return out


def overlapping(index, chrom, s, e):
    if chrom not in index:
        return []
    v, starts, longest = index[chrom]
    i = bisect.bisect_left(starts, s - longest)
    j = bisect.bisect_left(starts, e + 1)
    return [r for r in v[i:j] if r[1] > s and r[0] < e]


def pairs_of(recs, s, refseq, truth_side):
    """Every (hap1, hap2) the records allow over the window starting at s; None if all no-call."""
    entries = []
    any_called = False
    all_phased = all(r[4] for r in recs)
    for r in recs:
        gt = r[3]
        if gt is None or len(gt) == 0:
            continue
        if any(a is not None for a in gt):
            any_called = True
        gt = tuple(gt) if len(gt) == 2 else (gt[0], gt[0])
        alleles = tuple("N" if a is None else r[2][a] for a in gt)
        if all(a == r[2][0] for a in alleles):
            continue
        if truth_side and all_phased:
            group = "phased"
        elif r[4] and r[5] is not None:
            group = ("ps", r[5])
        else:
            group = ("rec", r[0], r[6])
        entries.append((r, alleles, group))
    if recs and not any_called:
        return None
    groups = list(dict.fromkeys(g for _, _, g in entries))[:MAX_GROUPS]
    entries = [x for x in entries if x[2] in groups]
    pairs = set()
    for flips in itertools.product((False, True), repeat=max(0, len(groups) - 1)):
        flip = {g: (False if i == 0 else flips[i - 1]) for i, g in enumerate(groups)}
        haps = []
        for h in range(2):
            seq, pos, ok = [], s, True
            for r, alleles, g in entries:
                a = alleles[1 - h] if flip[g] else alleles[h]
                if a == r[2][0]:
                    continue
                if r[0] < pos:
                    ok = False
                    break
                seq.append(refseq[pos - s:r[0] - s])
                seq.append(a)
                pos = r[1]
            if not ok:
                break
            seq.append(refseq[pos - s:])
            haps.append("".join(seq))
        if len(haps) == 2:
            pairs.add(tuple(haps))
    return pairs


def align(a, b):
    """Columns (ref base or '-', hap base or '-') of a global affine-gap alignment of a to b.
    Costs: mismatch 3, gap open 4 + 1 a base. Ties: match/mismatch, then deletion, then insertion."""
    n, m = len(a), len(b)
    INF = 10 ** 9
    GO, GE, MM = 4, 1, 3
    M = [[INF] * (m + 1) for _ in range(n + 1)]
    D = [[INF] * (m + 1) for _ in range(n + 1)]  # gap in b (ref base deleted)
    I = [[INF] * (m + 1) for _ in range(n + 1)]  # gap in a (hap base inserted)
    M[0][0] = 0
    for i in range(1, n + 1):
        D[i][0] = GO + GE * i
    for j in range(1, m + 1):
        I[0][j] = GO + GE * j
    for i in range(1, n + 1):
        ai = a[i - 1]
        Mi, Mp, Di, Dp, Ii = M[i], M[i - 1], D[i], D[i - 1], I[i]
        for j in range(1, m + 1):
            c = 0 if ai == b[j - 1] else MM
            Mi[j] = min(Mp[j - 1], Dp[j - 1], I[i - 1][j - 1]) + c
            Di[j] = min(Mp[j] + GO + GE, Dp[j] + GE, I[i - 1][j] + GO + GE)
            Ii[j] = min(Mi[j - 1] + GO + GE, Ii[j - 1] + GE, Di[j - 1] + GO + GE)
    cols = []
    i, j = n, m
    best = min(M[n][m], D[n][m], I[n][m])
    state = "M" if M[n][m] == best else "D" if D[n][m] == best else "I"
    while i > 0 or j > 0:
        if state == "M":
            c = 0 if a[i - 1] == b[j - 1] else MM
            v = M[i][j] - c
            cols.append((a[i - 1], b[j - 1]))
            i, j = i - 1, j - 1
            state = "M" if M[i][j] == v else "D" if D[i][j] == v else "I"
        elif state == "D":
            v = D[i][j]
            cols.append((a[i - 1], "-"))
            i -= 1
            state = "M" if M[i][j] + GO + GE == v else "D" if D[i][j] + GE == v else "I"
        else:
            v = I[i][j]
            cols.append(("-", b[j - 1]))
            j -= 1
            state = "M" if M[i][j] + GO + GE == v else "I" if I[i][j] + GE == v else "D"
    cols.reverse()
    return cols


_ATOM_CACHE = {}


def atomise(ref, hap):
    """Primitive changes of hap against ref: ('S', pos, alt), ('D', pos, k, lo, hi),
    ('I', pos, seq, lo, hi); pos in ref coordinates of the window, lo/hi the slide range."""
    key = (ref, hap)
    if key in _ATOM_CACHE:
        return _ATOM_CACHE[key]
    p = 0
    while p < len(ref) and p < len(hap) and ref[p] == hap[p]:
        p += 1
    q = 0
    while q < len(ref) - p and q < len(hap) - p and ref[-1 - q] == hap[-1 - q]:
        q += 1
    core_r, core_h = ref[p:len(ref) - q], hap[p:len(hap) - q]
    events = []
    if core_r or core_h:
        cols = align(core_r, core_h)
        rpos = p
        k = 0
        while k < len(cols):
            a, b = cols[k]
            if a != "-" and b != "-":
                if a != b:
                    events.append(("S", rpos, b))
                rpos += 1
                k += 1
            elif b == "-":
                start = rpos
                while k < len(cols) and cols[k][1] == "-":
                    rpos += 1
                    k += 1
                events.append(("D", start, rpos - start))
            else:
                seq = []
                while k < len(cols) and cols[k][0] == "-":
                    seq.append(cols[k][1])
                    k += 1
                events.append(("I", rpos, "".join(seq)))
    out = []
    for e in events:
        if e[0] == "S":
            out.append(e)
        elif e[0] == "D":
            _, s, k = e
            lo = s
            while lo > 0 and ref[lo - 1] == ref[lo + k - 1]:
                lo -= 1
            hi = s
            while hi + k < len(ref) and ref[hi] == ref[hi + k]:
                hi += 1
            out.append(("D", lo, k, ref[lo:lo + k], lo, hi + k))
        else:
            _, s, seq = e
            lo, sl = s, seq
            while lo > 0 and ref[lo - 1] == sl[-1]:
                sl = sl[-1] + sl[:-1]
                lo -= 1
            hi, sh = s, seq
            while hi < len(ref) and ref[hi] == sh[0]:
                sh = sh[1:] + sh[0]
                hi += 1
            out.append(("I", lo, len(seq), sl, lo, hi))
    _ATOM_CACHE[key] = out
    return out


def summary(ref, hap, ts, te):
    """(tract length change, tract changes, flank changes) of one haplotype; ts/te the tract's
    window-relative half-open span. Positions in the output are genome-independent window offsets."""
    if hap == ref:
        return (0, (), ())
    tl, tract, flank = 0, [], []
    for e in atomise(ref, hap):
        if e[0] == "S":
            if ts <= e[1] < te:
                tract.append(e)
            elif ts - REACH <= e[1] < te + REACH:
                flank.append(e)
            continue
        kind, lo, k, seq, slo, shi = e
        if kind == "D":
            touches = slo < te and shi > ts
            near = slo < te + REACH and shi > ts - REACH
        else:
            touches = slo <= te and shi >= ts
            near = slo <= te + REACH and shi >= ts - REACH
        if touches:
            tl += k if kind == "I" else -k
            tract.append(e[:4])
        elif near:
            flank.append(e[:4])
    return (tl, tuple(tract), tuple(flank))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--ref", required=True)
    ap.add_argument("--truth", required=True)
    ap.add_argument("--tracts", required=True)
    ap.add_argument("--truth-errors")
    ap.add_argument("--vcf", required=True)
    ap.add_argument("--out-tracts")
    ap.add_argument("--label", default="")
    ap.add_argument("--regions", help="benchmark regions; each tract row says whether its window lies inside one")
    ap.add_argument("--limit", type=int, default=0, help="score only the first N tracts (testing)")
    args = ap.parse_args()
    fa = pysam.FastaFile(args.ref)
    truth = load(args.truth, True)
    calls = load(args.vcf, False)
    errors = []
    if args.truth_errors:
        for line in open(args.truth_errors):
            if line.startswith("#") or not line.strip():
                continue
            f = line.split("\t")
            errors.append((f[0], int(f[1]), int(f[2])))
    tracts = []
    for line in open(args.tracts):
        c, s, e, p = line.rstrip("\n").split("\t")[:4]
        tracts.append((c, int(s), int(e), int(p)))
    regions = defaultdict(list)
    if args.regions:
        for line in open(args.regions):
            rc, rs0, re0 = line.split("\t")[:3]
            regions[rc].append((int(rs0), int(re0)))
        for v in regions.values():
            v.sort()

    def inside(c, s, e):
        v = regions.get(c, [])
        i = bisect.bisect_right(v, (s, float("inf"))) - 1
        return i >= 0 and v[i][0] <= s and e <= v[i][1]

    if args.limit:
        tracts = tracts[:args.limit]
    tot = defaultdict(Counter)
    out = open(args.out_tracts, "w") if args.out_tracts else None
    if out:
        out.write("contig\tstart\tend\tclass\tverdict\tlength_right\ttract_right\tflank_right\tall_right\t"
                  "window_start\twindow_end\tinside_region\ttruth_haps\tcall_haps\ttruth_records\tcall_records\n")
    for c, ts, te, p in tracts:
        near = overlapping(truth, c, ts - REACH, te + REACH)
        if not near:
            continue
        if any(r[3] is None or any(a is None for a in r[3]) for r in near):
            continue
        cls = period_class(p)
        if any(ec == c and ts + 1 <= el and te >= ef for ec, ef, el in errors):
            cls = "flagged_truth_error"
        t = tot[cls]
        t["tracts"] += 1
        s, e = ts - FLANK, te + FLANK
        for _ in range(50):
            recs = overlapping(truth, c, s, e) + overlapping(calls, c, s, e)
            ns = min([s] + [r[0] for r in recs])
            ne = max([e] + [r[1] for r in recs])
            if (ns, ne) == (s, e) or ne - ns > MAX_WIDEN:
                break
            s, e = ns, ne
        ref = fa.fetch(c, s, e).upper()
        trecs, crecs = overlapping(truth, c, s, e), overlapping(calls, c, s, e)
        tp = pairs_of(trecs, s, ref, True)
        cp = pairs_of(crecs, s, ref, False) if crecs else {(ref, ref)}
        rs, re_ = ts - s, te - s
        verdict = "scored"
        lr = tr = fr = ar = False
        if not tp:
            verdict = "truth_unbuildable"
        elif cp is None:
            verdict = "no_call"
        elif not cp:
            verdict = "call_overlap"
        else:
            tsum = [tuple(sorted(summary(ref, h, rs, re_) for h in pr)) for pr in tp]
            csum = [tuple(sorted(summary(ref, h, rs, re_) for h in pr)) for pr in cp]
            tl = {tuple(sorted(x[0] for x in pr)) for pr in tsum}
            tt = {tuple(sorted(x[:2] for x in pr)) for pr in tsum}
            tf = {tuple(sorted(x[2] for x in pr)) for pr in tsum}
            ta = set(tsum)
            lr = any(tuple(sorted(x[0] for x in pr)) in tl for pr in csum)
            tr = any(tuple(sorted(x[:2] for x in pr)) in tt for pr in csum)
            fr = any(tuple(sorted(x[2] for x in pr)) in tf for pr in csum)
            ar = any(pr in ta for pr in csum)
        t[verdict] += 1
        if args.regions and inside(c, s, e):
            t["inside"] += 1
            t["inside_all_right"] += ar
            t["inside_length_right"] += lr
        t["length_right"] += lr
        t["tract_right"] += tr
        t["flank_right"] += fr
        t["all_right"] += ar
        if out:
            th = ";".join("/".join(x) for x in sorted(tp or []))
            ch = ";".join("/".join(x) for x in sorted(cp or [])) if cp else "-"
            out.write(f"{c}\t{ts}\t{te}\t{cls}\t{verdict}\t{int(lr)}\t{int(tr)}\t{int(fr)}\t{int(ar)}\t"
                      f"{s}\t{e}\t{int(inside(c, s, e))}\t{th}\t{ch[:2000]}\t{' '.join(r[6] for r in trecs)}\t"
                      f"{' '.join(r[6] for r in crecs) or '-'}\n")
    print("label\tclass\ttracts\tlength_right\ttract_right\tflank_right\tall_right\tno_call\tcall_overlap\ttruth_unbuildable\twindow_inside_region\tinside_length_right\tinside_all_right")
    for cls in sorted(tot):
        t = tot[cls]
        print(f"{args.label}\t{cls}\t{t['tracts']}\t{t['length_right']}\t{t['tract_right']}\t{t['flank_right']}\t"
              f"{t['all_right']}\t{t['no_call']}\t{t['call_overlap']}\t{t['truth_unbuildable']}\t{t['inside']}\t{t['inside_length_right']}\t{t['inside_all_right']}")


if __name__ == "__main__":
    sys.exit(main())
