"""Flank variants one call set has and the other lacks, inside fix A's STR windows.

    uv run --with pysam python flank_sites.py --ref REF.fa --windows windows.tsv \
        --main MAIN.vcf.gz --a A.vcf.gz [--truth TRUTH.vcf.gz --truth-bed REGIONS.bed] \
        --out sites.tsv

`windows.tsv` (from `windows.py`): contig, window start, window end, repeat start, repeat end,
0-based half-open. The window is the repeat plus fix A's flank bases (up to 6 a side).

Per window and sample, every record of either call set (and of the truth) overlapping the window is
gathered and the stretch widened until no record crosses its ends. Each set's haplotypes over the
stretch are rebuilt (an unphased genotype offers every assignment of its alleles). A haplotype's
**left signature** is its first `repeat start - stretch start` bases, its **right signature** its
last `stretch end - repeat end` bases: the bases before and after the repeat, read from the window's
outer edges. Two call sets that spell the same flank change in different records — a SNP record
beside an STR record, or one STR record holding both — give the same signature, and a repeat
length change that an aligner could slide into the flank leaves the signature equal to the
reference's. A non-reference signature one set holds and the other does not is a flank variant
one calls and the other does not.

Output: one line per (window, sample, side, signature) present in exactly one set.
"""

import argparse
import bisect
import itertools

import pysam


def load(path, keep=None):
    """Records per sample: {sample: [record dict]} for every non-hom-ref called genotype;
    `keep(contig, start, end)` skips records it rejects (reach of the windows)."""
    vf = pysam.VariantFile(path)
    samples = list(vf.header.samples)
    out = {s: [] for s in samples}
    for rec in vf:
        if keep is not None and not keep(rec.chrom, rec.pos - 1, rec.pos - 1 + len(rec.ref)):
            continue
        alleles_all = [rec.ref] + list(rec.alts or [])
        for s in samples:
            smp = rec.samples[s]
            gt = smp.get("GT")
            if gt is None or all(a is None for a in gt):
                continue
            alleles = tuple(None if a is None else alleles_all[a] for a in gt)
            if None not in alleles and all(a == rec.ref for a in alleles):
                continue
            out[s].append(dict(chrom=rec.chrom, start=rec.pos - 1, end=rec.pos - 1 + len(rec.ref),
                               ref=rec.ref, alleles=alleles, phased=smp.phased,
                               text=f"{rec.chrom}:{rec.pos}:{rec.ref}>{'/'.join(a or '.' for a in alleles)}"))
    return samples, out


class Index:
    def __init__(self, recs):
        self.by_chrom = {}
        for r in recs:
            self.by_chrom.setdefault(r["chrom"], []).append(r)
        for v in self.by_chrom.values():
            v.sort(key=lambda r: r["start"])
        self.starts = {c: [r["start"] for r in v] for c, v in self.by_chrom.items()}
        self.maxlen = {c: max(r["end"] - r["start"] for r in v) for c, v in self.by_chrom.items()}

    def overlapping(self, chrom, s, e):
        v = self.by_chrom.get(chrom, [])
        if not v:
            return []
        lo = bisect.bisect_left(self.starts[chrom], s - self.maxlen[chrom] - 1)
        out = []
        for r in v[lo:]:
            if r["start"] >= e:
                break
            if r["end"] > s or (r["start"] == s and r["end"] == s):
                out.append(r)
        return out


def haplotypes(recs, s, e, refseq, max_records=10):
    """Every haplotype sequence over [s, e) any assignment of the records allows; None if a
    record holds a missing allele or the records conflict in every assignment."""
    recs = sorted(recs, key=lambda r: r["start"])[:max_records]
    choices = []
    for i, r in enumerate(recs):
        a = r["alleles"] if len(r["alleles"]) == 2 else (r["alleles"][0], r["alleles"][0])
        if r["phased"] or a[0] == a[1] or i == 0:
            choices.append([a])
        else:
            choices.append([a, (a[1], a[0])])
    haps = set()
    for combo in itertools.product(*choices):
        pair = []
        ok = True
        for h in range(2):
            seq, pos = [], s
            for r, a in zip(recs, combo):
                allele = a[h]
                if allele is None:
                    allele = "?"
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
            pair.append("".join(seq))
        if ok:
            haps.update(pair)
    return haps


def signatures(haps, lf, rf):
    left, right = set(), set()
    for h in haps:
        if "?" in h or len(h) < lf + rf:
            continue
        if lf:
            left.add(h[:lf])
        if rf:
            right.add(h[len(h) - rf:])
    return left, right


def event_class(sig, side, refseq, lf, rf):
    """What change turns the reference's flank into `sig`: `snp`, `junction` (one base changed, the one beside the repeat: a SNP or an insertion), `subs<n>` (n substitutions),
    `del<d>`/`ins<d>` (one indel of d bases, d <= 2, nothing else), or `other`. A signature has
    the flank's length, so an indel shows as a shift; it is matched against the reference
    stretch read from the window's outer edge (left side) or from its end (right side)."""
    ref = refseq if side == "left" else refseq[::-1]
    sg = sig if side == "left" else sig[::-1]
    n = len(sg)
    d = sum(1 for x, y in zip(sg, ref[:n]) if x != y)
    if d == 1:
        k = next(i for i, (x, y) in enumerate(zip(sg, ref[:n])) if x != y)
        # The base beside the repeat: a substitution there and a 1-base insertion before it
        # leave the same flank bases, so the signature cannot tell them apart.
        if k == n - 1:
            return "junction"
        return "snp"
    for k in range(n):
        for L in (1, 2):
            if (ref[:k] + ref[k + L:])[:n] == sg:
                return f"del{L}"
            if sg[:k] == ref[:k] and k + L <= n and sg[k + L:] == ref[k:n - L]:
                return f"ins{L}"
    return f"subs{d}"


def load_bed(path):
    bed = {}
    for line in open(path):
        f = line.split()
        if len(f) < 3 or f[0].startswith(("#", "track")):
            continue
        bed.setdefault(f[0], []).append((int(f[1]), int(f[2])))
    for v in bed.values():
        v.sort()
    return bed


def inside(bed, c, s, e):
    v = bed.get(c, [])
    i = bisect.bisect_right(v, (s, float("inf"))) - 1
    while i >= 0 and v[i][0] <= s:
        if v[i][1] >= e:
            return True
        i -= 1
    return False


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--ref", required=True)
    ap.add_argument("--windows", required=True)
    ap.add_argument("--main", required=True)
    ap.add_argument("--a", required=True)
    ap.add_argument("--truth")
    ap.add_argument("--truth-bed")
    ap.add_argument("--out", required=True)
    args = ap.parse_args()
    fa = pysam.FastaFile(args.ref)
    # Records far from every window cannot enter a stretch; 1,000 bases is past any record's
    # reach here (records are bounded by the 100-base repeat cap plus their flanks).
    near = {}
    for line in open(args.windows):
        c, ws, we = line.split()[:3]
        near.setdefault(c, []).append((int(ws) - 1000, int(we) + 1000))
    for v in near.values():
        v.sort()
    starts = {c: [x[0] for x in v] for c, v in near.items()}

    def keep(c, s, e):
        v = near.get(c)
        if not v:
            return False
        i = bisect.bisect_right(starts[c], e) - 1
        return i >= 0 and any(v[j][1] > s for j in range(max(0, i - 3), i + 1))

    samples, main_recs = load(args.main, keep)
    a_samples, a_recs = load(args.a, keep)
    assert samples == a_samples, (samples[:3], a_samples[:3])
    im = {s: Index(main_recs[s]) for s in samples}
    ia = {s: Index(a_recs[s]) for s in samples}
    itr = None
    if args.truth:
        _, tr = load(args.truth, keep)
        itr = Index(next(iter(tr.values())))
        bed = load_bed(args.truth_bed)
    out = open(args.out, "w")
    out.write("contig\twin_start\twin_end\trep_start\trep_end\tsample\tside\twho\tclass\tsig\tref_sig"
              "\tstretch_start\tstretch_end\ttruth\tmain_records\ta_records\ttruth_records\n")
    nwin = 0
    for line in open(args.windows):
        c, ws, we, rs, re_ = line.split()[:5]
        ws, we, rs, re_ = int(ws), int(we), int(rs), int(re_)
        if rs == ws and we == re_:
            continue
        nwin += 1
        for smp in samples:
            sets = [im[smp], ia[smp]] + ([itr] if itr else [])
            s, e = ws, we
            if not im[smp].overlapping(c, s, e) and not ia[smp].overlapping(c, s, e):
                continue
            while True:
                ns, ne = s, e
                for idx in sets:
                    for o in idx.overlapping(c, s, e):
                        ns, ne = min(ns, o["start"]), max(ne, o["end"])
                if (ns, ne) == (s, e):
                    break
                s, e = ns, ne
            refseq = fa.fetch(c, s, e).upper()
            lf = rs - s if rs > ws else 0
            rf = e - re_ if we > re_ else 0
            refl, refr = refseq[:lf], refseq[len(refseq) - rf:] if rf else ""
            recs_m = im[smp].overlapping(c, s, e)
            recs_a = ia[smp].overlapping(c, s, e)
            ml, mr = signatures(haplotypes(recs_m, s, e, refseq), lf, rf)
            al, ar = signatures(haplotypes(recs_a, s, e, refseq), lf, rf)
            tl = tr_ = None
            recs_t = []
            if itr is not None:
                if inside(bed, c, s, e):
                    recs_t = itr.overlapping(c, s, e)
                    tl, tr_ = signatures(haplotypes(recs_t, s, e, refseq), lf, rf)
            for side, msig, asig, tsig, refsig in (("left", ml, al, tl, refl), ("right", mr, ar, tr_, refr)):
                if (side == "left" and not lf) or (side == "right" and not rf):
                    continue
                for who, have, lack in (("main_only", msig, asig), ("a_only", asig, msig)):
                    for sig in sorted(have - lack - {refsig}):
                        truth = "." if tsig is None else ("true" if sig in tsig else "false")
                        txt = lambda rr: ";".join(r["text"] for r in rr) or "-"
                        out.write(f"{c}\t{ws}\t{we}\t{rs}\t{re_}\t{smp}\t{side}\t{who}\t"
                                  f"{event_class(sig, side, refseq, lf, rf)}\t{sig}\t{refsig}\t{s}\t{e}\t{truth}\t"
                                  f"{txt(recs_m)}\t{txt(recs_a)}\t{txt(recs_t)}\n")
    print(f"windows\t{nwin}")


if __name__ == "__main__":
    main()
