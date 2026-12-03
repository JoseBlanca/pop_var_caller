"""record_form.py <form> <in.vcf.gz> <out.vcf>: rewrite pvc's STR window records in one output form.

Input: a VCF from the cq-str-record-form build, whose STR window records carry REPSTART, REPEND and
REPSEQ (the repeat proper inside the window and each allele's repeat part).

Forms:
  joint  fix A as on main: the window record unchanged, the three annotation fields removed.
  annot  the window record unchanged, the annotation fields kept (joint record plus repeat-only
         alleles in INFO).
  trim   the window record with the bases every allele shares at its two ends removed, keeping one
         base where an allele would be left empty (the usual VCF trimming); annotation removed.
  split  each window record written as a repeat record starting at the repeat (REF = the repeat's
         reference bases, alleles = the distinct repeat parts) plus one record per flank column
         where some allele differs from the reference; genotypes, PL, GP, AD, QUAL derived from the
         joint record; pieces phased together (GT a|b, PS = POS of the first piece heterozygous in
         that sample) wherever a sample is heterozygous in two pieces or more. A record whose
         alleles do not all cut cleanly (an indel in a flank) is written trimmed instead.
  splitall as split, and an unclean record is split by aligning each allele to the window's
         reference (flank indels become records of their own).

Statistics go to stderr.
"""
import gzip
import math
import sys
from collections import Counter
from itertools import combinations_with_replacement

ANNOT = ("REPSTART", "REPEND", "REPSEQ")
ANCHOR = False  # splitanchor: a repeat record whose alleles differ in length starts on the base before
stats = Counter()


def gt_index(a, b):
    # VCF genotype order for diploid: (j, k) with j <= k -> k*(k+1)/2 + j
    j, k = min(a, b), max(a, b)
    return k * (k + 1) // 2 + j


def genotypes(n):
    return [(j, k) for k in range(n) for j in range(k + 1)]


def parse_info(text):
    out = []
    for item in text.split(";"):
        if "=" in item:
            k, v = item.split("=", 1)
            out.append([k, v])
        else:
            out.append([item, None])
    return out


def info_text(items):
    return ";".join(k if v is None else f"{k}={v}" for k, v in items) or "."


def info_get(items, key):
    for k, v in items:
        if k == key:
            return v
    return None


def strip_annot(items):
    return [[k, v] for k, v in items if k not in ANNOT]


def phred(p):
    return float("inf") if p <= 0 else -10 * math.log10(p)


class Rec:
    def __init__(self, line):
        f = line.rstrip("\n").split("\t")
        self.chrom, self.pos = f[0], int(f[1])
        self.id, self.ref = f[2], f[3]
        self.alts = [] if f[4] == "." else f[4].split(",")
        self.qual, self.filter = f[5], f[6]
        self.info = parse_info(f[7])
        self.fmt = f[8].split(":") if len(f) > 8 else []
        self.samples = [s.split(":") for s in f[9:]]

    def line(self):
        cols = [self.chrom, str(self.pos), self.id, self.ref, ",".join(self.alts) or ".", self.qual,
                self.filter, info_text(self.info)]
        if self.fmt:
            cols.append(":".join(self.fmt))
            for s in self.samples:
                cols.append(":".join(s))
        return "\t".join(cols)

    def field(self, s, key):
        if key in self.fmt:
            i = self.fmt.index(key)
            return s[i] if i < len(s) else "."
        return "."


def trim(rec):
    alleles = [rec.ref] + rec.alts
    pos = rec.pos
    while all(len(a) > 1 for a in alleles) and len({a[-1] for a in alleles}) == 1:
        alleles = [a[:-1] for a in alleles]
    while all(len(a) > 1 for a in alleles) and len({a[0] for a in alleles}) == 1:
        alleles = [a[1:] for a in alleles]
        pos += 1
    if pos != rec.pos or alleles[0] != rec.ref:
        stats["trim_changed"] += 1
    rec.pos, rec.ref, rec.alts = pos, alleles[0], alleles[1:]
    rec.info = strip_annot(rec.info)
    return [rec]


def align(ref, alt):
    """Global alignment, unit mismatch 1, gap open 2 + 1 a base, gaps placed leftmost on ties.
    Returns a list of (ref_index, ref_bases, alt_bases) edits in reference coordinates
    (ref_bases empty = insertion before ref_index)."""
    n, m = len(ref), len(alt)
    INF = 10 ** 9
    # three-state affine DP, traceback preferring match
    M = [[INF] * (m + 1) for _ in range(n + 1)]
    X = [[INF] * (m + 1) for _ in range(n + 1)]  # deletion (ref consumed)
    Y = [[INF] * (m + 1) for _ in range(n + 1)]  # insertion (alt consumed)
    M[0][0] = 0
    for i in range(n + 1):
        for j in range(m + 1):
            if i and j:
                c = 0 if ref[i - 1] == alt[j - 1] else 1
                M[i][j] = min(M[i - 1][j - 1], X[i - 1][j - 1], Y[i - 1][j - 1]) + c
            if i:
                X[i][j] = min(M[i - 1][j] + 3, X[i - 1][j] + 1, Y[i - 1][j] + 3)
            if j:
                Y[i][j] = min(M[i][j - 1] + 3, Y[i][j - 1] + 1, X[i][j - 1] + 3)
    # traceback from the end; ties prefer M, which pushes gaps left
    i, j = n, m
    state = min((M[n][m], 0), (X[n][m], 1), (Y[n][m], 2))[1]
    ops = []
    while i or j:
        if state == 0:
            c = 0 if ref[i - 1] == alt[j - 1] else 1
            ops.append(("M", i - 1, j - 1))
            prev = M[i][j] - c
            i, j = i - 1, j - 1
            state = 0 if M[i][j] == prev else (1 if X[i][j] == prev else 2)
        elif state == 1:
            ops.append(("D", i - 1, None))
            cur = X[i][j]
            i -= 1
            state = 1 if X[i][j] + 1 == cur else (0 if M[i][j] + 3 == cur else 2)
        else:
            ops.append(("I", None, j - 1))
            cur = Y[i][j]
            j -= 1
            state = 2 if Y[i][j] + 1 == cur else (0 if M[i][j] + 3 == cur else 1)
    ops.reverse()
    return ops


def cut_by_alignment(ref, allele, L, R):
    """Split `allele` into (left, repeat, right) with left/right aligned to ref[:L], ref[-R:]."""
    ops = align(ref, allele)
    rep_lo, rep_hi = L, len(ref) - R  # ref indices of the repeat: [rep_lo, rep_hi)
    left, rep, right = [], [], []
    for kind, i, j in ops:
        if kind == "I":
            # an insertion goes with the next reference base, unless it is past the repeat's end
            # and the repeat part is where it extends (an inserted base before the right flank
            # joins the repeat; one before the left flank's base joins the left flank)
            # determine the reference index it precedes
            nxt = next((o[1] for o in ops[ops.index((kind, i, j)):] if o[1] is not None), len(ref))
            if nxt < rep_lo:
                left.append(allele[j])
            elif nxt <= rep_hi:
                rep.append(allele[j])
            else:
                right.append(allele[j])
        else:
            target = left if i < rep_lo else (rep if i < rep_hi else right)
            if kind == "M":
                target.append(allele[j])
    return "".join(left), "".join(rep), "".join(right)


def flank_pieces(ref_flank, flank_alleles, start):
    """Records over one flank: per column where all flank alleles are the reference's length,
    else one record over the flank trimmed to its changed span. Returns a list of
    (pos, ref, [allele string per joint allele])."""
    if all(len(a) == len(ref_flank) for a in flank_alleles):
        out = []
        for c in range(len(ref_flank)):
            col = [a[c] for a in flank_alleles]
            if any(b != ref_flank[c] for b in col):
                out.append((start + c, ref_flank[c], col))
        return out
    stats["flank_indel_piece"] += 1
    alleles = [ref_flank] + list(flank_alleles)
    pos = start
    while all(len(a) > 1 for a in alleles) and len({a[-1] for a in alleles}) == 1:
        alleles = [a[:-1] for a in alleles]
    while all(len(a) > 1 for a in alleles) and len({a[0] for a in alleles}) == 1:
        alleles = [a[1:] for a in alleles]
        pos += 1
    if any(a == "" for a in alleles):
        raise EmptyFlank()
    return [(pos, alleles[0], alleles[1:])]


class EmptyFlank(Exception):
    pass


def split(rec, allow_align):
    seqs = info_get(rec.info, "REPSEQ")
    if seqs is None:
        rec.info = strip_annot(rec.info)
        return [rec]
    stats["window_records"] += 1
    rs, re_ = int(info_get(rec.info, "REPSTART")), int(info_get(rec.info, "REPEND"))
    alleles = [rec.ref] + rec.alts
    L = rs - rec.pos
    R = rec.pos + len(rec.ref) - 1 - re_
    parts = []
    reps = seqs.split(",")
    unclean = False
    for a, r in zip(alleles, reps):
        if r == "." or len(a) < L + R:
            unclean = True
            parts.append(None)
            continue
        r = "" if r == "-" else r
        lf, rf = a[:L], a[len(a) - R:] if R else ""
        if lf + r + rf != a:
            unclean = True
            parts.append(None)
            continue
        parts.append((lf, r, rf))
    if unclean:
        stats["unclean"] += 1
        if not allow_align:
            return trim(rec)
        parts = [cut_by_alignment(rec.ref, a, L, R) for a in alleles]
        stats["unclean_aligned"] += 1
    ref_lf, ref_rep, ref_rf = parts[0]
    if any(p[0] != ref_lf for p in parts) or any(p[2] != ref_rf for p in parts):
        stats["window_with_flank_change"] += 1
    else:
        stats["window_no_flank_change"] += 1
    # pieces: (pos, ref, per-joint-allele strings, is_repeat)
    pieces = []
    for p in flank_pieces(ref_lf, [x[0] for x in parts], rec.pos):
        pieces.append(p + (False,))
    rep_alleles = [x[1] for x in parts]
    rep_pos, rep_ref = rs, ref_rep
    lengths_differ = len({len(r) for r in rep_alleles}) > 1
    if any(r == "" for r in rep_alleles) or rep_ref == "" or (ANCHOR and lengths_differ):
        # anchor on the base before the repeat, which must be invariant
        anchor_variable = any(x[0][-1:] != ref_lf[-1:] for x in parts) or not ref_lf
        if anchor_variable and ANCHOR and lengths_differ and all(rep_alleles):
            stats["anchor_variable_unanchored"] += 1
            pieces.append((rep_pos, rep_ref, rep_alleles, True))
            for p in flank_pieces(ref_rf, [x[2] for x in parts], re_ + 1):
                pieces.append(p + (False,))
            return build_pieces(rec, pieces)
        if anchor_variable:
            stats["empty_repeat_fallback"] += 1
            return trim(rec)
        rep_pos -= 1
        rep_ref = ref_lf[-1] + rep_ref
        rep_alleles = [ref_lf[-1] + r for r in rep_alleles]
    pieces.append((rep_pos, rep_ref, rep_alleles, True))
    for p in flank_pieces(ref_rf, [x[2] for x in parts], re_ + 1):
        pieces.append(p + (False,))
    return build_pieces(rec, pieces)


def build_pieces(rec, pieces):
    n_joint = 1 + len(rec.alts)
    joint_gts = genotypes(n_joint)
    qual_joint = float(rec.qual) if rec.qual != "." else None
    af = info_get(rec.info, "AF")
    afs = [float(x) for x in af.split(",")] if af else [0.0] * (n_joint - 1)
    af_all = [max(0.0, 1 - sum(afs))] + afs
    sample_gts = []
    for s in rec.samples:
        gt = rec.field(s, "GT").replace("|", "/").split("/")
        sample_gts.append(None if "." in gt else tuple(int(x) for x in gt))
    built = []
    piece_maps = []
    for pos, ref, strings, is_repeat in pieces:
        order = [ref]
        for x in strings:
            if x not in order:
                order.append(x)
        amap = [order.index(x) for x in strings]
        piece_maps.append((pos, ref, order, amap, is_repeat))
    # which pieces are heterozygous per sample, for phasing
    out = []
    first_het = []
    for si, g in enumerate(sample_gts):
        het_pieces = [k for k, pm in enumerate(piece_maps) if g and pm[3][g[0]] != pm[3][g[1]]]
        first_het.append(piece_maps[het_pieces[0]][0] if len(het_pieces) >= 2 else None)
    for k, (pos, ref, order, amap, is_repeat) in enumerate(piece_maps):
        n = len(order)
        if n == 1:
            continue  # this piece varies in no allele
        called = [g for g in sample_gts if g]
        if not any(amap[a] != 0 for g in called for a in g):
            stats["piece_no_alt_called"] += 1
            continue
        r = Rec(rec.line())
        r.pos, r.ref, r.alts = pos, order[0], order[1:]
        piece_gts = genotypes(n)
        new_samples = []
        p00 = 1.0
        ac = [0] * n
        an = 0
        for si, s in enumerate(rec.samples):
            g = sample_gts[si]
            vals = {}
            pl = rec.field(s, "PL")
            gp = rec.field(s, "GP")
            if pl not in (".", ""):
                pls = [int(x) for x in pl.split(",")]
                mp = [None] * len(piece_gts)
                for G, v in zip(joint_gts, pls):
                    t = gt_index(amap[G[0]], amap[G[1]])
                    mp[t] = v if mp[t] is None else min(mp[t], v)
                lo = min(x for x in mp if x is not None)
                vals["PL"] = ",".join(str(x - lo) if x is not None else "." for x in mp)
            gps = None
            if gp not in (".", ""):
                gpv = [float(x) for x in gp.split(",")]
                gps = [0.0] * len(piece_gts)
                for G, v in zip(joint_gts, gpv):
                    gps[gt_index(amap[G[0]], amap[G[1]])] += v
                vals["GP"] = ",".join(f"{x:.3g}" if x else "0" for x in gps)
                p00 *= gps[0]
            ad = rec.field(s, "AD")
            if ad not in (".", ""):
                adv = [int(x) for x in ad.split(",")]
                nad = [0] * n
                for a, v in enumerate(adv):
                    nad[amap[a]] += v
                vals["AD"] = ",".join(map(str, nad))
            if g:
                a, b = amap[g[0]], amap[g[1]]
                an += 2
                ac[a] += 1
                ac[b] += 1
                if a != b and first_het[si] is not None:
                    vals["GT"] = f"{a}|{b}"
                    vals["PS"] = str(first_het[si])
                else:
                    vals["GT"] = f"{min(a, b)}/{max(a, b)}"
                    vals["PS"] = "."
                gq = rec.field(s, "GQ")
                if gps is not None and gq not in (".", ""):
                    cg = gps[gt_index(a, b)]
                    vals["GQ"] = str(int(min(99, max(int(gq), round(min(99.0, phred(1 - cg)))))))
            else:
                vals["GT"] = rec.field(s, "GT")
            new = []
            fmt = []
            for key in rec.fmt:
                if key in ("REPCN", "REPCNB"):
                    if not is_repeat:
                        continue
                    value = rec.field(s, key)
                    # a one-run window record (a segment read through its window) writes REPCN, as
                    # the segment did before the window; a bundle of several runs keeps REPCNB
                    multi = any(k == "RU" and v and "," in v for k, v in rec.info)
                    fmt.append("REPCNB" if multi else "REPCN")
                    new.append(value)
                    continue
                fmt.append(key)
                new.append(vals.get(key, rec.field(s, key)))
            if "PS" not in fmt and vals.get("PS", ".") != ".":
                fmt.append("PS")
                new.append(vals["PS"])
            new_samples.append(new)
        # a sample column may lack PS while another has it: pad
        r.fmt = fmt
        r.samples = [x + ["."] * (len(fmt) - len(x)) for x in new_samples]
        if qual_joint is not None:
            q = min(qual_joint, phred(p00)) if p00 < 1 else 0.0
            r.qual = f"{q:.1f}"
        info = []
        for key, v in rec.info:
            if key in ANNOT:
                continue
            if key == "AF":
                naf = [0.0] * n
                for a, x in enumerate(af_all):
                    naf[amap[a]] += x
                tot = sum(naf) or 1
                v = ",".join(f"{x / tot:.6f}" for x in naf[1:])
            elif key == "AC":
                v = ",".join(map(str, ac[1:]))
            elif key == "AN":
                v = str(an)
            elif key in ("MQALT", "MQDIFF"):
                continue
            elif key in ("STR", "RU", "PERIOD") and not is_repeat:
                continue
            info.append([key, v])
        r.info = info
        stats["pieces_repeat" if is_repeat else "pieces_flank"] += 1
        out.append(r)
    if not out:
        stats["window_all_pieces_empty"] += 1
    return out


def main():
    form, src, dst = sys.argv[1:4]
    header, body = [], []
    for line in gzip.open(src, "rt"):
        if line.startswith("##INFO=<ID=REP") and form != "annot" and "REPCN" not in line:
            continue
        if line.startswith("#"):
            header.append(line.rstrip("\n"))
            continue
        rec = Rec(line)
        if form == "annot":
            recs = [rec]
        elif form == "joint":
            rec.info = strip_annot(rec.info)
            recs = [rec]
        elif form == "trim":
            recs = trim(rec) if any(k == "STR" for k, _ in rec.info) else [rec]
        elif form == "splitanchor":
            global ANCHOR
            ANCHOR = True
            try:
                recs = split(Rec(line), False)
            except EmptyFlank:
                recs = trim(rec)
        elif form == "splittrim":
            try:
                recs = split(Rec(line), False)
            except EmptyFlank:
                recs = trim(rec)
            recs = [x for r in recs for x in (trim(r) if any(k == "STR" for k, _ in r.info) else [r])]
        elif form in ("split", "splitall"):
            try:
                recs = split(Rec(line), form == "splitall")
            except EmptyFlank:
                stats["empty_flank_fallback"] += 1
                recs = trim(rec)
        else:
            raise SystemExit(form)
        body.extend(recs)
    if form in ("split", "splitall") and not any(h.startswith("##FORMAT=<ID=REPCN,") for h in header):
        header.insert(len(header) - 1, '##FORMAT=<ID=REPCN,Number=.,Type=Integer,Description="Repeat copy number of each called allele, GT order">')
    body.sort(key=lambda r: (r.chrom, r.pos))  # contigs are already grouped; stable within
    # restore original contig order
    order = {}
    for h in header:
        if h.startswith("##contig=<ID="):
            order[h[13:].split(",")[0].rstrip(">")] = len(order)
    body.sort(key=lambda r: (order.get(r.chrom, 1 << 30), r.pos))
    with open(dst, "w") as out:
        out.write("\n".join(header) + "\n")
        for r in body:
            out.write(r.line() + "\n")
    print(form, src, dict(stats), file=sys.stderr)


main()
