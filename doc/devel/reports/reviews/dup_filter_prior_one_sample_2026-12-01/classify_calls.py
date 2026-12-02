"""Sort every non-reference genotype of a one-sample pvc VCF into true, false variant or wrong
genotype, against the GIAB truth.

    uv run --with pysam python classify_calls.py --ref REF.fa --truth TRUTH.vcf.gz \
        --confident CONFIDENT.bed --regions REGIONS.bed --calls CALLS.vcf.gz --out OUT.tsv

Only calls whose REF span lies wholly inside the confident BED and inside the called regions are
scored. Each call is widened to every overlapping or touching call and truth record (touching, so that
an insertion written on the base before a repeat meets a call of the repeat) until nothing more joins
(the per-site comparison of `str_edge_fix2_early_stop_2026-11-30/sitecmp.py`), the two haplotype
sequences of the call set and of the truth are rebuilt over that stretch, and the assignment of an
unphased genotype that matches the truth best is taken. A stretch is

- `true` when both called haplotypes are truth haplotypes;
- `false_variant` when no truth record overlaps it: the truth is homozygous reference there;
- `wrong_genotype` otherwise: the truth has a variant there, but not the one called (a het called
  for a hom-alt, the wrong allele length at a repeat, and so on).

Every call record of a stretch gets the stretch's verdict; the `n_calls` column says how many
records share it.
"""

import argparse
import bisect
import itertools
import sys

import pysam


def load_bed(path):
    out = {}
    with open(path) as fh:
        for line in fh:
            if not line.strip() or line.startswith(("#", "track", "browser")):
                continue
            c, s, e = line.split()[:3]
            out.setdefault(c, []).append((int(s), int(e)))
    for c, v in out.items():
        v.sort()
        merged = []
        for s, e in v:
            if merged and s <= merged[-1][1]:
                merged[-1] = (merged[-1][0], max(e, merged[-1][1]))
            else:
                merged.append((s, e))
        out[c] = (merged, [s for s, _ in merged])
    return out


def inside(bed, c, s, e):
    if c not in bed:
        return False
    iv, starts = bed[c]
    i = bisect.bisect_right(starts, s) - 1
    return i >= 0 and iv[i][0] <= s and e <= iv[i][1]


def load(path, keep_info=False):
    vf = pysam.VariantFile(path)
    sample = list(vf.header.samples)[0]
    recs = []
    for rec in vf:
        call = rec.samples[sample]
        gt = call["GT"]
        if gt is None or all(a is None for a in gt):
            continue
        alleles = [rec.ref] + list(rec.alts or [])
        called = tuple(None if a is None else alleles[a] for a in gt)
        if all(a == rec.ref for a in called if a is not None) and None not in called:
            continue
        r = dict(chrom=rec.chrom, start=rec.pos - 1, end=rec.pos - 1 + len(rec.ref), ref=rec.ref,
                 alleles=called, phased=call.phased,
                 text=f"{rec.chrom}:{rec.pos} {rec.ref} {'/'.join(a or '.' for a in called)}")
        if keep_info:
            filt = ";".join(rec.filter.keys()) or "."
            r.update(pos=rec.pos, alts=",".join(rec.alts or []), gt="/".join(
                "." if a is None else str(a) for a in gt), qual=rec.qual, filter=filt,
                gq=call.get("GQ"), dp=call.get("DP"), ad=",".join(
                    str(x) for x in (call.get("AD") or []) if x is not None),
                is_str="STR" in rec.info, paralog_post=rec.info.get("PARALOG_POST"))
        recs.append(r)
    return recs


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
        lo = bisect.bisect_left(self.starts[chrom], s - self.maxlen[chrom])
        out = []
        for r in v[lo:]:
            if r["start"] > e:
                break
            if r["end"] >= s:  # touching counts: an insertion's anchor base sits beside a repeat
                out.append(r)
        return out


def haplotype_pairs(recs, s, e, refseq, max_records=12):
    """Every (hap1, hap2) the records allow over [s, e), as sequences."""
    recs = sorted(recs, key=lambda r: r["start"])[:max_records]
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
            seq, pos = [], s
            for r, a in zip(recs, combo):
                allele = a[h]
                if allele is None:
                    allele = "N?"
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


def right_haplotypes(call_pairs, truth_pairs):
    best = 0
    for c in call_pairs:
        for t in truth_pairs:
            tl = list(t)
            right = 0
            for h in c:
                if h in tl:
                    tl.remove(h)
                    right += 1
            best = max(best, right)
    return best


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--ref", required=True)
    ap.add_argument("--truth", required=True)
    ap.add_argument("--confident", required=True)
    ap.add_argument("--regions", required=True)
    ap.add_argument("--calls", required=True)
    ap.add_argument("--out", required=True)
    args = ap.parse_args()
    fa = pysam.FastaFile(args.ref)
    conf, regions = load_bed(args.confident), load_bed(args.regions)
    calls = [r for r in load(args.calls, keep_info=True)
             if inside(conf, r["chrom"], r["start"], r["end"])
             and inside(regions, r["chrom"], r["start"], r["end"])]
    truth = load(args.truth)
    ic, it = Index(calls), Index(truth)
    stretch_of = {}
    stretches = []
    for r in calls:
        if id(r) in stretch_of:
            continue
        c, s, e = r["chrom"], r["start"], max(r["end"], r["start"] + 1)
        while True:
            ns, ne = s, e
            for idx in (ic, it):
                for o in idx.overlapping(c, s, e):
                    ns, ne = min(ns, o["start"]), max(ne, o["end"])
            if (ns, ne) == (s, e):
                break
            s, e = ns, ne
        members = ic.overlapping(c, s, e)
        k = len(stretches)
        stretches.append((c, s, e, members))
        for m in members:
            stretch_of[id(m)] = k
    cols = ["chrom", "pos", "ref", "alts", "gt", "qual", "filter", "gq", "dp", "ad", "is_str",
            "paralog_post", "kind", "verdict", "n_calls", "truth"]
    with open(args.out, "w") as out:
        out.write("\t".join(cols) + "\n")
        for c, s, e, members in stretches:
            refseq = fa.fetch(c, s, e)
            truth_recs = it.overlapping(c, s, e)
            if not truth_recs:
                verdict = "false_variant"
            else:
                right = right_haplotypes(haplotype_pairs(members, s, e, refseq),
                                         haplotype_pairs(truth_recs, s, e, refseq))
                verdict = "true" if right == 2 else "wrong_genotype"
            ttext = "; ".join(t["text"] for t in truth_recs) or "-"
            for m in members:
                if not inside(conf, m["chrom"], m["start"], m["end"]) or not inside(
                        regions, m["chrom"], m["start"], m["end"]):
                    continue
                alts = [a for a in m["alleles"] if a is not None and a != m["ref"]]
                kind = "snp" if all(len(a) == 1 for a in alts) and len(m["ref"]) == 1 else (
                    "str" if m["is_str"] else "indel")
                if kind == "snp" and m["is_str"]:
                    kind = "str"
                row = [m["chrom"], m["pos"], m["ref"], m["alts"], m["gt"],
                       f"{m['qual']:.1f}" if m["qual"] is not None else ".", m["filter"],
                       m["gq"], m["dp"], m["ad"], int(m["is_str"]),
                       m["paralog_post"] if m["paralog_post"] is not None else ".", kind,
                       verdict, len(members), ttext]
                out.write("\t".join("." if x is None else str(x) for x in row) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
