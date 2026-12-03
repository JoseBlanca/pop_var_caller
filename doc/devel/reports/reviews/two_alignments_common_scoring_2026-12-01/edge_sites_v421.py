"""Approach A's calls at HG002 tandem-repeat region edges, judged against GIAB's small-variant truth v4.2.1.

    uv run --with pysam python edge_sites_v421.py --ref REF.fa --sites SITES.tsv --regions TR_REGIONS.bed \
        --v421 HG002_v4.2.1.vcf.gz --v421-bed HG002_v4.2.1.bed --base MAIN.vcf.gz --test A.vcf.gz \
        [--sample N] [--seed S] --out ROWS.tsv > SUMMARY.txt

SITES.tsv is `sitecmp.py`'s per-site table of A against main. The sites taken are those where A is
*worse* by the tandem-repeat truth, that truth has no record at all, and the site crosses a
tandem-repeat region's edge (the truth says nothing past the edge, so a call there scores false
whether or not it is). For each, both call sets' haplotypes are rebuilt over the site (widened to
every overlapping record of either call set and of v4.2.1) and compared with v4.2.1's, where
v4.2.1's benchmark regions cover the whole stretch. Each side scores 0-2 haplotypes right.
"""

import argparse
import bisect
import os
import random
import sys
from collections import Counter, defaultdict

import pysam

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from atomised_tract_score import load, overlapping, pairs_of  # noqa: E402


def read_bed(path):
    out = defaultdict(list)
    for line in open(path):
        if line.startswith(("#", "track")):
            continue
        c, s, e = line.split("\t")[:3]
        out[c].append((int(s), int(e)))
    for v in out.values():
        v.sort()
    return out


def covered(bed, c, s, e):
    v = bed.get(c, [])
    i = bisect.bisect_right(v, (s, float("inf"))) - 1
    return i >= 0 and v[i][0] <= s and e <= v[i][1]


def crosses_edge(bed, c, s, e):
    return not covered(bed, c, s, e)


def best_right(pairs, truth_pairs):
    best = 0
    for p in pairs:
        for t in truth_pairs:
            left = list(t)
            r = 0
            for h in p:
                if h in left:
                    left.remove(h)
                    r += 1
            best = max(best, r)
    return best


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--ref", required=True)
    ap.add_argument("--sites", required=True)
    ap.add_argument("--regions", required=True)
    ap.add_argument("--v421", required=True)
    ap.add_argument("--v421-bed", required=True)
    ap.add_argument("--base", required=True)
    ap.add_argument("--test", required=True)
    ap.add_argument("--sample", type=int, default=0, help="score a random sample of this many sites (0: all)")
    ap.add_argument("--seed", type=int, default=20261201)
    ap.add_argument("--out", required=True)
    args = ap.parse_args()
    fa = pysam.FastaFile(args.ref)
    regions = read_bed(args.regions)
    sites = []
    for line in open(args.sites):
        f = line.rstrip("\n").split("\t")
        c, s, e, verdict = f[0], int(f[1]) - 1, int(f[2]), f[3]
        if verdict != "worse" or f[-1].strip() != "truth: -":
            continue
        if crosses_edge(regions, c, s, e):
            sites.append((c, s, e, f[6]))
    n_all = len(sites)
    if args.sample and args.sample < len(sites):
        sites = sorted(random.Random(args.seed).sample(sites, args.sample))
    v421 = pysam.VariantFile(args.v421)
    v421_sample = list(v421.header.samples)[0]
    v421_bed = read_bed(args.v421_bed)
    base, test = load(args.base, False), load(args.test, False)
    out = open(args.out, "w")
    out.write("contig\tstart\tend\tv421_covers\tv421_records\tmain_right\tA_right\tA_call\tmain_call\tv421_haps\n")
    tally = Counter()
    for c, s0, e0, a_text in sites:
        s, e = s0, e0
        for _ in range(20):
            vrecs = [r for r in v421.fetch(c, max(0, s - 1), e + 1) if r.stop > s and r.start < e] \
                if c in v421.header.contigs else []
            recs = overlapping(base, c, s, e) + overlapping(test, c, s, e)
            ns = min([s] + [r[0] for r in recs] + [r.start for r in vrecs])
            ne = max([e] + [r[1] for r in recs] + [r.stop for r in vrecs])
            if (ns, ne) == (s, e):
                break
            s, e = ns, ne
        cov = covered(v421_bed, c, s, e)
        ref = fa.fetch(c, s, e).upper()
        vrows = []
        for r in vrecs:
            smp = r.samples[v421_sample]
            vrows.append((r.start, r.stop, [r.ref.upper()] + [a.upper() for a in r.alts or []], smp.get("GT"),
                          bool(smp.phased), smp.get("PS") if "PS" in r.format else None,
                          f"{r.pos}:{r.ref}>{','.join(r.alts or [])}:" + ("|" if smp.phased else "/").join(
                              "." if a is None else str(a) for a in (smp.get("GT") or ()))))
        tp = pairs_of(vrows, s, ref, False) if vrows else {(ref, ref)}
        mp = pairs_of(overlapping(base, c, s, e), s, ref, False) or {(ref, ref)}
        ap_ = pairs_of(overlapping(test, c, s, e), s, ref, False) or {(ref, ref)}
        mr, ar = (best_right(mp, tp), best_right(ap_, tp)) if tp else (-1, -1)
        if cov:
            tally[("covered", "main", mr)] += 1
            tally[("covered", "A", ar)] += 1
            tally[("covered", "v421_has_record", bool(vrows))] += 1
        else:
            tally[("not covered",)] += 1
        out.write(f"{c}\t{s}\t{e}\t{int(cov)}\t{' '.join(r[6] for r in vrows) or '-'}\t{mr}\t{ar}\t"
                  f"{' '.join(r[6] for r in overlapping(test, c, s, e)) or '-'}\t"
                  f"{' '.join(r[6] for r in overlapping(base, c, s, e)) or '-'}\t"
                  f"{';'.join('/'.join(p) for p in sorted(tp or []))}\n")
    print(f"sites worse with no TR truth record, crossing a TR region edge: {n_all}; scored: {len(sites)}")
    for k in sorted(tally, key=str):
        print("\t".join(map(str, k)), tally[k], sep="\t")


if __name__ == "__main__":
    sys.exit(main())
