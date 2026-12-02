"""Classify tract losses: how does fix A's call differ from the truth over the covering readout?"""
import subprocess, sys, os
from collections import Counter
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import tract_qual_experiment as T
from dump_tracts import recs, REF, TRUTH, Q, PAD
def pairs(rr, seq, first, ro, phased):
    gts = [r.genotype_indices(0) for _, r in rr]
    if not rr or any(g is None for g in gts): return None
    return T.haplotype_pairs([r for _, r in rr], gts, first, seq, phased, ro, True)
def diffpos(a, b, ro, s, e):
    """for equal-length sequences, where they differ: in the run or in the flank"""
    where = set()
    for i, (x, y) in enumerate(zip(a, b)):
        if x != y: where.add("run" if s + 1 <= ro[0] + i <= e else "flank")
    return where
counts = Counter()
for line in open(sys.argv[1]):
    if line.startswith("contig"): continue
    c, s, e, cls, verdict = line.rstrip("\n").split("\t")[:5]; s, e = int(s), int(e)
    first = max(1, s + 1 - PAD)
    seq = subprocess.run(["samtools", "faidx", REF, f"{c}:{first}-{e + PAD}"], capture_output=True, text=True).stdout.split("\n", 1)[1].replace("\n", "").upper()
    sides = {k: recs(p, c, s - 10, e + 10) for k, p in (("truth", TRUTH), ("old", Q["old"]), ("new", Q["new"]))}
    ro = T.covering_readout((s + 1, e), [r for v in sides.values() for _, r in v], first, seq)
    tp = pairs(sides["truth"], seq, first, ro, True)
    np_ = pairs(sides["new"], seq, first, ro, False)
    reflen = ro[1] - ro[0] + 1
    newrec = "; ".join(f"{f[1]} {f[3]}>{f[4]} {f[9].split(':')[0]} AD={dict(zip(f[8].split(':'), f[9].split(':'))).get('AD')} Q={f[5]}" for f, _ in sides["new"])
    if not sides["new"]:
        cat = "no record"
    elif not np_ or not tp:
        cat = "not comparable"
    else:
        t = sorted(tp)[0]
        best = None
        for n in np_:
            tl = sorted(len(x) - reflen for x in t); nl = sorted(len(x) - reflen for x in n)
            th, nh = t[0] == t[1], n[0] == n[1]
            shared = len(set(t) & set(n)) if not th else (1 if t[0] in n else 0)
            if tl == nl:
                # pair up by sorting on length then sequence
                where = set()
                for a, b in zip(sorted(t, key=lambda x: (len(x), x)), sorted(n, key=lambda x: (len(x), x))):
                    if a != b: where |= diffpos(a, b, ro, s, e)
                cand = "repeat lengths right; a substitution differs in the " + "+".join(sorted(where))
            elif th and not nh:
                cand = "truth homozygous, call heterozygous" + (" (one allele right)" if shared else " (no allele right)")
            elif nh and not th:
                cand = "truth heterozygous, call homozygous" + (" (one allele right)" if shared else " (no allele right)")
            elif th and nh:
                cand = "both homozygous, wrong length"
            else:
                cand = "both heterozygous, " + ("one allele wrong" if shared else "both alleles wrong")
            rank = 0 if tl == nl else 1
            if best is None or rank < best[0]: best = (rank, cand, tl, nl)
        cat = best[1]
        newrec += f"  [truth Δlen {best[2]} call Δlen {best[3]}]"
    counts[(cls, cat)] += 1
    print(f"{c}\t{s}\t{e}\t{cls}\t{cat}\t{newrec}")
for k, v in sorted(counts.items(), key=lambda kv: (kv[0][0], -kv[1])): print("#", v, *k, file=sys.stderr)
