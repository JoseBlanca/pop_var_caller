"""Distinct sequences per STR locus and sample in `pvc dev inspect-psp` rows (stdin), as fix A's
`count_obs.py` counts them, plus the same count with unknown bases (`N`) as wildcards.

`distinct_complete_mean`: distinct byte strings among complete rows, count_obs.py's number.
`distinct_folded_mean`: a complete sequence holding an `N` is not counted where it agrees, wherever
its bases are known, with a sequence of the same locus and sample that holds none — the count that
candidate selection sees. `distinct_resolved_mean`: the same, with a spelling that agrees with no known sequence read with its
window's unknown bases as the reference's, as candidate selection reads it. `rows_with_unknown`: complete and partial rows holding an `N`.
usage: inspect-psp ... | uv run python count_obs_unknown.py"""
import collections, statistics, sys

per = collections.defaultdict(lambda: [0, 0, 0, 0, set(), None])
hdr = None; locus_id = 0; rows_str = 0; rows_unknown = 0; reads_unknown = 0
for line in sys.stdin:
    if line.startswith('#'): continue
    f = line.rstrip('\n').split('\t')
    if f[0] == 'contig':
        hdr = {k: i for i, k in enumerate(f)}; locus_id += 1; continue
    kind = f[hdr['locus_kind']]
    if kind in ('generic', 'snp_indel'): continue
    if f[hdr['observed_bases']] == '' and f[hdr['witness']] == '': continue
    e = per[(locus_id, f[0], f[1], f[2])]; n = int(f[hdr['num_obs']] or 0)
    if e[5] is None:
        runs = [r.split(':') for r in f[hdr['motif']].split(',') if r.count(':') == 2]
        ref = f[hdr['reference_bases']]
        e[5] = (ref, int(runs[0][1]), len(ref) - int(runs[-1][1]) - int(runs[-1][2])) if runs else (ref, 0, 0)
    bases = f[hdr['observed_bases']]
    rows_str += 1
    if 'N' in bases: rows_unknown += 1; reads_unknown += n
    if f[hdr['witness']] == 'complete':
        e[0] += 1; e[2] += n; e[4].add(bases)
    else:
        e[1] += 1
    e[3] += n

def agrees(shown, known):
    return len(shown) == len(known) and all(a == b or a == 'N' for a, b in zip(shown, known))

def folded(seqs):
    known = [s for s in seqs if 'N' not in s]
    return len(known) + sum(1 for s in seqs if 'N' in s and not any(agrees(s, k) for k in known))

def resolved(seqs, window):
    """As selection resolves them: an `N` spelling counts as the one known sequence it agrees with,
    else as its window's unknown bases read as the reference's; one agreeing with two stays."""
    ref, left, right = window
    known = [s for s in seqs if 'N' not in s]
    out = set(known)
    for s in seqs:
        if 'N' not in s: continue
        hits = [k for k in known if agrees(s, k)]
        if len(hits) == 1: continue
        if len(hits) > 1: out.add(s); continue
        filled = list(s)
        for i, b in enumerate(filled):
            if b != 'N': continue
            back = len(s) - i
            if i < left and i < len(ref): filled[i] = ref[i]
            elif back <= right and back <= len(ref): filled[i] = ref[len(ref) - back]
        out.add(''.join(filled))
    return len(out)

q = lambda v, p: v[min(len(v) - 1, int(p * len(v)))] if v else 0
d = sorted(len(e[4]) for e in per.values() if e[2] > 0)
df = sorted(folded(e[4]) for e in per.values() if e[2] > 0)
dr = sorted(resolved(e[4], e[5]) for e in per.values() if e[2] > 0)
rows = sorted(e[0] + e[1] for e in per.values())
print("str_sample_loci\t%d" % len(per))
print("distinct_complete_mean\t%.2f\tp99\t%d" % (statistics.mean(d) if d else 0, q(d, .99)))
print("distinct_folded_mean\t%.2f\tp99\t%d" % (statistics.mean(df) if df else 0, q(df, .99)))
print("distinct_resolved_mean\t%.2f\tp99\t%d" % (statistics.mean(dr) if dr else 0, q(dr, .99)))
print("obs_rows_per_locus_mean\t%.2f\tp90\t%d" % (statistics.mean(rows) if rows else 0, q(rows, .9)))
print("complete_reads_share\t%.3f" % (sum(e[2] for e in per.values()) / max(1, sum(e[3] for e in per.values()))))
print("str_obs_rows\t%d\trows_with_unknown\t%d\treads_on_them\t%d" % (rows_str, rows_unknown, reads_unknown))
