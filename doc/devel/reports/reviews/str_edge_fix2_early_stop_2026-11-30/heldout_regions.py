"""The held-out HG002 region set for checking the fix-2 candidate on sites it was not tuned on.

    uv run python heldout_regions.py OUT.bed

The 1,000 regions of benchmarks/human_genome_bottle/HG002_bench_azar_merged_1000.bed (random
GIAB benchmark regions, the only HG002 reads on the laptop outside the tandem-repeat benchmark),
minus every region within 1,000 bases of any of the 50,000 tandem-repeat regions the candidate
was tuned on, each clipped to GIAB v4.2.1's HG002 confident regions (where the v4.2.1 truth used
for scoring holds). Deterministic: no sampling.
"""
import gzip
import sys
from bisect import bisect_left

B = "/Users/jose/devel/pop_var_caller/benchmarks"
CANDIDATES = f"{B}/human_genome_bottle/HG002_bench_azar_merged_1000.bed"
TUNED = f"{B}/ssr_hg002/regions/HG002_GRCh38_TandemRepeats_v1.0.1_Tier_50000_sort.bed.gz"
CONFIDENT = f"{B}/giab/all_bench_regions/bed/HG002_GRCh38_1_22_v4.2.1_benchmark_noinconsistent.bed"
MARGIN = 1000


def read_bed(path):
    opener = gzip.open if path.endswith(".gz") else open
    out = {}
    with opener(path, "rt") as fh:
        for line in fh:
            if line.startswith(("#", "track")) or not line.strip():
                continue
            f = line.split("\t")
            out.setdefault(f[0], []).append((int(f[1]), int(f[2])))
    for v in out.values():
        v.sort()
    return out


tuned = read_bed(TUNED)
confident = read_bed(CONFIDENT)
kept = []
dropped = 0
for chrom, ivs in read_bed(CANDIDATES).items():
    t = tuned.get(chrom, [])
    tmax = max((e - s for s, e in t), default=0)
    tstarts = [s for s, _ in t]
    for s, e in ivs:
        lo = bisect_left(tstarts, s - MARGIN - tmax)
        near = any(ts < e + MARGIN and te > s - MARGIN for ts, te in t[lo:lo + 10000]
                   if ts < e + MARGIN)
        if near:
            dropped += 1
            continue
        for cs, ce in confident.get(chrom, []):
            if ce <= s or cs >= e:
                continue
            kept.append((chrom, max(s, cs), min(e, ce)))
kept.sort()
with open(sys.argv[1], "w") as fh:
    for c, s, e in kept:
        fh.write(f"{c}\t{s}\t{e}\n")
print(f"dropped {dropped} regions near the tuned set; kept {len(kept)} intervals, "
      f"{sum(e - s for _, s, e in kept)} bases", file=sys.stderr)
