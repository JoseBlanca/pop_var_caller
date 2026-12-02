"""Per tract, the sum of AD of the STR record overlapping it, before and after fix A, by tract length."""
import subprocess, sys, os, statistics
from collections import defaultdict
H = os.path.dirname(os.path.abspath(__file__))
R = os.path.expanduser("~/pop_var_caller/benchmark_results")
depth = sys.argv[1]
def load(path):
    out = subprocess.run(f"bcftools query -i 'INFO/STR=1' -f '%CHROM\\t%POS\\t%REF\\t[%AD]\\t[%DP]\\n' {path}", shell=True, capture_output=True, text=True).stdout
    recs = defaultdict(list)
    for l in out.splitlines():
        c, p, ref, ad, dp = l.split("\t")
        try: s = sum(int(x) for x in ad.split(",") if x != ".")
        except ValueError: continue
        recs[c].append((int(p), int(p) + len(ref) - 1, s, int(dp) if dp != "." else 0))
    for c in recs: recs[c].sort()
    return recs
old = load(f"{H}/calls/d589b239_{depth}.vcf.gz"); new = load(f"{H}/calls/9486bc6f_{depth}.vcf.gz")
import bisect
def find(recs, c, s, e):
    rs = recs.get(c, [])
    i = bisect.bisect_right(rs, (s + 1, 10**12)) - 1
    for j in range(max(0, i - 2), min(len(rs), i + 3)):
        a, b, ad, dp = rs[j]
        if a <= s + 1 and b >= e: return ad, dp
    return None
bins = defaultdict(lambda: [[], [], [], []])
for line in open(f"{R}/inputs/hg002_tr/tracts/tracts.bed"):
    c, s, e, per = line.split()[:4]; s, e = int(s), int(e)
    o = find(old, c, s, e); n = find(new, c, s, e)
    if o and n:
        L = e - s
        b = "<15" if L < 15 else ("15-24" if L < 25 else ("25-39" if L < 40 else "40+"))
        key = ("homopolymer" if per == "1" else "period2plus", b)
        bins[key][0].append(o[0]); bins[key][1].append(n[0]); bins[key][2].append(o[1]); bins[key][3].append(n[1])
print("class\ttract_length\ttracts\tmedian_AD_sum_before\tmedian_AD_sum_after\tmean_before\tmean_after\tmedian_DP_before\tmedian_DP_after")
for k in sorted(bins):
    a, b, c, d = bins[k]
    print(f"{k[0]}\t{k[1]}\t{len(a)}\t{statistics.median(a)}\t{statistics.median(b)}\t{statistics.mean(a):.1f}\t{statistics.mean(b):.1f}\t{statistics.median(c)}\t{statistics.median(d)}")
