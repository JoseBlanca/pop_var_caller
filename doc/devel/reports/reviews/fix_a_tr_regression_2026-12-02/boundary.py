"""For each tract in a list: does the uncut truth have records near it that the cut truth lacks,
and does the tract start or end within 6 bases of its confident region's edge?"""
import subprocess, sys, os, bisect
R = os.path.expanduser("~/pop_var_caller/benchmark_results")
WHOLE = f"{R}/inputs/giab/truth/tandem_repeats/HG002_GRCh38_TandemRepeats_v1.0.1.vcf.gz"
CUT = f"{R}/inputs/giab/cut/hg002_tr/truth.vcf.gz"
regions = {}
for line in open(f"{R}/inputs/hg002_tr/regions/regions.bed"):
    c, s, e = line.split()[:3]; regions.setdefault(c, []).append((int(s), int(e)))
for c in regions: regions[c].sort()
def recs(p, c, a, b):
    return set(l.split("\t", 5)[1] + " " + l.split("\t")[3] + ">" + l.split("\t")[4] for l in subprocess.run(["bcftools", "view", "-H", "-r", f"{c}:{a}-{b}", p], capture_output=True, text=True).stdout.splitlines())
from collections import Counter
cnt = Counter()
for line in open(sys.argv[1]):
    if line.startswith("contig"): continue
    c, s, e = line.split("\t")[:3]; s, e = int(s), int(e)
    rs = regions.get(c, []); i = bisect.bisect_right(rs, (s + 1, 10**12)) - 1
    rs_, re_ = rs[i] if i >= 0 else (None, None)
    near_edge = rs_ is not None and (s - rs_ < 6 or re_ - e < 6)
    missing = recs(WHOLE, c, s - 10, e + 10) - recs(CUT, c, s - 10, e + 10)
    cnt[(near_edge, bool(missing))] += 1
    print(c, s, e, "region", rs_, re_, "tract_within_6_of_edge" if near_edge else "-", "uncut_truth_extra:" + ";".join(sorted(missing)) if missing else "")
for k, v in cnt.items(): print("#", v, "near edge" if k[0] else "not near edge", "| uncut truth has more" if k[1] else "| truths agree", file=sys.stderr)
