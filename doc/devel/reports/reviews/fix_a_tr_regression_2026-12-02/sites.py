"""For each new false indel site: region relation, uncut truth, competitor calls."""
import subprocess, sys, os, bisect
from collections import Counter
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import tract_qual_experiment as T
R = os.path.expanduser("~/pop_var_caller/benchmark_results")
REF = f"{R}/inputs/giab/reference/GCA_000001405.15_GRCh38_no_alt_plus_hs38d1_analysis_set.fna"
WHOLE = f"{R}/inputs/giab/truth/tandem_repeats/HG002_GRCh38_TandemRepeats_v1.0.1.vcf.gz"
CUT = f"{R}/inputs/giab/cut/hg002_tr/truth.vcf.gz"
COMP = {a: f"{R}/competitors/hg002_tr/30x/{a}/calls.vcf.gz" for a in ("gatk", "deepvariant", "freebayes", "hipstr")}
OLD = os.path.expanduser("~/pop_var_caller/tmp/fixA_diag/calls/d589b239_30x.vcf.gz")
regions = {}
for line in open(f"{R}/inputs/hg002_tr/regions/regions.bed"):
    c, s, e = line.split()[:3]; regions.setdefault(c, []).append((int(s), int(e)))
for c in regions: regions[c].sort()
def region_of(c, pos):  # 1-based pos -> (start,end) BED containing it, or None
    rs = regions.get(c, []); i = bisect.bisect_right(rs, (pos, 10**12)) - 1
    if i >= 0 and rs[i][0] < pos <= rs[i][1]: return rs[i]
    return None
def view(path, c, a, b, passonly=True):
    out = subprocess.run(["bcftools", "view", "-H", "-r", f"{c}:{a}-{b}", path], capture_output=True, text=True).stdout
    rs = []
    for l in out.splitlines():
        f = l.split("\t")
        if passonly and f[6] not in ("PASS", "."): continue
        if len(f) > 9:
            gt = f[9].split(":")[0].replace("|", "/")
        else: gt = "."
        rs.append((int(f[1]), f[3], f[4], gt, f[5]))
    return rs
def length_changes(rs):
    """multiset of called non-ref allele length changes among indel records"""
    out = []
    for pos, ref, alt, gt, q in rs:
        alts = alt.split(",")
        for g in gt.split("/"):
            if g in (".", "0"): continue
            a = alts[int(g) - 1]
            if a == "*" : continue
            if len(a) != len(ref): out.append(len(a) - len(ref))
    return sorted(out)
print("contig\tpos\tminimal_indel_pos\tin_region\tregion\trun_in_region\twhole_truth_near\tpvc_changes\t" + "\t".join(COMP) + "\told_pvc_near")
for line in open(sys.argv[1]):
    c, pos, ref, alt, rec = line.rstrip("\n").split("\t")
    pos = int(pos)
    gt = rec.split("GT=")[1].split()[0].replace("|", "/")
    pv = length_changes([(pos, ref, alt, gt, "")])
    e = T.minimal_edit(pos, ref, alt.split(",")[0])
    ipos = e.pos
    # the run: positions pos+6 .. pos+len(ref)-7 (window flanks of 6)
    run_a, run_b = pos + 6, pos + len(ref) - 7
    reg = region_of(c, ipos)
    run_in = "all" if region_of(c, run_a) and region_of(c, run_a) == region_of(c, run_b) else ("start" if region_of(c, run_a) else ("end" if region_of(c, run_b) else "none"))
    near = view(WHOLE, c, pos - 5, pos + len(ref) + 5, passonly=False)
    cols = []
    for a, p in COMP.items():
        lc = length_changes(view(p, c, pos, pos + len(ref) - 1, passonly=(a != "freebayes")) if a != "freebayes" else [r for r in view(p, c, pos, pos + len(ref) - 1, passonly=False) if r[4] != "." and float(r[4]) >= 20])
        cols.append("same" if lc == pv else ("none" if not lc else f"other{lc}"))
    oldn = view(OLD, c, pos - 20, pos + len(ref) + 20, passonly=False)
    print(f"{c}\t{pos}\t{ipos}\t{'yes' if reg else 'no'}\t{reg}\t{run_in}\t{';'.join(f'{p} {r}>{a} {g}' for p, r, a, g, _ in near) or '-'}\t{pv}\t" + "\t".join(cols) + f"\t{len(oldn)}")
