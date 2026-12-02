"""Over every STR record of fix A at one depth: called alleles whose window flank (first/last bases
before/after the run) differs from the reference, and whether the truth carries that flank."""
import subprocess, sys, os, bisect
from collections import Counter
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import tract_qual_experiment as T
H = os.path.dirname(os.path.abspath(__file__))
R = os.path.expanduser("~/pop_var_caller/benchmark_results")
REF = f"{R}/inputs/giab/reference/GCA_000001405.15_GRCh38_no_alt_plus_hs38d1_analysis_set.fna"
TRUTH = f"{R}/inputs/giab/cut/hg002_tr/truth.vcf.gz"
depth = sys.argv[1]
regions = {}
for line in open(f"{R}/inputs/hg002_tr/regions/regions.bed"):
    c, s, e = line.split()[:3]; regions.setdefault(c, []).append((int(s), int(e)))
for c in regions: regions[c].sort()
def inside(c, a, b):
    rs = regions.get(c, []); i = bisect.bisect_right(rs, (a, 10**12)) - 1
    return i >= 0 and rs[i][0] < a and b <= rs[i][1]
out = subprocess.run(f"bcftools view -i 'INFO/STR=1' {H}/calls/9486bc6f_{depth}.vcf.gz | bcftools query -f '%CHROM\\t%POS\\t%REF\\t%ALT\\t%INFO/RU\\t[%GT]\\t[%AD]\\n'", shell=True, capture_output=True, text=True).stdout
c_ = Counter(); examples = []
truth_cache = {}
for line in out.splitlines():
    c, p, ref, alt, ru, gt, ad = line.split("\t"); p = int(p)
    end = p + len(ref) - 1
    if not inside(c, p, end): continue
    alts = alt.split(","); ads = ad.split(",")
    called = {int(g) for g in gt.replace("|", "/").split("/") if g not in (".", "0")}
    # flank length: bases before the first run of the motif unit; approximate with 6 or fewer
    left = 0
    while left < min(6, len(ref)) and not ref[left:].startswith(ru * 2): left += 1
    right = 0
    while right < min(6, len(ref)) and not ref[:len(ref) - right].endswith(ru * 2): right += 1
    tr = subprocess.run(["bcftools", "view", "-H", "-r", f"{c}:{p}-{end}", TRUTH], capture_output=True, text=True).stdout.splitlines()
    trecs = []
    for l in tr:
        f = l.split("\t"); trecs.append(T.VcfRecord(f[0], int(f[1]), f[3], f[4], 0.0, "", (f[9],)))
    gts = [r.genotype_indices(0) for r in trecs]
    if any(g is None for g in gts): continue
    first = p - 50
    seq = subprocess.run(["samtools", "faidx", REF, f"{c}:{first}-{end + 50}"], capture_output=True, text=True).stdout.split("\n", 1)[1].replace("\n", "").upper()
    if trecs:
        pairs = T.haplotype_pairs(trecs, gts, first, seq, all("|" in r.samples[0] for r in trecs), (p, end), True)
        if not pairs: continue
        thaps = {h for pr in pairs for h in pr}
    else:
        thaps = {ref.upper()}
    for a in called:
        s = alts[a - 1]
        for side, n in (("left", left), ("right", right)):
            if n == 0: continue
            fa = s[:n] if side == "left" else s[-n:]
            fr = ref[:n] if side == "left" else ref[-n:]
            if fa == fr: continue
            ok = any((h[:n] if side == "left" else h[-n:]) == fa for h in thaps)
            # does the changed flank base next to the run equal the run's base (run read through)?
            nb = fa[-1] if side == "left" else fa[0]
            rb = fr[-1] if side == "left" else fr[0]
            runlike = (len(ru) == 1 and nb == ru and rb != ru)
            key = ("flank change in truth" if ok else "flank change NOT in truth", side, "next base becomes run base" if runlike else "other position or base")
            c_[key] += 1
            if not ok and len(examples) < 0: examples.append(line)
    c_["records"] += 1
for k, v in sorted(c_.items(), key=str): print(v, k)
