"""For each tract in a list, print reference, truth/old/new records and the haplotype pairs
each side spells over the covering readout. Runs on rick next to the scorer copy."""
import subprocess, sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import tract_qual_experiment as T
R = os.path.expanduser("~/pop_var_caller/benchmark_results")
REF = f"{R}/inputs/giab/reference/GCA_000001405.15_GRCh38_no_alt_plus_hs38d1_analysis_set.fna"
TRUTH = f"{R}/inputs/giab/cut/hg002_tr/truth.vcf.gz"
depth = sys.argv[2] if len(sys.argv) > 2 else "30x"
Q = {"old": f"{os.path.dirname(os.path.abspath(__file__))}/calls/d589b239_{depth}.vcf.gz",
     "new": f"{os.path.dirname(os.path.abspath(__file__))}/calls/9486bc6f_{depth}.vcf.gz"}
PAD = T.GENOTYPE_FETCH_PAD
def recs(path, c, a, b):
    out = subprocess.run(["bcftools", "view", "-H", "-r", f"{c}:{a}-{b}", path], capture_output=True, text=True).stdout
    rs = []
    for line in out.splitlines():
        f = line.split("\t")
        rs.append(T.VcfRecord(f[0], int(f[1]), f[3], f[4], float(f[5]) if f[5] != "." else 0.0, f[7], tuple(f[9:10]), ) if False else (f, T.VcfRecord(f[0], int(f[1]), f[3], f[4], float(f[5]) if f[5] != "." else 0.0, f[7], (":".join(f[9].split(":")),))))
    return rs
def fmt(f):
    keys = f[8].split(":"); vals = f[9].split(":"); d = dict(zip(keys, vals))
    return f"{f[1]} {f[3]}>{f[4]} GT={d.get('GT')} AD={d.get('AD')} DP={d.get('DP')} Q={f[5]}"
def main():
  for line in open(sys.argv[1]):
      if line.startswith("contig"): continue
      c, s, e = line.split("\t")[:3]; s, e = int(s), int(e)
      first = max(1, s + 1 - PAD)
      seq = subprocess.run(["samtools", "faidx", REF, f"{c}:{first}-{e + PAD}"], capture_output=True, text=True).stdout.split("\n", 1)[1].replace("\n", "").upper()
      print(f"### {line.strip()}")
      print(f"  ref {c}:{s-14}-{e+15}  {seq[s-15-first+1: s-first+1].lower()}{seq[s+1-first:e+1-first]}{seq[e+1-first:e+16-first].lower()}")
      sides = {"truth": recs(TRUTH, c, s - 10, e + 10)}
      for k, p in Q.items(): sides[k] = recs(p, c, s - 10, e + 10)
      allrecs = [r for v in sides.values() for _, r in v]
      readout = T.covering_readout((s + 1, e), allrecs, first, seq)
      for k, v in sides.items():
          for f, _ in v: print(f"  {k:5} {fmt(f)}")
          rr = [r for _, r in v]
          gts = [r.genotype_indices(0) for r in rr]
          if rr and all(g is not None for g in gts):
              pairs = T.haplotype_pairs(rr, gts, first, seq, k == "truth" and all("|" in r.samples[0].split(":")[0] for r in rr), readout, True)
              if pairs:
                  p = sorted(pairs)[0]
                  print(f"  {k:5} haps over {readout[0]}-{readout[1]}: {' / '.join(p)}" + (f"  (+{len(pairs)-1} more)" if len(pairs) > 1 else ""))

if __name__ == '__main__':
    main()
