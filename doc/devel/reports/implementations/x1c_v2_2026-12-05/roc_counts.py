"""F1, false calls and missed truth variants from a vcfeval output directory (unfiltered row)."""
import gzip
import sys

out = sys.argv[1]
res = []
for cls, f in (("SNP", "snp_roc.tsv.gz"), ("indel", "non_snp_roc.tsv.gz")):
    tot = None
    last = None
    for line in gzip.open(f"{out}/vcfeval_genotype/{f}", "rt"):
        if line.startswith("#total baseline variants:"):
            tot = int(line.split(":")[1])
        elif not line.startswith("#") and line.strip():
            last = line.split()
    res.append(f"{cls}: F1 {float(last[-1]):.4f} false {int(float(last[2]))} missed {tot - int(float(last[1]))}")
print(" | ".join(res))
