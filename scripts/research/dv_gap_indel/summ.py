import gzip, sys, os
s = sys.argv[1]
out = []
for cls, f in (("SNP", "snp_roc.tsv.gz"), ("indel", "non_snp_roc.tsv.gz")):
    total = None; last = None; hdr = None
    with gzip.open(os.path.join(s, "vcfeval_genotype", f), "rt") as fh:
        for l in fh:
            if l.startswith("#total baseline variants:"):
                total = int(l.split(":")[1])
            elif l.startswith("#score"):
                hdr = l[1:].split()
            elif not l.startswith("#") and l.strip():
                last = dict(zip(hdr, l.split()))
    out.append(f"{cls} F1 {float(last['f_measure']):.4f} false {int(float(last['false_positives']))} "
               f"missed {total - int(float(last['true_positives_baseline']))}")
g = os.path.join(s, "tract", "genotype.tsv")
tot = {}
with open(g) as fh:
    h = fh.readline().rstrip("\n").split("\t")
    for l in fh:
        r = dict(zip(h, l.rstrip("\n").split("\t")))
        if r["period_class"] in ("homopolymer", "period2plus"):
            for k in ("tracts_truth_calls", "genotype_right", "called_hom_truth_het", "called_het_truth_hom", "wrong_some_other_way", "truth_allele_never_offered", "no_call"):
                tot[k] = tot.get(k, 0) + int(r[k])
out.append(f"tracts right {tot['genotype_right']} of {tot['tracts_truth_calls']} (hom-for-het {tot['called_hom_truth_het']}, het-for-hom {tot['called_het_truth_hom']}, other {tot['wrong_some_other_way']}, never-offered {tot['truth_allele_never_offered']})")
print(" | ".join(out))
