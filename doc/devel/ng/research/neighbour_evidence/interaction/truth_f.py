"""Each sample's homozygote excess from its true genotypes, against the cohort's true allele
frequencies at biallelic SNPs: F = 1 - observed hets / expected hets (sum of 2pq).
usage: bcftools query -i 'TYPE="snp"' -m2 -M2 -f '[%GT\t]\n' truth | truth_f.py samples.txt"""
import sys
samples = open(sys.argv[1]).read().split()
obs = [0] * len(samples); exp = [0.0] * len(samples)
for line in sys.stdin:
    g = line.rstrip("\t\n").split("\t")
    d = [int(x[0]) + int(x[2]) for x in g]
    p = sum(d) / (2 * len(d))
    if p in (0, 1): continue
    e = 2 * p * (1 - p)
    for i, x in enumerate(d):
        obs[i] += x == 1; exp[i] += e
for s, o, e in zip(samples, obs, exp):
    print(f"{s}\t{1 - o / e:.4f}")
