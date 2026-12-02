#!/usr/bin/env bash
# run_explain.sh <pvc> <label> <depth> [bed]: call the benchmark regions overlapping bed with explain.
set -euo pipefail
N=/Users/jose/devel/pop_var_caller-cq-flank-handling; D=/Users/jose/devel/pop_var_caller/benchmarks
REF=/Users/jose/genomes/h_sapiens/gca_grch38/GCA_000001405.15_GRCh38_no_alt_plus_hs38d1_analysis_set.fna
pvc=$1; lab=$2; dep=$3; bed=${4:-$N/tmp/explain/sites_regions.bed}
cd $N/tmp/explain
$pvc call-from-alignments --reference $REF --catalog $N/tmp/catalog/grch38.repeats.parquet \
  --alignment $D/ssr_hg002/bam/$dep/HG002_TR_v1.0.1_Tier_$dep.bam --regions $bed --output $lab.$dep.vcf.gz \
  --defaults --threads 2 --call-satellites --refine-genotypes off --force --quiet --tmp-dir $N/tmp/pvc_tmp \
  --explain-loci $bed $lab.$dep.explain.tsv
