#!/usr/bin/env bash
# hg002_run.sh <arm> <pvc> <depth> [ENV=VAL...]: call HG002 TR regions as the benchmark suite / fix-2 review did.
set -euo pipefail
W=/Users/jose/devel/pop_var_caller-cq-flank-handling
D=/Users/jose/devel/pop_var_caller/benchmarks
REF=/Users/jose/genomes/h_sapiens/gca_grch38/GCA_000001405.15_GRCh38_no_alt_plus_hs38d1_analysis_set.fna
arm=$1; pvc=$2; depth=$3; shift 3
out=$W/tmp/hg002/$arm/$depth; mkdir -p "$out" $W/tmp/pvc_tmp
[ -s "$W/tmp/hg002/regions.bed" ] || zcat < $D/ssr_hg002/regions/HG002_GRCh38_TandemRepeats_v1.0.1_Tier_50000_sort.bed.gz | cut -f1-3 > $W/tmp/hg002/regions.bed
env "$@" $pvc call-from-alignments --reference $REF --catalog $W/tmp/catalog/grch38.repeats.parquet \
  --alignment $D/ssr_hg002/bam/$depth/HG002_TR_v1.0.1_Tier_$depth.bam \
  --regions $W/tmp/hg002/regions.bed --output "$out/calls.vcf.gz" \
  --defaults --threads 2 --call-satellites --refine-genotypes off --force --quiet --tmp-dir $W/tmp/pvc_tmp
