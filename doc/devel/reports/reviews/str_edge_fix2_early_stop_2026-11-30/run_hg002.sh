#!/usr/bin/env bash
# usage: run_hg002.sh <arm-name> <depth> [ENV=VAL ...]   (arm env passed through `env`)
set -euo pipefail
W=${W:-/Users/jose/devel/pop_var_caller-cq-fix2-early-stop}  # outputs go under $W/tmp; catalogs are expected in $W/tmp/catalog (copies of the gate's, made by `pvc repeat-catalog`)
D=/Users/jose/devel/pop_var_caller/benchmarks
arm=$1; depth=$2; shift 2
out=$W/tmp/hg002/$arm/$depth
mkdir -p "$out"
[ -s "$W/tmp/hg002/regions.bed" ] || zcat < $D/ssr_hg002/regions/HG002_GRCh38_TandemRepeats_v1.0.1_Tier_50000_sort.bed.gz | cut -f1-3 > $W/tmp/hg002/regions.bed
: > "$out/fix2.log"
env "$@" PVC_FIX2_LOG="$out/fix2.log" ${PVC:-$W/target-host/profiling/pvc} call-from-alignments \
  --reference /Users/jose/genomes/h_sapiens/gca_grch38/GCA_000001405.15_GRCh38_no_alt_plus_hs38d1_analysis_set.fna --catalog $W/tmp/catalog/grch38.repeats.parquet \
  --alignment $D/ssr_hg002/bam/$depth/HG002_TR_v1.0.1_Tier_$depth.bam \
  --regions $W/tmp/hg002/regions.bed --output "$out/calls.vcf.gz" \
  --defaults --threads 4 --call-satellites --refine-genotypes off --force --quiet --tmp-dir $W/tmp/pvc_tmp
