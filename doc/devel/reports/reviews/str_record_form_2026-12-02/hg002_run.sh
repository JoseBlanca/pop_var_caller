#!/usr/bin/env bash
# hg002_run.sh <arm> <pvc> <depth>: HG002 TR regions called as the fix A reports did.
set -euo pipefail
W=/Users/jose/devel/pop_var_caller-cq-str-record-form
A=/Users/jose/devel/pop_var_caller-cq-fix-a-window
D=/Users/jose/devel/pop_var_caller/benchmarks
REF=/Users/jose/genomes/h_sapiens/gca_grch38/GCA_000001405.15_GRCh38_no_alt_plus_hs38d1_analysis_set.fna
arm=$1; pvc=$2; depth=$3
out=$W/tmp/srf/hg002/$arm/$depth; mkdir -p "$out" $W/tmp/pvc_tmp
$pvc call-from-alignments --reference $REF --catalog $A/tmp/catalog/grch38.repeats.parquet \
  --alignment $D/ssr_hg002/bam/$depth/HG002_TR_v1.0.1_Tier_$depth.bam \
  --regions $A/tmp/hg002/regions.bed --output "$out/calls.vcf.gz" \
  --defaults --threads 2 --call-satellites --refine-genotypes off --force --quiet --tmp-dir $W/tmp/pvc_tmp
