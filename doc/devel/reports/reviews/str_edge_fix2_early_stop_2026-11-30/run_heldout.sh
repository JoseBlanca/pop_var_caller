#!/usr/bin/env bash
# run_heldout.sh <arm> <depth> [ENV=VAL ...]: one arm on the held-out HG002 set
# (heldout_regions.py; BAMs downsampled from benchmarks/human_genome_bottle's CRAM, seed 42).
set -euo pipefail
W=${W:-/Users/jose/devel/pop_var_caller-cq-fix2-early-stop}
arm=$1; depth=$2; shift 2
out=$W/tmp/heldout/$arm/$depth; mkdir -p "$out"; : > "$out/fix2.log"
env "$@" PVC_FIX2_LOG="$out/fix2.log" ${PVC:-$W/target-host/profiling/pvc} call-from-alignments \
  --reference /Users/jose/genomes/h_sapiens/gca_grch38/GCA_000001405.15_GRCh38_no_alt_plus_hs38d1_analysis_set.fna \
  --catalog $W/tmp/catalog/grch38.repeats.parquet \
  --alignment $W/tmp/heldout/hg002_$depth.bam --regions $W/tmp/heldout/regions.bed \
  --output "$out/calls.vcf.gz" --defaults --threads 4 --call-satellites --refine-genotypes off \
  --force --quiet --tmp-dir $W/tmp/pvc_tmp
