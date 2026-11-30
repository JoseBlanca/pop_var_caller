#!/usr/bin/env bash
# run_tomato.sh <arm> [ENV=VAL ...]: the 63 tomato accessions (no BAQ) over the 80 benchmark regions.
set -euo pipefail
W=${W:-/Users/jose/devel/pop_var_caller-cq-fix2-early-stop}  # outputs go under $W/tmp; catalogs are expected in $W/tmp/catalog (copies of the gate's, made by `pvc repeat-catalog`)
C=/Users/jose/devel/pop_var_caller/benchmarks/tomato1/crams
arm=$1; shift
out=$W/tmp/tomato/$arm; mkdir -p "$out"; : > "$out/fix2.log"
args=(); for b in "$C"/*.cram; do args+=(--alignment "$b"); done
env "$@" PVC_FIX2_LOG="$out/fix2.log" ${PVC:-$W/target-host/profiling/pvc} call-from-alignments \
  --reference /Users/jose/genomes/s_lycopersicum/4.00/S_lycopersicum_chromosomes.4.00.fa \
  --catalog $W/tmp/catalog/tomato.repeats.parquet "${args[@]}" \
  --regions /Users/jose/devel/pop_var_caller/benchmarks/tomato1/regions.bed --defaults --threads 4 \
  --output "$out/calls.vcf.gz" --log "$out/pvc.log" --force --quiet --tmp-dir $W/tmp/pvc_tmp
