#!/usr/bin/env bash
# run_stutter.sh <arm> [ENV=VAL ...]: the 50 x 15x stuttering cohort (simulated in the
# cq-str-edge-fixes worktree, examples/ng_str_stutter_benchmark.rs design=pcr), called as it was there.
set -euo pipefail
W=${W:-/Users/jose/devel/pop_var_caller-cq-fix2-early-stop}  # outputs go under $W/tmp; catalogs are expected in $W/tmp/catalog (copies of the gate's, made by `pvc repeat-catalog`)
S=${STUTTER_DIR:-/Users/jose/devel/pop_var_caller-cq-str-edge-fixes/tmp/stutter/pcr_50_15}
arm=$1; shift
out=$W/tmp/stutter/$arm; mkdir -p "$out"; : > "$out/fix2.log"
args=(); for b in "$S"/bams/*.bam; do args+=(--alignment "$b"); done
env "$@" PVC_FIX2_LOG="$out/fix2.log" ${PVC:-$W/target-host/profiling/pvc} call-from-alignments \
  --reference "$S/reference.fa" --catalog "$S/reference.fa.repeats.parquet" "${args[@]}" \
  --regions "$S/confident.bed" --defaults --threads 4 --output "$out/calls.vcf" \
  --log "$out/pvc.log" --force --quiet --tmp-dir $W/tmp/pvc_tmp
