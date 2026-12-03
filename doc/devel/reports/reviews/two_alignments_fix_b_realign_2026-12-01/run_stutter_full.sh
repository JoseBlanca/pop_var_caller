#!/usr/bin/env bash
# run_stutter_full.sh <arm> <pvc> [ENV=VAL ...]: the whole stuttering cohort (50 x 15x, the
# catalogue's), called at 2 threads and scored by the suite's scorer (benchmarks/suite/lib/stutter_score_callers.py).
set -euo pipefail
W=/Users/jose/devel/pop_var_caller-cq-fix-b-realign
S=/Users/jose/devel/pop_var_caller-cq-two-alignments-cases/tmp/two_alignments/stutter_pcr_50_15
arm=$1; pvc=$2; shift 2
out=$W/tmp/stutter/$arm; rm -rf $out; mkdir -p $out/view
args=(); for b in "$S"/bams/*.bam; do args+=(--alignment "$b"); done
env "$@" $pvc call-from-alignments --reference "$S/reference.fa" --catalog "$S/reference.fa.repeats.parquet" "${args[@]}" \
  --regions "$S/confident.bed" --defaults --threads 2 --output "$out/calls.vcf.gz" \
  --log "$out/pvc.log" --force --quiet --tmp-dir $W/tmp/pvc_tmp
for f in $S/*; do ln -s $f $out/view/; done
ln -s $out/calls.vcf.gz $out/view/pvc.vcf.gz
(cd $out && uv run --quiet --with pysam python $W/benchmarks/suite/lib/stutter_score_callers.py $out/view pvc=pvc.vcf.gz > score.log 2>&1)
ls $out/view | grep score
