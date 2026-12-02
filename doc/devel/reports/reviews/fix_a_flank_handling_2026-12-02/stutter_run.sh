#!/usr/bin/env bash
# stutter_run.sh <arm> <pvc>: the 50 x 15x stuttering cohort (catalogue's copy), called and scored.
set -euo pipefail
W=/Users/jose/devel/pop_var_caller-cq-flank-handling
S=/Users/jose/devel/pop_var_caller-cq-two-alignments-cases/tmp/two_alignments/stutter_pcr_50_15
arm=$1; pvc=$2
out=$W/tmp/stutter/$arm; mkdir -p $out/view $W/tmp/pvc_tmp
args=(); for b in "$S"/bams/*.bam; do args+=(--alignment "$b"); done
$pvc call-from-alignments --reference "$S/reference.fa" --catalog "$S/reference.fa.repeats.parquet" "${args[@]}" \
  --regions "$S/confident.bed" --defaults --threads 2 --output "$out/calls.vcf.gz" --force --quiet --tmp-dir $W/tmp/pvc_tmp
for f in "$S"/*; do b=$(basename $f); [[ $b == *.fastq.gz || $b == bams || $b == logs ]] && continue; ln -sf $f $out/view/$b; done
ln -sf $out/calls.vcf.gz $out/view/pvc.vcf.gz
(cd $W && uv run --quiet --with pysam --with numpy python benchmarks/suite/lib/stutter_score_callers.py $out/view pvc=pvc.vcf.gz) > $out/score.log 2>&1 || { tail -5 $out/score.log; exit 1; }
tail -30 $out/score.log
