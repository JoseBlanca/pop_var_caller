#!/usr/bin/env bash
# psp_measure.sh <arm> <pvc> <dataset: hg30|hg300|tomato> [ENV=VAL...]: write psps, then count observations.
set -euo pipefail
W=/Users/jose/devel/pop_var_caller-cq-fix-a-window
D=/Users/jose/devel/pop_var_caller/benchmarks
arm=$1; pvc=$2; ds=$3; shift 3
out=$W/tmp/psp/$ds/$arm; mkdir -p $out $W/tmp/pvc_tmp
case $ds in
  hg30) ref=$W/tmp/hg002/typing/GRCh38.fna; cat=$W/tmp/catalog/grch38.repeats.parquet; bed=$W/tmp/hg002/regions.bed; aln=($D/ssr_hg002/bam/30x/HG002_TR_v1.0.1_Tier_30x.bam); extra=(--call-satellites);;
  hg300) ref=$W/tmp/hg002/typing/GRCh38.fna; cat=$W/tmp/catalog/grch38.repeats.parquet; bed=$W/tmp/psp/hg300.bed; [ -s $bed ] || awk '$1=="chr20"' $W/tmp/hg002/regions.bed > $bed; aln=($D/ssr_hg002/bam/300x/HG002_TR_v1.0.1_Tier_300x.bam); extra=(--call-satellites);;
  tomato) ref=/Users/jose/genomes/s_lycopersicum/4.00/S_lycopersicum_chromosomes.4.00.fa; cat=$W/tmp/catalog/tomato.repeats.parquet; bed=$D/tomato1/regions.bed; aln=($D/tomato1/crams/*.bench.cram); extra=();;
esac
args=(); for a in "${aln[@]}"; do args+=(--alignment "$a"); done
env "$@" $pvc generate-psps --reference $ref --catalog $cat "${args[@]}" --regions $bed --output-dir $out ${extra[@]+"${extra[@]}"} --force --quiet
for p in $out/*.psp; do env "$@" $pvc dev inspect-psp --psp $p --regions $bed --quiet; done | uv run --quiet python $W/tmp/scripts/count_obs.py > $out/counts.txt
du -k $out/*.psp | awk '{s+=$1} END {print "psp_kb\t"s}' >> $out/counts.txt
cat $out/counts.txt
