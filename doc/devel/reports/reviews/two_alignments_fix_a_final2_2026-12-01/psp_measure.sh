#!/usr/bin/env bash
# psp_measure.sh <arm> <pvc> <hg30|tomato>: fix A's psp_measure.sh (same inputs and outputs under
# tmp/psp/<dataset>/<arm>/), counting with count_obs_unknown.py beside this script.
set -euo pipefail
W=/Users/jose/devel/pop_var_caller-cq-fix-a-window
D=/Users/jose/devel/pop_var_caller/benchmarks
H=$(cd "$(dirname "$0")" && pwd)
arm=$1; pvc=$2; ds=$3
out=$W/tmp/psp/$ds/$arm; mkdir -p $out
case $ds in
  hg30) ref=$W/tmp/hg002/typing/GRCh38.fna; cat=$W/tmp/catalog/grch38.repeats.parquet; bed=$W/tmp/hg002/regions.bed; aln=($D/ssr_hg002/bam/30x/HG002_TR_v1.0.1_Tier_30x.bam); extra=(--call-satellites);;
  tomato) ref=/Users/jose/genomes/s_lycopersicum/4.00/S_lycopersicum_chromosomes.4.00.fa; cat=$W/tmp/catalog/tomato.repeats.parquet; bed=$D/tomato1/regions.bed; aln=($D/tomato1/crams/*.bench.cram); extra=();;
esac
args=(); for a in "${aln[@]}"; do args+=(--alignment "$a"); done
ls $out/*.psp >/dev/null 2>&1 || $pvc generate-psps --reference $ref --catalog $cat "${args[@]}" --regions $bed --output-dir $out ${extra[@]+"${extra[@]}"} --force --quiet
for p in $out/*.psp; do $pvc dev inspect-psp --psp $p --regions $bed --quiet; done | uv run --quiet python $H/count_obs_unknown.py > $out/counts_unknown.txt
du -k $out/*.psp | awk '{s+=$1} END {print "psp_kb\t"s}' >> $out/counts_unknown.txt
cat $out/counts_unknown.txt
