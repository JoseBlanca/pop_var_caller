#!/usr/bin/env bash
# The stuttering benchmark's 50-sample, 15-reads-a-position cohort (design `pcr`, the simulator's
# default seed 20261009), simulated and mapped exactly as scripts/ng_str_stutter_benchmark.sh does
# it (minimap2 -ax sr, one read group a sample), without that script's other callers. This is the
# cohort in which chr1:813,131 was found (doc/devel/reports/reviews/str_edge_fix2_early_stop_2026-11-30.md §1).
#
#   make_stutter_cohort.sh <out-dir> <simulator binary> <pvc binary>
#
# Needs minimap2 and samtools on the PATH. About 15 minutes at 4 threads on the laptop.
set -euo pipefail
out=${1:?out dir}; sim=${2:?simulator}; pvc=${3:?pvc}
threads=${THREADS:-4}
mkdir -p "$out/bams"
if [[ ! -f "$out/simulate.done" ]]; then
  "$sim" "$out" design=pcr samples=50 depth=15 threads="$threads" > "$out/simulate.log"
  samtools faidx "$out/reference.fa"
  touch "$out/simulate.done"
fi
for r1 in "$out"/*_R1.fastq.gz; do
  [[ -e "$r1" ]] || break
  s=$(basename "$r1" _R1.fastq.gz)
  minimap2 -ax sr -t "$threads" -R "@RG\tID:$s\tSM:$s\tLB:$s\tPL:ILLUMINA" "$out/reference.fa" \
      "$r1" "$out/${s}_R2.fastq.gz" 2>> "$out/minimap2.log" \
    | samtools sort -@ "$threads" -o "$out/bams/$s.bam" - 2>> "$out/samtools.log"
  samtools index "$out/bams/$s.bam"
  rm -f "$r1" "$out/${s}_R2.fastq.gz"
done
[[ -s "$out/reference.fa.repeats.parquet" ]] || \
  "$pvc" repeat-catalog --reference "$out/reference.fa" --output "$out/reference.fa.repeats.parquet" \
    > "$out/catalog.log" 2>&1
echo "done: $out"
