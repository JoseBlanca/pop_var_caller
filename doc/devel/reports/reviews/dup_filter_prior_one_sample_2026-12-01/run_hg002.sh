#!/usr/bin/env bash
# Call HG002 over the 1,000 GIAB-confident intervals (5.08 Mb) at 5x, 10x and 30x with the
# duplication filter tagging instead of dropping, and classify every call against GIAB v4.2.1.
# The downsampling, the pvc command and the classifier are the read-linkage study's
# (doc/devel/reports/reviews/read_linkage_false_calls_2026-12-01/run_hg002.sh on branch
# code-quality), so the same records come out; only --threads differs (3 here, 4 there), which
# pvc's output does not depend on.
#
# usage: run_hg002.sh <depth>...      e.g. run_hg002.sh 5x 10x 30x
# Outputs go under $W/tmp/hg002/<depth>/.
set -euo pipefail
W=${W:-/Users/jose/devel/pop_var_caller-cq-dup-prior}
D=/Users/jose/devel/pop_var_caller/benchmarks
S=$(cd "$(dirname "$0")" && pwd)
REF=/Users/jose/genomes/h_sapiens/gca_grch38/GCA_000001405.15_GRCh38_no_alt_plus_hs38d1_analysis_set.fna
FULL=$D/human_genome_bottle/crams/HG002_reads_selected_1000_rg.cram
REGIONS=$D/human_genome_bottle/HG002_bench_azar_merged_1000.bed
TRUTH=$D/giab/all_bench_regions/vcfs/HG002_GRCh38_1_22_v4.2.1_benchmark.vcf.gz
CONF=$D/giab/all_bench_regions/bed/HG002_GRCh38_1_22_v4.2.1_benchmark_noinconsistent.bed
CATALOG=${CATALOG:-$W/tmp/catalog/grch38.repeats.parquet}
PVC=${PVC:-$W/target/release/pvc}
T=$W/tmp/hg002
mkdir -p "$T" "$W/tmp/pvc_tmp"

if [ ! -s "$T/mean_depth.txt" ]; then
  samtools depth -a -b "$REGIONS" --reference "$REF" "$FULL" \
    | awk '{t+=$3; n++} END {printf "%.3f\n", t/n}' > "$T/mean_depth.txt"
fi
mean=$(cat "$T/mean_depth.txt")

for depth in "$@"; do
  out=$T/$depth
  mkdir -p "$out"
  bam=$out/HG002.$depth.seed42.bam
  if [ ! -s "$bam" ]; then
    frac=$(awk -v d="${depth%x}" -v m="$mean" 'BEGIN {f=d/m; if (f>1) f=1; printf "%.6f", f}')
    samtools view -@ 3 -b --reference "$REF" -s "42${frac#0}" -o "$bam" "$FULL"
    samtools index "$bam"
  fi
  if [ ! -s "$out/calls.vcf.gz" ]; then
    "$PVC" call-from-alignments --reference "$REF" --catalog "$CATALOG" \
      --alignment "$bam" --regions "$REGIONS" --output "$out/calls.vcf.gz" \
      --defaults --threads 3 --call-satellites --hidden-dup-tag --force --quiet \
      --tmp-dir "$W/tmp/pvc_tmp"
  fi
  if [ ! -s "$out/classified.tsv" ]; then
    uv run --quiet --with pysam python "$S/classify_calls.py" --ref "$REF" --truth "$TRUTH" \
      --confident "$CONF" --regions "$REGIONS" --calls "$out/calls.vcf.gz" \
      --out "$out/classified.tsv"
  fi
done
