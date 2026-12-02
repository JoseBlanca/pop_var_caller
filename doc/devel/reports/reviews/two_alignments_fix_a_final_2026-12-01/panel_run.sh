#!/usr/bin/env bash
# panel_run.sh <arm> <pvc> <sample> <depth>: one GIAB 100-region panel sample called with the hidden-duplication
# filter tagging (--defaults --hidden-dup-tag), 2 threads. Output tmp/final/panel/<arm>/<sample>_<depth>/.
set -euo pipefail
W=/Users/jose/devel/pop_var_caller-cq-fix-a-window
G=/Users/jose/devel/pop_var_caller/benchmarks/giab
REF=/Users/jose/genomes/h_sapiens/gca_grch38/GCA_000001405.15_GRCh38_no_alt_plus_hs38d1_analysis_set.fna
arm=$1; pvc=$2; s=$3; d=$4
case $d in 300x) case $s in HG002) bam=$G/per_sample/bam/300x/HG002_reads_selected_100_rg.cram;; *) bam=$G/per_sample/bam/300x/${s}_bench_azar_merged_100.sorted.m5.bam;; esac;;
  *) bam=$G/per_sample/bam/$d/$s.$d.seed42.bam;; esac
out=$W/tmp/final/panel/$arm/${s}_$d; mkdir -p $out $W/tmp/pvc_tmp
[ -s $out/calls.vcf.gz ] || $pvc call-from-alignments --reference $REF --catalog $W/tmp/catalog/grch38.repeats.parquet \
  --alignment $bam --regions $G/per_sample/bed/${s}_bench_azar_merged_100.bed --output $out/calls.vcf.gz \
  --defaults --hidden-dup-tag --threads 2 --force --quiet --tmp-dir $W/tmp/pvc_tmp
