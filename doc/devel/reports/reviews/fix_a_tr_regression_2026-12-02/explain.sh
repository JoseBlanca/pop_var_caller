#!/usr/bin/env bash
# explain.sh <name> <contig> <tract_start_bed> <tract_end> [depth]: run pvc before/after fix A on the
# GIAB region holding the tract, with --explain-loci over the tract +-30.
set -euo pipefail
name=$1; c=$2; s=$3; e=$4; depth=${5:-30x}
R=$HOME/pop_var_caller/benchmark_results
H=$HOME/pop_var_caller/tmp/fixA_diag/explain/$name; mkdir -p $H
awk -v c=$c -v s=$s -v e=$e '$1==c && $2<e+30 && $3>s-30' $R/inputs/hg002_tr/regions/regions.bed > $H/region.bed
[ -s $H/region.bed ] || { echo "no region"; exit 1; }
printf "%s\t%d\t%d\n" $c $((s-30)) $((e+30)) > $H/explain.bed
for side in before after; do
  if [ $side = before ]; then B=$HOME/pop_var_caller-bench-bisect; CAT=$B/benchmark_results/pvc/5bdce6f4/catalogs/GRCh38/GRCh38.repeats.parquet
  else B=$HOME/pop_var_caller-bench-bisect2; CAT=$B/benchmark_results/pvc/8e512229/catalogs/GRCh38/GRCh38.repeats.parquet; fi
  $B/target-container/release/pvc call-from-alignments --reference $R/inputs/giab/reference/GCA_000001405.15_GRCh38_no_alt_plus_hs38d1_analysis_set.fna \
    --catalog $CAT --alignment $R/inputs/giab/alignments/hg002_tr/HG002/HG002.$depth.seed42.bam --regions $H/region.bed \
    --defaults --call-satellites --refine-genotypes off --threads 2 --output $H/$side.vcf.gz --log $H/$side.log --force \
    --explain-loci $H/explain.bed $H/$side.explain.tsv > /dev/null 2>&1 || echo "$side failed"
done
echo "== region $(cat $H/region.bed)"
for side in before after; do echo "-- $side"; zcat $H/$side.vcf.gz | grep -v "^#" | cut -f1,2,4,5,6,10 | awk -v s=$s -v e=$e '$2>s-40 && $2<e+30' || true; done
