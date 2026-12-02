#!/usr/bin/env bash
# explain_after.sh <contig> <start> <end>: fix A's binary with --explain-loci on the GIAB region of one tract.
set -uo pipefail
c=$1; s=$2; e=$3; depth=30x
R=$HOME/pop_var_caller/benchmark_results
H=$HOME/pop_var_caller/tmp/fixA_diag/explain_all/${c}_${s}; mkdir -p $H
[ -s $H/after.explain.tsv ] && exit 0
awk -v c=$c -v s=$s -v e=$e '$1==c && $2<e+30 && $3>s-30' $R/inputs/hg002_tr/regions/regions.bed > $H/region.bed
printf "%s\t%d\t%d\n" $c $((s-30)) $((e+30)) > $H/explain.bed
B=$HOME/pop_var_caller-bench-bisect2; CAT=$B/benchmark_results/pvc/8e512229/catalogs/GRCh38/GRCh38.repeats.parquet
$B/target-container/release/pvc call-from-alignments --reference $R/inputs/giab/reference/GCA_000001405.15_GRCh38_no_alt_plus_hs38d1_analysis_set.fna \
  --catalog $CAT --alignment $R/inputs/giab/alignments/hg002_tr/HG002/HG002.$depth.seed42.bam --regions $H/region.bed \
  --defaults --call-satellites --refine-genotypes off --threads 1 --output $H/after.vcf.gz --log $H/after.log --force \
  --explain-loci $H/explain.bed $H/after.explain.tsv > /dev/null 2>&1 || echo "failed $c $s"
