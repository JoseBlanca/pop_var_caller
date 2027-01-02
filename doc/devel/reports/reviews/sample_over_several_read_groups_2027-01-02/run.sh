#!/bin/bash
# run.sh DATASET SPLIT [BIN] [TAG]: generate-psps once, then call with --defaults and with fitted parameters.
set -euo pipefail
W=/Users/jose/devel/pop_var_caller-lanes-het; B=/Users/jose/devel/pop_var_caller/benchmarks
ds=$1; k=$2; P=${3:-$W/target-host/release/pvc}; tag=${4:-base}
case $ds in
 hg*) R=$HOME/genomes/h_sapiens/gca_grch38/GCA_000001405.15_GRCh38_no_alt_plus_hs38d1_analysis_set.fna
      C=$W/tmp/ref/hg.parquet; BED=$B/human_genome_bottle/HG002_bench_azar_merged_1000.bed; X=--call-satellites;;
 *)   R=$HOME/genomes/s_lycopersicum/4.00/S_lycopersicum_chromosomes.4.00.fa
      C=$W/tmp/ref/tom.parquet; BED=$B/tomato1/regions.bed; X=;;
esac
O=$W/tmp/runs/$tag/$ds/$k; mkdir -p $O
[ -e $O/done ] && exit 0
export RAYON_NUM_THREADS=4
s=$SECONDS
$P generate-psps --quiet --reference $R --catalog $C --alignment $W/tmp/data/$ds/$k.bam --regions $BED --output-dir $O/psp --force $X > $O/gen.out 2>&1
p=$(ls $O/psp/*.psp)
$P estimate-parameters --quiet --reference $R --catalog $C --psp $p --output $O/p.toml --log $O/est.log --force --threads 4 > $O/est.out 2>&1
for m in def fit; do
 [ $m = def ] && a=--defaults || a="--parameters $O/p.toml"
 $P call-from-psps --quiet --reference $R --catalog $C --psp $p $a --output $O/$m.vcf.gz --log $O/$m.log --force --threads 4 > $O/$m.out 2>&1
 bcftools index -tf $O/$m.vcf.gz
done
touch $O/done; echo "$tag $ds $k $((SECONDS-s)) s $(bcftools view -H $O/def.vcf.gz | wc -l) $(bcftools view -H $O/fit.vcf.gz | wc -l)"
