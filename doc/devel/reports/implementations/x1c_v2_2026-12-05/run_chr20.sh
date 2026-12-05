#!/bin/bash
# Whole chr20 at 30x: call and score with vcfeval (genotype match), as
# scripts/research/dv_gap_longrep/score_chr20.sh on branch dvgap-longrep does.
# usage: run_chr20.sh <arm: base|x1c>
set -euo pipefail
arm=$1
W=/Users/jose/devel/pop_var_caller-x1c-v2
IN=/Users/jose/devel/pop_var_caller-dvgap-longrep/tmp/rick/chr20
REF=$HOME/genomes/h_sapiens/gca_grch38/GCA_000001405.15_GRCh38_no_alt_plus_hs38d1_analysis_set.fna
RTG=/Users/jose/devel/pop_var_caller/tmp/tools/rtg-tools-3.13/RTG.jar
out=$W/tmp/x1c/chr20/$arm
mkdir -p $out
if [ ! -s $out/calls.vcf.gz ]; then
  /usr/bin/time -l $W/tmp/x1c/bin/pvc-$arm call-from-alignments --reference $REF --catalog $W/tmp/x1c/catalog/GRCh38.repeats.parquet \
    --alignment $IN/HG002.30x.seed42.bam --regions $IN/calling.bed --defaults --call-satellites \
    --threads 4 --output $out/calls.vcf.gz --log $out/pvc.log --force --quiet 2> $out/time.txt
fi
bcftools view --no-version -s HG002 -f PASS,. $out/calls.vcf.gz | bcftools view --no-version -c 1 -Oz -o $out/prepared.vcf.gz && bcftools index -f -t $out/prepared.vcf.gz
/opt/homebrew/opt/openjdk/bin/java -Xmx6g -jar $RTG vcfeval -b $IN/truth.vcf.gz -c $out/prepared.vcf.gz -t ${REF%.fna}.sdf -e $IN/confident.bed \
  -o $out/vcfeval_genotype_$(date +%s) --ref-overlap --vcf-score-field QUAL -T 4 --sample HG002,HG002 > /dev/null
d=$(ls -d $out/vcfeval_genotype_* | tail -1)
ln -sfn $d $out/vcfeval_genotype
echo "$arm chr20 30x | $(uv run --no-project python $W/tmp/x1c/roc_counts.py $out)" | tee $out/summary.txt
