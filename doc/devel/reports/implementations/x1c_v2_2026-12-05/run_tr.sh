#!/bin/bash
# HG002 tandem-repeat benchmark: call, score with vcfeval (genotype), score tracts.
# usage: run_tr.sh <arm: base|x1c> <depth: 5x|10x|30x>
set -euo pipefail
arm=$1; depth=$2
W=/Users/jose/devel/pop_var_caller-x1c-v2
DATA=/Users/jose/devel/pop_var_caller/tmp/dv_gap/data
REF=$HOME/genomes/h_sapiens/gca_grch38/GCA_000001405.15_GRCh38_no_alt_plus_hs38d1_analysis_set.fna
SDF=${REF%.fna}.sdf
RTG=/Users/jose/devel/pop_var_caller/tmp/tools/rtg-tools-3.13/RTG.jar
CAT=$W/tmp/x1c/catalog/GRCh38.repeats.parquet
PVC=$W/tmp/x1c/bin/pvc-$arm
out=$W/tmp/x1c/runs/$arm/$depth
mkdir -p $out
if [ ! -s $out/calls.vcf.gz ]; then
  /usr/bin/time -l $PVC call-from-alignments --reference $REF --catalog $CAT \
    --alignment $DATA/bam/HG002.$depth.seed42.bam --regions $DATA/regions/regions.bed --defaults --call-satellites \
    --threads 4 --output $out/calls.vcf.gz --log $out/pvc.log --force --quiet 2> $out/time.txt
fi
bcftools view --no-version -s HG002 -f PASS,. $out/calls.vcf.gz | bcftools view --no-version -c 1 -Oz -o $out/prepared.vcf.gz && bcftools index -f -t $out/prepared.vcf.gz
rm -rf $out/vcfeval_genotype
/opt/homebrew/opt/openjdk/bin/java -Xmx6g -jar $RTG vcfeval -b $DATA/truth/hg002_tr/truth.vcf.gz -c $out/prepared.vcf.gz -t $SDF -e $DATA/regions/regions.bed \
  -o $out/vcfeval_genotype --ref-overlap --vcf-score-field QUAL -T 4 --sample HG002,HG002 > /dev/null
uv run --no-project python $W/tmp/x1c/roc_counts.py $out > $out/score.txt
# Tracts
t=$out/tracts; mkdir -p $t
uv run --no-project --with pysam --with numpy python $W/benchmarks/lib/tract_qual_experiment.py --reference $REF --truth $DATA/truth/hg002_tr/truth.vcf.gz \
  --query $out/calls.vcf.gz --confident-bed $DATA/regions/regions.bed --tract-bed /Users/jose/devel/pop_var_caller/tmp/dv_gap/dvgap-evidence/tracts.bed \
  --arm pvc_defaults --ground hg002_tr --depth $depth --sample HG002 --calibration-out $t/calibration.tsv --sweep-out $t/sweep.tsv \
  --genotype-out $t/genotype.tsv --verdicts-out $t/verdicts.tsv --genotype-sample HG002 --truth-errors $W/benchmarks/suite/data/hg002_tr/truth_errors.tsv --tract-readout covering > $t/log.txt 2>&1
f12=$(uv run --no-project python /Users/jose/devel/pop_var_caller/tmp/dv_gap/dvgap-evidence/scripts/fp_gt_kinds.py $out | awk '$2=="called" && $3=="1/2"{s+=$NF} END{print s+0}')
tr=$(awk -F'\t' 'NR>1 && $5!="flagged_truth_error"{r+=$8; h+=$19} END{print "tracts_right="r" het_for_hom="h}' $t/genotype.tsv)
echo "$arm $depth | $(cat $out/score.txt) | false_1/2=$f12 | $tr" | tee $out/summary.txt
