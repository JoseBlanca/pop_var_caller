#!/usr/bin/env bash
# usage: runscore.sh <label> <depth> [pvc binary] [extra pvc args...]
# Runs pvc on the hg002_tr BAM at <depth>, scores SNP/indel with vcfeval (genotype) and tracts.
set -euo pipefail
W=/Users/jose/devel/pop_var_caller-dvgap-indel
T=$W/tmp
DATA=/Users/jose/devel/pop_var_caller/tmp/dv_gap/data
G=/Users/jose/genomes/h_sapiens/gca_grch38/GCA_000001405.15_GRCh38_no_alt_plus_hs38d1_analysis_set.fna
label=$1; depth=$2; bin=${3:-$W/target/release/pvc}; shift 3 || shift $#
out=$T/runs/$label/$depth
mkdir -p "$out"
if [[ ! -s $out/calls.vcf.gz ]]; then
  "$bin" call-from-alignments --reference "$G" --catalog $DATA/tracts/reference/GRCh38.fna.repeats.parquet \
    --alignment $DATA/bam/HG002.$depth.seed42.bam --regions $DATA/regions/regions.bed \
    --defaults ${SAT---call-satellites} --refine-genotypes off --threads 4 "$@" \
    --output $out/calls.vcf.gz --log $out/pvc.log --force > $out/pvc.stdout 2> $out/pvc.stderr
fi
s=$out/score
rm -rf "$s"; mkdir -p $s
bcftools view --no-version -s HG002 -f PASS,. $out/calls.vcf.gz | bcftools view --no-version -c 1 -Oz -o $s/calls.prepared.vcf.gz
bcftools index -t $s/calls.prepared.vcf.gz
DEV_EXTRA_MOUNT=$DATA $W/scripts/dev.sh java -Xmx6g -jar /Users/jose/devel/pop_var_caller-dvgap-indel/tmp/RTG.jar vcfeval \
  -b $DATA/truth/hg002_tr/truth.vcf.gz -c $s/calls.prepared.vcf.gz -t ${G%.fna}.sdf -e $DATA/regions/regions.bed \
  -o $s/vcfeval_genotype --ref-overlap --vcf-score-field QUAL -T 4 --sample HG002,HG002 > $s/vcfeval.stdout 2>&1
mkdir -p $s/tract
TMPDIR=$s/tract python3 $W/benchmarks/lib/tract_qual_experiment.py --reference "$G" --truth $DATA/truth/hg002_tr/truth.vcf.gz \
  --query $out/calls.vcf.gz --confident-bed $DATA/regions/regions.bed --tract-bed $T/tracts.bed \
  --arm pvc_defaults --ground hg002_tr --depth $depth --sample HG002 \
  --calibration-out $s/tract/calibration.tsv --sweep-out $s/tract/sweep.tsv \
  --genotype-out $s/tract/genotype.tsv --genotype-sample HG002 \
  --truth-errors $W/benchmarks/suite/data/hg002_tr/truth_errors.tsv --tract-readout covering > $s/tract/log 2>&1
python3 $T/summ.py $s
