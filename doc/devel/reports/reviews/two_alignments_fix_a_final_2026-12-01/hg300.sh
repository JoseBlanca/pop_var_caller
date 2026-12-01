#!/usr/bin/env bash
# hg300.sh <arm> <pvc>: HG002 at 300x over the chr20 tandem-repeat regions fix A's report used for its
# 300x psps (tmp/psp/hg300.bed), called as hg002_run.sh calls the other depths, then the suite's tract
# scorer over those regions. Output tmp/final/hg300/<arm>/.
set -euo pipefail
W=/Users/jose/devel/pop_var_caller-cq-fix-a-window
D=/Users/jose/devel/pop_var_caller/benchmarks
REF=/Users/jose/genomes/h_sapiens/gca_grch38/GCA_000001405.15_GRCh38_no_alt_plus_hs38d1_analysis_set.fna
arm=$1; pvc=$2; out=$W/tmp/final/hg300/$arm; mkdir -p $out $W/tmp/pvc_tmp
[ -s $out/calls.vcf.gz ] || $pvc call-from-alignments --reference $REF --catalog $W/tmp/catalog/grch38.repeats.parquet \
  --alignment $D/ssr_hg002/bam/300x/HG002_TR_v1.0.1_Tier_300x.bam --regions $W/tmp/psp/hg300.bed \
  --output $out/calls.vcf.gz --defaults --threads 4 --call-satellites --refine-genotypes off --force --quiet --tmp-dir $W/tmp/pvc_tmp
: > $out/genotype.tsv; : > $out/verdicts.tsv
uv run --quiet python $W/benchmarks/lib/tract_qual_experiment.py --reference $REF \
  --truth $D/ssr_hg002/truth/HG002_GRCh38_TandemRepeats_v1.0.1_50000.vcf.gz \
  --query $out/calls.vcf.gz --confident-bed $W/tmp/psp/hg300.bed --tract-bed $W/tmp/hg002/tracts.bed \
  --arm $arm --ground hg002_tr --depth 300x --sample HG002 --calibration-out $out/calibration.tsv \
  --sweep-out $out/sweep.tsv --genotype-out $out/genotype.tsv --verdicts-out $out/verdicts.tsv --genotype-sample HG002 \
  --truth-errors $W/benchmarks/suite/data/hg002_tr/truth_errors.tsv > $out/score.log 2>&1
cat $out/genotype.tsv
