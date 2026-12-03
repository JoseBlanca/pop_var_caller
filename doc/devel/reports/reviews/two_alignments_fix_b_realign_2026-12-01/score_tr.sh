#!/usr/bin/env bash
# score_tr.sh <arm> <depth>: the suite's tract scorer (tract and tract ±10) on tmp/hg002/<arm>/<depth>.
set -euo pipefail
W=/Users/jose/devel/pop_var_caller-cq-fix-b-realign
arm=$1; d=$2; o=$W/tmp/hg002/$arm/$d/tr; mkdir -p $o
TMPDIR=$W/tmp/pvc_tmp uv run --quiet python $W/benchmarks/lib/tract_qual_experiment.py \
  --reference /Users/jose/genomes/h_sapiens/gca_grch38/GCA_000001405.15_GRCh38_no_alt_plus_hs38d1_analysis_set.fna \
  --truth /Users/jose/devel/pop_var_caller/benchmarks/ssr_hg002/truth/HG002_GRCh38_TandemRepeats_v1.0.1_50000.vcf.gz \
  --query $W/tmp/hg002/$arm/$d/calls.vcf.gz --confident-bed $W/tmp/hg002/regions.bed \
  --tract-bed $W/tmp/tr/tracts.bed --arm $arm --ground hg002_tr --depth $d --sample HG002 \
  --calibration-out $o/calibration.tsv --sweep-out $o/sweep.tsv --genotype-out $o/genotype.tsv \
  --genotype-sample HG002 --verdicts-out $o/verdicts.tsv --truth-errors $W/benchmarks/suite/data/hg002_tr/truth_errors.tsv \
  --keep-work $o/work > $o/log.txt 2>&1
cat $o/genotype.tsv
