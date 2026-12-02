#!/usr/bin/env bash
# hg002_score.sh <arm> <depth>: tract scorer (tract and tract±10) as the suite runs it, over main's tract list.
set -euo pipefail
W=/Users/jose/devel/pop_var_caller-cq-flank-handling
D=/Users/jose/devel/pop_var_caller/benchmarks
REF=/Users/jose/genomes/h_sapiens/gca_grch38/GCA_000001405.15_GRCh38_no_alt_plus_hs38d1_analysis_set.fna
arm=$1; depth=$2; d=$W/tmp/hg002/$arm/$depth
: > $d/genotype.tsv; : > $d/verdicts.tsv
uv run --quiet python $W/benchmarks/lib/tract_qual_experiment.py --reference $REF \
  --truth $D/ssr_hg002/truth/HG002_GRCh38_TandemRepeats_v1.0.1_50000.vcf.gz \
  --query $d/calls.vcf.gz --confident-bed $W/tmp/hg002/regions.bed --tract-bed $W/tmp/hg002/tracts.bed \
  --arm $arm --ground hg002_tr --depth $depth --sample HG002 --calibration-out $d/calibration.tsv \
  --sweep-out $d/sweep.tsv --genotype-out $d/genotype.tsv --verdicts-out $d/verdicts.tsv --genotype-sample HG002 \
  --truth-errors $W/benchmarks/suite/data/hg002_tr/truth_errors.tsv > $d/score.log 2>&1
cat $d/genotype.tsv
