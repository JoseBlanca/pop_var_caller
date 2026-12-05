#!/bin/bash
# Re-score one run's tracts with per-tract verdicts. usage: verdicts_only.sh <arm> <depth>
set -euo pipefail
arm=$1; depth=$2
W=/Users/jose/devel/pop_var_caller-x1c-v2
DATA=/Users/jose/devel/pop_var_caller/tmp/dv_gap/data
REF=$HOME/genomes/h_sapiens/gca_grch38/GCA_000001405.15_GRCh38_no_alt_plus_hs38d1_analysis_set.fna
out=$W/tmp/x1c/runs/$arm/$depth; t=$out/tracts_v; mkdir -p $t
uv run --no-project --with pysam --with numpy python $W/benchmarks/lib/tract_qual_experiment.py --reference $REF --truth $DATA/truth/hg002_tr/truth.vcf.gz \
  --query $out/calls.vcf.gz --confident-bed $DATA/regions/regions.bed --tract-bed /Users/jose/devel/pop_var_caller/tmp/dv_gap/dvgap-evidence/tracts.bed \
  --arm pvc_defaults --ground hg002_tr --depth $depth --sample HG002 --calibration-out $t/calibration.tsv --sweep-out $t/sweep.tsv \
  --genotype-out $t/genotype.tsv --verdicts-out $t/verdicts.tsv --genotype-sample HG002 --truth-errors $W/benchmarks/suite/data/hg002_tr/truth_errors.tsv --tract-readout covering > $t/log.txt 2>&1
