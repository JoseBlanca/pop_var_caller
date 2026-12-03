#!/usr/bin/env bash
# score_covering.sh <form> <depth>: the per-tract scorer of branch cq-fix-a-tr-regression (b8fbd462),
# read from that worktree unchanged, with --tract-readout covering. Writes genotype_cov.tsv, verdicts_cov.tsv.
set -euo pipefail
W=/Users/jose/devel/pop_var_caller-cq-str-record-form
S=/Users/jose/devel/pop_var_caller-cq-fix-a-tr-regression/benchmarks/lib/tract_qual_experiment.py
REF=/Users/jose/genomes/h_sapiens/gca_grch38/GCA_000001405.15_GRCh38_no_alt_plus_hs38d1_analysis_set.fna
T=$W/tmp/srf/truth
export TMPDIR=$W/tmp/srf/pytmp; mkdir -p $TMPDIR
form=$1; d=$2; dir=$W/tmp/srf/forms/$form/$d
: > $dir/genotype_cov.tsv; : > $dir/verdicts_cov.tsv
uv run --quiet python $S --reference $REF --truth $T/HG002_GRCh38_TandemRepeats_v1.0.1_50000.vcf.gz \
  --query $dir/calls.vcf.gz --confident-bed $T/regions.bed --tract-bed $T/tracts.bed --arm $form \
  --ground hg002_tr --depth $d --sample HG002 --calibration-out $dir/calibration_cov.tsv \
  --sweep-out $dir/sweep_cov.tsv --genotype-out $dir/genotype_cov.tsv --verdicts-out $dir/verdicts_cov.tsv \
  --genotype-sample HG002 --truth-errors $W/benchmarks/suite/data/hg002_tr/truth_errors.tsv \
  --tract-readout covering > $dir/score_cov.log 2>&1
