#!/usr/bin/env bash
# hg002_score_cov.sh <arm> <depth>: the suite's tract scorer with the corrected readout
# (`--tract-readout covering`, branch cq-fix-a-tr-regression b8fbd462), into
# tmp/hg002cov/<arm>/<depth>/ (genotype.tsv, verdicts.tsv); calls from tmp/hg002/<arm>/<depth>/.
set -euo pipefail
N=/Users/jose/devel/pop_var_caller-cq-flank-handling
T=/Users/jose/devel/pop_var_caller-cq-fix-a-tr-regression
D=/Users/jose/devel/pop_var_caller/benchmarks
REF=/Users/jose/genomes/h_sapiens/gca_grch38/GCA_000001405.15_GRCh38_no_alt_plus_hs38d1_analysis_set.fna
arm=$1; depth=$2; d=$N/tmp/hg002cov/$arm/$depth; mkdir -p $d
[ -s $d/verdicts.tsv ] && exit 0
uv run --quiet python $T/benchmarks/lib/tract_qual_experiment.py --reference $REF \
  --truth $D/ssr_hg002/truth/HG002_GRCh38_TandemRepeats_v1.0.1_50000.vcf.gz \
  --query $N/tmp/hg002/$arm/$depth/calls.vcf.gz --confident-bed $N/tmp/hg002/regions.bed --tract-bed $N/tmp/hg002/tracts.bed \
  --arm $arm --ground hg002_tr --depth $depth --sample HG002 --calibration-out $d/calibration.tsv \
  --sweep-out $d/sweep.tsv --genotype-out $d/genotype.tsv --verdicts-out $d/verdicts.tsv --genotype-sample HG002 \
  --truth-errors $N/benchmarks/suite/data/hg002_tr/truth_errors.tsv --tract-readout covering > $d/score.log 2>&1
