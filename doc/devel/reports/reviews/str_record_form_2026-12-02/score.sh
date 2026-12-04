#!/usr/bin/env bash
# score.sh <form> <depth>: every scorer for one output form at one depth.
#  (1) the suite's tract scorer, unmodified (tract headline and tract +-10);
#  (2) haplotypes over tract +-15 and (3) the atomised score, the common-scoring report's scripts;
#  (4) RTG vcfeval, genotype and allele match.
set -euo pipefail
export TMPDIR=/Users/jose/devel/pop_var_caller-cq-str-record-form/tmp/srf/pytmp; mkdir -p $TMPDIR
W=/Users/jose/devel/pop_var_caller-cq-str-record-form
C=/Users/jose/devel/pop_var_caller-cq-two-alignments-cases
S=$C/doc/devel/reports/reviews/two_alignments_common_scoring_2026-12-01
WIN=/Users/jose/devel/pop_var_caller-cq-fix-d-pairhmm/tmp/fix_d/hg002_tr
REF=/Users/jose/genomes/h_sapiens/gca_grch38/GCA_000001405.15_GRCh38_no_alt_plus_hs38d1_analysis_set.fna
T=$W/tmp/srf/truth
form=$1; d=$2; dir=$W/tmp/srf/forms/$form/$d; v=$dir/calls.vcf.gz
: > $dir/genotype.tsv; : > $dir/verdicts.tsv
uv run --quiet python $W/benchmarks/lib/tract_qual_experiment.py --reference $REF \
  --truth $T/HG002_GRCh38_TandemRepeats_v1.0.1_50000.vcf.gz --query $v --confident-bed $T/regions.bed \
  --tract-bed $T/tracts.bed --arm $form --ground hg002_tr --depth $d --sample HG002 \
  --calibration-out $dir/calibration.tsv --sweep-out $dir/sweep.tsv --genotype-out $dir/genotype.tsv \
  --verdicts-out $dir/verdicts.tsv --genotype-sample HG002 \
  --truth-errors $W/benchmarks/suite/data/hg002_tr/truth_errors.tsv > $dir/score.log 2>&1
uv run --quiet --with pysam python $C/benchmarks/two_alignments/score.py \
  --cases $WIN/win.cases.tsv --expected $WIN/win.expected.tsv --ref $REF --vcf $v --out $dir/haplo.score.tsv > $dir/haplo.log 2>&1
uv run --quiet --with pysam python $S/atomised_tract_score.py --ref $REF --truth $T/HG002_GRCh38_TandemRepeats_v1.0.1_50000.vcf.gz \
  --tracts $T/tracts.bed --truth-errors $W/benchmarks/suite/data/hg002_tr/truth_errors.tsv --regions $T/regions.bed \
  --vcf $v --label "${form}_$d" --out-tracts $dir/atom.tracts.tsv > $dir/atom.summary.tsv 2> $dir/atom.log
bash $W/tmp/srf/scripts/vcfeval.sh $form $d
uv run --quiet python $W/tmp/srf/scripts/exact_match.py $T/HG002_GRCh38_TandemRepeats_v1.0.1_50000.vcf.gz $v $T/regions.bed $REF > $dir/exact.tsv
echo "$form $d scored $(date +%T)"
