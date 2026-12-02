#!/usr/bin/env bash
# common_scoring.sh <arm>: the common HG002 scoring (two_alignments_common_scoring_2026-12-01, in the
# cq-two-alignments-cases worktree) for one more call set, with that report's scripts unchanged:
# (a) the suite's tract scorer (already run by hg002_calls.sh), (b) haplotypes over tract +-15,
# (c) the atomised score, then the lost/gained classification against main. That report's own
# outputs for main and A are read from its tmp/common_scoring, never written.
# Outputs in this worktree's tmp/flankcand/common_<arm>/: summarise.py reads four arm names, so the new
# arm sits under the name "A", main's are copies of the report's, and B and D are copies of main's.
set -euo pipefail
C=/Users/jose/devel/pop_var_caller-cq-two-alignments-cases
S=$C/doc/devel/reports/reviews/two_alignments_common_scoring_2026-12-01
A=/Users/jose/devel/pop_var_caller-cq-fix-a-window
D=/Users/jose/devel/pop_var_caller-cq-fix-d-pairhmm
REF=/Users/jose/genomes/h_sapiens/gca_grch38/GCA_000001405.15_GRCh38_no_alt_plus_hs38d1_analysis_set.fna
TRUTH=/Users/jose/devel/pop_var_caller/benchmarks/ssr_hg002/truth/HG002_GRCh38_TandemRepeats_v1.0.1_50000.vcf.gz
ERR=$C/benchmarks/suite/data/hg002_tr/truth_errors.tsv
WIN=$D/tmp/fix_d/hg002_tr
ORIG=$C/tmp/common_scoring
arm=$1
O=$A/tmp/flankcand/common_$arm; mkdir -p $O
one() {
  local d=$1 v=$A/tmp/hg002/$arm/$1/calls.vcf.gz
  cp $A/tmp/hg002/$arm/$d/genotype.tsv $O/a_A_$d.genotype.tsv
  cp $A/tmp/hg002/$arm/$d/verdicts.tsv $O/a_A_$d.verdicts.tsv
  [ -s $O/b_A_$d.score.tsv ] || uv run --quiet --with pysam python $C/benchmarks/two_alignments/score.py \
    --cases $WIN/win.cases.tsv --expected $WIN/win.expected.tsv --ref $REF --vcf $v --out $O/b_A_$d.score.tsv
  [ -s $O/c_A_$d.summary.tsv ] || uv run --quiet --with pysam python $S/atomised_tract_score.py \
    --ref $REF --truth $TRUTH --tracts $A/tmp/hg002/tracts.bed --truth-errors $ERR --regions $A/tmp/hg002/regions.bed \
    --vcf $v --label "${arm}_$d" --out-tracts $O/c_A_$d.tracts.tsv > $O/c_A_$d.summary.tsv
  for other in main B D; do
    for f in a_main_$d.genotype.tsv a_main_$d.verdicts.tsv b_main_$d.score.tsv c_main_$d.summary.tsv c_main_$d.tracts.tsv; do
      cp $ORIG/$f $O/${f/main/$other}
    done
  done
  uv run --quiet python $S/classify_losses.py --main-verdicts $O/a_main_$d.verdicts.tsv \
    --fix-verdicts $O/a_A_$d.verdicts.tsv --main-atom $O/c_main_$d.tracts.tsv --fix-atom $O/c_A_$d.tracts.tsv \
    > $O/losses_A_$d.txt
  echo "$d done $(date +%T)"
}
one 5x & one 10x & wait
one 30x & one 50x & wait
uv run --quiet python $S/summarise.py $O $WIN/win.cases.tsv > $O/tables.txt
