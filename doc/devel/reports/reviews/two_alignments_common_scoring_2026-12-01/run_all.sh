#!/usr/bin/env bash
# run_all.sh: score main, A, B and D on HG002's tandem-repeat benchmark at 5x-50x with three scorers.
#
# Reuses the call sets each fix's report produced (same binary-equivalent build, same call settings:
# call-from-alignments --defaults --call-satellites --refine-genotypes off, catalog of 7b66e92e's
# typing, 50,000 Tier 1 regions); check_reuse.sh reruns one depth per arm to confirm the reuse.
#   (a) suite tract scorer, tract alone and tract +-10: the verdicts/genotype tables each report made
#   (b) D's haplotype score over tract +-15 (hg002_window_cases.py cases, the catalogue's score.py)
#   (c) atomised_tract_score.py
# Writes under the cases worktree's tmp/common_scoring. At most 4 processes at once.
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
C=/Users/jose/devel/pop_var_caller-cq-two-alignments-cases
A=/Users/jose/devel/pop_var_caller-cq-fix-a-window
B=/Users/jose/devel/pop_var_caller-cq-fix-b-realign
D=/Users/jose/devel/pop_var_caller-cq-fix-d-pairhmm
REF=/Users/jose/genomes/h_sapiens/gca_grch38/GCA_000001405.15_GRCh38_no_alt_plus_hs38d1_analysis_set.fna
TRUTH=/Users/jose/devel/pop_var_caller/benchmarks/ssr_hg002/truth/HG002_GRCh38_TandemRepeats_v1.0.1_50000.vcf.gz
TRACTS=$A/tmp/hg002/tracts.bed
REGIONS=$A/tmp/hg002/regions.bed
ERR=$C/benchmarks/suite/data/hg002_tr/truth_errors.tsv
WIN=$D/tmp/fix_d/hg002_tr
O=$C/tmp/common_scoring
mkdir -p "$O"

vcf() {  # arm depth -> call set
  case $1 in
    main) echo $A/tmp/hg002/main/$2/calls.vcf.gz ;;
    A) echo $A/tmp/hg002/final4/$2/calls.vcf.gz ;;
    B) echo $B/tmp/hg002/final/$2/calls.vcf.gz ;;
    D) echo $D/tmp/fix_d/hg002_tr_final/test/$2/calls.vcf.gz ;;
  esac
}
verdicts() {  # arm depth -> suite scorer's directory
  case $1 in
    main) echo $A/tmp/hg002/main/$2 ;;
    A) echo $A/tmp/hg002/final4/$2 ;;
    B) echo $B/tmp/hg002/final/$2/tr ;;
    D) echo $D/tmp/fix_d/hg002_tr_final/test/$2 ;;
  esac
}

one_arm() {
  local arm=$1
  for d in 5x 10x 30x 50x; do
    local v; v=$(vcf $arm $d)
    # (a) copy the suite scorer's tables
    cp "$(verdicts $arm $d)/genotype.tsv" "$O/a_${arm}_$d.genotype.tsv"
    cp "$(verdicts $arm $d)/verdicts.tsv" "$O/a_${arm}_$d.verdicts.tsv"
    # (b) D's window haplotype score
    [ -s "$O/b_${arm}_$d.score.tsv" ] || uv run --quiet --with pysam python $C/benchmarks/two_alignments/score.py \
      --cases $WIN/win.cases.tsv --expected $WIN/win.expected.tsv --ref $REF --vcf "$v" --out "$O/b_${arm}_$d.score.tsv"
    # (c) atomised
    [ -s "$O/c_${arm}_$d.summary.tsv" ] || uv run --quiet --with pysam python $here/atomised_tract_score.py \
      --ref $REF --truth $TRUTH --tracts $TRACTS --truth-errors $ERR --regions $REGIONS --vcf "$v" \
      --label "${arm}_$d" --out-tracts "$O/c_${arm}_$d.tracts.tsv" > "$O/c_${arm}_$d.summary.tsv"
    echo "$arm $d done $(date +%T)"
  done
}

for arm in main A B D; do one_arm $arm > "$O/run_$arm.log" 2>&1 & done
wait
echo "all done $(date +%T)"
