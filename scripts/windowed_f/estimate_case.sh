#!/bin/bash
# The autozygosity step alone (PVC_AUTOZYGOSITY=estimate) on one case, with one build, keeping the
# emission file and the time/memory report. Extra environment (e.g. PVC_AUTOZYGOSITY_STRAY_READS)
# passes through.
# usage: estimate_case.sh <case> <binary> <out dir> [arm: estimate|estimate-and-call]
#   cases: t63x3f t63f t2 hg10 hg30 hg3_10 hg3_30 hg4_10 hg4_30
#          sim:<cohort>:<depth> (c10, c50, one_inbred_01, one_hybrid_01, one_outbred_01; 3x 10x 30x)
#          t63f_n<k> (the first k of tomato1's 63 full-depth psps)
set -euo pipefail
c=$1; PVC=$2; O=$3; ARM=${4:-estimate}
W=/Users/jose/devel/pop_var_caller-windowed-f
TREF=/Users/jose/devel/pop_var_caller/tmp/code_quality_oracle/in/tomato/S_lycopersicum_chromosomes.4.00.fa
TCAT=/Users/jose/devel/pop_var_caller-candidate/tmp/catalog/tomato.repeats.parquet
H=$HOME/genomes/h_sapiens/gca_grch38/GCA_000001405.15_GRCh38_no_alt_plus_hs38d1_analysis_set.fna
HC=/Users/jose/devel/pop_var_caller-error-model/tmp/in/grch38.repeats.parquet
R=/Users/jose/devel/pop_var_caller-error-model/tmp/runs
L=/Users/jose/devel/pop_var_caller-local-inbreeding
psps=()
case $c in
  t63x3f|t63f) REF=$TREF; CAT=$TCAT; T=/Users/jose/devel/pop_var_caller-candidate/tmp/tom/$c
    PAR=${PARAMS:-$T/params_cand.toml}; psps=($T/psps/*.psp) ;;
  t63f_n*) k=${c#t63f_n}; REF=$TREF; CAT=$TCAT; T=/Users/jose/devel/pop_var_caller-candidate/tmp/tom/t63f
    all=($T/psps/*.psp); psps=("${all[@]:0:$k}")
    PAR=${PARAMS:-$W/tmp/subsets/n$k/params.toml} ;;
  t2) REF=$TREF; CAT=$TCAT; PAR=${PARAMS:-$L/tmp/t2f/params.toml}; psps=($L/tmp/t2f/psps/*.psp) ;;
  hg10|hg30) REF=$H; CAT=$HC; PAR=${PARAMS:-$R/$c/params_base.toml}; psps=($R/$c/psps_base/*.psp) ;;
  hg3_*|hg4_*) REF=$H; CAT=$HC; G=$W/tmp/giab_parents/$c; PAR=${PARAMS:-$G/params.toml}; psps=($G/psps/*.psp) ;;
  sim:*) IFS=: read -r _ cohort depth <<< "$c"; D=$W/tmp/sim; REF=$D/reference.fa
    CAT=$D/catalog.repeats.parquet; C=$D/runs/$cohort/$depth; PAR=${PARAMS:-$C/params.toml}
    psps=($C/psps/*.psp) ;;
  *) echo "unknown case $c"; exit 2 ;;
esac
mkdir -p $O
# An earlier build's [autozygosity] section is dropped: the estimate writes its own.
awk '/^\[/ { skip = ($0 == "[autozygosity]") } !skip' $PAR > $O/params.toml
args=(); for p in "${psps[@]}"; do args+=(--psp $p); done
PVC_AUTOZYGOSITY=$ARM PVC_AUTOZYGOSITY_KEEP_EMISSIONS=${KEEP:-1} /usr/bin/time -l $PVC call-from-psps \
  --reference $REF --catalog $CAT "${args[@]}" --parameters $O/params.toml --threads ${THREADS:-4} \
  --hidden-dup-tag --output $O/calls.vcf.gz --log $O/pvc.log --tmp-dir $O --force --quiet 2> $O/time.txt
echo "$c $(basename $PVC) -> $O"
