#!/bin/bash
# HG002 chr20 at 10x and 30x, one sample: genome-wide-F and autozygosity arms, on this branch (psps
# format 1.3, candidate-main parameters) and on the error-model merge (format 1.4, step-2
# parameters). psps from the error-model worktree (written with --call-satellites).
set -uo pipefail
S=/Users/jose/devel/pop_var_caller-windowed-f/scripts/windowed_f
R=/Users/jose/devel/pop_var_caller-error-model/tmp/runs
REF=$HOME/genomes/h_sapiens/gca_grch38/GCA_000001405.15_GRCh38_no_alt_plus_hs38d1_analysis_set.fna
CAT=/Users/jose/devel/pop_var_caller-error-model/tmp/in/grch38.repeats.parquet
for base in windowed-f em; do
  if [ $base = em ]; then
    W=/Users/jose/devel/pop_var_caller-windowed-f-em; export PVC=$W/tmp/bin/pvc_em_az; set_=new; par=params_s2
  else
    W=/Users/jose/devel/pop_var_caller-windowed-f; export PVC=$W/tmp/bin/pvc_az; set_=base; par=params_base
  fi
  for c in hg10 hg30; do
    O=$W/tmp/hg002/$c; mkdir -p $O
    cp $R/$c/$par.toml $O/params.toml
    $S/run_case.sh $R/$c/psps_$set_ $REF $CAT $O/params.toml $O/base base
    $S/run_case.sh $R/$c/psps_$set_ $REF $CAT $O/params.toml $O/az az
  done
done
echo hg002 done
