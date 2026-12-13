#!/bin/bash
# tomato1 on top of the error-model branch (merged build), its psps (format 1.4) and its step-2
# parameters: genome-wide-F and autozygosity arms.
set -uo pipefail
E=/Users/jose/devel/pop_var_caller-windowed-f-em
S=/Users/jose/devel/pop_var_caller-windowed-f/scripts/windowed_f
REF=/Users/jose/devel/pop_var_caller/tmp/code_quality_oracle/in/tomato/S_lycopersicum_chromosomes.4.00.fa
CAT=/Users/jose/devel/pop_var_caller-error-model/tmp/in/tomato.repeats.parquet
export PVC=$E/tmp/bin/pvc_em_az
for c in t63f t63x3f; do
  P=/Users/jose/devel/pop_var_caller-error-model/tmp/runs/$c/psps_new
  $S/run_case.sh $P $REF $CAT $E/tmp/$c/params.toml $E/tmp/$c/base base
  $S/run_case.sh $P $REF $CAT $E/tmp/$c/params.toml $E/tmp/$c/az az
done
echo em done
