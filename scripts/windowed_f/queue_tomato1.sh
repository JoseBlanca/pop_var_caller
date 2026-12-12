#!/bin/bash
# tomato1 (63 runs, 80 regions of 100 kb) at full depth and thinned to about 3x: genome-wide-F and
# autozygosity arms with this branch's build, on the candidate checkout's psps and parameters.
set -uo pipefail
W=/Users/jose/devel/pop_var_caller-windowed-f
S=$W/scripts/windowed_f
REF=/Users/jose/devel/pop_var_caller/tmp/code_quality_oracle/in/tomato/S_lycopersicum_chromosomes.4.00.fa
CAT=/Users/jose/devel/pop_var_caller-candidate/tmp/catalog/tomato.repeats.parquet
for c in t63x3f t63f; do
  P=/Users/jose/devel/pop_var_caller-candidate/tmp/tom/$c/psps
  $S/run_case.sh $P $REF $CAT $W/tmp/$c/params.toml $W/tmp/$c/base base
  $S/run_case.sh $P $REF $CAT $W/tmp/$c/params.toml $W/tmp/$c/az az
done
echo tomato1 done
