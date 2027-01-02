#!/bin/bash
# Parameters with each read group's contamination fitted (change 3): tomato1 at full depth and
# about 3x, and tomato2, each cohort one sequencing batch (each is one study's samples).
set -euo pipefail
W=/Users/jose/devel/pop_var_caller-windowed-f
PVC=${PVC:-$W/tmp/bin/pvc_c4}
REF=/Users/jose/devel/pop_var_caller/tmp/code_quality_oracle/in/tomato/S_lycopersicum_chromosomes.4.00.fa
CAT=/Users/jose/devel/pop_var_caller-candidate/tmp/catalog/tomato.repeats.parquet
for c in t63x3f t63f t2; do
  case $c in
    t2) P=/Users/jose/devel/pop_var_caller-local-inbreeding/tmp/t2f/psps ;;
    *) P=/Users/jose/devel/pop_var_caller-candidate/tmp/tom/$c/psps ;;
  esac
  O=$W/tmp/contam/$c; mkdir -p $O
  [ -s $O/params.toml ] && continue
  args=(); for p in $P/*.psp; do args+=(--psp $p); done
  for p in $P/*.psp; do printf "%s\tone_study\n" "$(basename $p .psp)"; done > $O/batches.tsv
  /usr/bin/time -l $PVC estimate-parameters --reference $REF --catalog $CAT "${args[@]}" --threads 4 \
    --sequencing-batches $O/batches.tsv --output $O/params.toml --log $O/params.log --force --quiet \
    2> $O/params.time
done
echo contamination params done
