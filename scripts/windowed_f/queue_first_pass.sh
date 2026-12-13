#!/bin/bash
# Change 1 (owner, 2026-12-07): the dedicated first pass against calling's pass with every
# coefficient 0, both without stray reads, the model otherwise unchanged. Estimate only.
set -uo pipefail
W=/Users/jose/devel/pop_var_caller-windowed-f
S=$W/scripts/windowed_f
NEW=$W/tmp/bin/pvc_c1; OLD=$W/tmp/bin/pvc_old
TREF=/Users/jose/devel/pop_var_caller/tmp/code_quality_oracle/in/tomato/S_lycopersicum_chromosomes.4.00.fa
TCAT=/Users/jose/devel/pop_var_caller-candidate/tmp/catalog/tomato.repeats.parquet
T=/Users/jose/devel/pop_var_caller-candidate/tmp/tom/t63f
# Parameters for the 1- and 10-sample subsets of tomato1 at full depth (the cost at 1, 10, 63).
for k in 1 10; do
  O=$W/tmp/subsets/n$k; mkdir -p $O
  [ -s $O/params.toml ] && continue
  all=($T/psps/*.psp); args=(); for p in "${all[@]:0:$k}"; do args+=(--psp $p); done
  $NEW estimate-parameters --reference $TREF --catalog $TCAT "${args[@]}" --threads 4 \
    --output $O/params.toml --log $O/params.log --force --quiet
done
for c in hg10 hg30 t63f_n1 t63f_n10 t63f t63x3f t2 \
         sim:c10:3x sim:c10:10x sim:c10:30x sim:c50:3x sim:c50:10x sim:c50:30x \
         sim:one_inbred_01:3x sim:one_hybrid_01:3x sim:one_outbred_01:3x \
         sim:one_inbred_01:30x sim:one_hybrid_01:30x sim:one_outbred_01:30x; do
  d=${c//:/_}
  [ -s $W/tmp/c1/$d/new/params.toml.autozygosity_segments.tsv ] || $S/estimate_case.sh $c $NEW $W/tmp/c1/$d/new
  [ -s $W/tmp/c1/$d/old/params.toml.autozygosity_segments.tsv ] || PVC_AUTOZYGOSITY_STRAY_READS=off $S/estimate_case.sh $c $OLD $W/tmp/c1/$d/old
done
echo first-pass queue done
