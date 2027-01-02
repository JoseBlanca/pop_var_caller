#!/bin/bash
# Changes 2-4: the estimate step alone with the decision build, on every input, for the per-sample
# decision's measures; then HG003/HG004; then tomato with fitted contamination.
set -uo pipefail
W=/Users/jose/devel/pop_var_caller-windowed-f
S=$W/scripts/windowed_f
B=${B:-$W/tmp/bin/pvc_c4}
T=${TAG:-c4}
run() { local c=$1 d=${1//:/_}; shift
  [ -s $W/tmp/$T/$d/est/params.toml.autozygosity_segments.tsv ] || env "$@" $S/estimate_case.sh $c $B $W/tmp/$T/$d/est; }
for c in sim:c10:3x sim:c10:10x sim:c10:30x sim:c50:3x sim:c50:10x sim:c50:30x \
         sim:one_inbred_01:3x sim:one_inbred_01:10x sim:one_inbred_01:30x \
         sim:one_hybrid_01:3x sim:one_hybrid_01:10x sim:one_hybrid_01:30x \
         sim:one_outbred_01:3x sim:one_outbred_01:10x sim:one_outbred_01:30x \
         hg10 hg30 t63x3f t63f t2; do
  run $c X=1
done
PVC=$B $S/giab_parents.sh
for c in hg3_10 hg3_30 hg4_10 hg4_30; do run $c X=1; done
PVC=$B $S/contamination_params.sh
for c in t63x3f t63f t2; do
  [ -s $W/tmp/$T/${c}_contam/est/time.txt ] || PARAMS=$W/tmp/contam/$c/params.toml \
    $S/estimate_case.sh $c $B $W/tmp/$T/${c}_contam/est
done
echo decision queue done
