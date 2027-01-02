#!/bin/bash
# The first pass's cost, old (a calling pass at F = 0) against new (the dedicated walk), estimate
# only, one run at a time on an otherwise idle laptop, 4 threads: 1, 10 and 63 tomato1 runs at full
# depth, and tomato2's 59.
set -uo pipefail
W=/Users/jose/devel/pop_var_caller-windowed-f
S=$W/scripts/windowed_f
for c in t63f_n1 t63f_n10 t63f t2; do
  [ -s $W/tmp/cost/$c/new/params.toml.autozygosity_segments.tsv ] || \
    KEEP=1 $S/estimate_case.sh $c $W/tmp/bin/pvc_c5 $W/tmp/cost/$c/new
  [ -s $W/tmp/cost/$c/old/params.toml.autozygosity_segments.tsv ] || \
    KEEP=1 PVC_AUTOZYGOSITY_STRAY_READS=off $S/estimate_case.sh $c $W/tmp/bin/pvc_old $W/tmp/cost/$c/old
done
echo cost queue done
