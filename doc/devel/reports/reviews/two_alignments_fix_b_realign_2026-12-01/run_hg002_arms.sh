#!/usr/bin/env bash
# run_hg002_arms.sh <arm> <pvc> [ENV=VAL ...]: HG002 TR benchmark at 5x 10x 30x 50x, 2 threads,
# with the committed fix-2 runner (outputs under tmp/hg002/<arm>/<depth>).
set -euo pipefail
W=/Users/jose/devel/pop_var_caller-cq-fix-b-realign
arm=$1; pvc=$2; shift 2
sed 's/--threads 4/--threads 2/' $W/doc/devel/reports/reviews/str_edge_fix2_early_stop_2026-11-30/run_hg002.sh > $W/tmp/run_hg002_2t.sh
for d in ${DEPTHS:-5x 10x 30x 50x}; do
  W=$W PVC=$pvc bash $W/tmp/run_hg002_2t.sh "$arm" "$d" "$@"
  echo "done $arm $d $(date +%T)"
done
