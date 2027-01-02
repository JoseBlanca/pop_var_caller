#!/bin/bash
# The simulation's cohorts, smallest first. usage: queue_sim.sh
set -uo pipefail
S=/Users/jose/devel/pop_var_caller-windowed-f/scripts/windowed_f
C10=inbred_01,inbred_02,inbred_03,inbred_04,hybrid_01,hybrid_02,outbred_01,outbred_02,mixed_01,mixed_02
ALL=$(uv run --no-project python -c "import json;print(','.join(json.load(open('/Users/jose/devel/pop_var_caller-windowed-f/tmp/sim/plan.json'))['samples']))")
for depth in 3x 10x 30x; do
  for single in inbred_01 hybrid_01 outbred_01; do
    $S/sim_pipeline.sh cohort one_$single $depth $single
  done
  $S/sim_pipeline.sh cohort c10 $depth $C10
done
for depth in 3x 10x 30x; do
  $S/sim_pipeline.sh cohort c50 $depth $ALL
done
echo queue done
