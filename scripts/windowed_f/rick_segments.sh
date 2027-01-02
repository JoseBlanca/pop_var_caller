#!/usr/bin/env bash
# rick, owner's go-ahead 2026-12-13: the windowed inbreeding on (PVC_AUTOZYGOSITY=estimate-and-call)
# through the accuracy suite, and the structured cohort's third arm (structsim_segments.sh).
#
# The suite's groups and thread counts are principled-ma's (~/run_principled_ma.sh), whose run of
# 430dccfa is the base arm: this branch is 430dccfa plus the feature, byte-identical with it off.
# Only the fitted arm (`pvc (fitted)`, call-from-psps) can use segments; the defaults arm reruns
# unchanged. Tomato is left out, as there. Samples whose segments are untrustworthy are called at
# inbreeding 0 rather than halting the run (PVC_AUTOZYGOSITY_UNTRUSTWORTHY=not_inbred); pvc.log
# lists them.
#
# Each group starts when the load average is under 20 and 10 minutes after the last one, so the
# machine's other runs (principled-ma's genome, the refine_sim runs) keep their share.
W=$(cd "$(dirname "$0")/../.." && pwd)
cd $W
mkdir -p benchmark_results
[ -d benchmark_results/inputs ] || cp -a ~/pop_var_caller-candidate-165d/benchmark_results/inputs benchmark_results/inputs
echo "inputs ready $(date)"
./scripts/dev.sh cargo build --release -j 6 > ~/run_wp_build.log 2>&1 || { echo "build failed"; exit 1; }
echo "built $(date) $(git log -1 --format=%h)"
export PVC_AUTOZYGOSITY=estimate-and-call PVC_AUTOZYGOSITY_UNTRUSTWORTHY=not_inbred PVC_AUTOZYGOSITY_KEEP_EMISSIONS=0
gate() { while (( $(awk '{print int($1)}' /proc/loadavg) >= 20 )); do sleep 120; done; }
run() { local name=$1; shift; gate
  ( echo "start $(date) $name $(git log -1 --format=%h)"; "$@"; echo "exit=$? $(date)" ) > ~/run_wp_$name.log 2>&1 &
  sleep 600
}
S=benchmarks/suite/run_suite.sh
run structsim scripts/windowed_f/structsim_segments.sh
run depths  $S --only giab_chr20,giab_panel,inbreeding_sim --caller pvc --threads 4 --no-wait
run trtrio  $S --only giab_trio,hg002_tr --caller pvc --threads 4 --no-wait
run stutter $S --only stutter_sim --caller pvc --threads 4 --no-wait
run genome  bash -c "$S --only giab_genome --depth 30x --caller pvc --threads 8 --no-wait; $S --only giab_genome --depth 10x --caller pvc --threads 8 --no-wait"
wait
echo "queue done $(date)"
