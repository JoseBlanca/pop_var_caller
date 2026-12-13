#!/usr/bin/env bash
# rick, owner's go-ahead 2026-12-13: after 49181a75 (a sample found not inbred is called at its
# fitted coefficient, not at 0), the two runs that can show it, on the fixed binary:
#   - the accuracy suite's inbreeding_sim (its F acts site by site, so its F 0.25-0.75 samples are
#     found not inbred), 8 threads; results under benchmark_results/pvc/<last commit changing src/>;
#   - the structured cohort with contamination fitted (structsim_contam.sh), 2 jobs of 4 threads.
# The whole genome and the STR simulation were stopped: every sample there is found not inbred, so
# after the fix their calls are principled's.
# Usage, on rick, from a worktree at the fixed commit: bash scripts/windowed_f/rick_rerun_fix.sh
W=$(cd "$(dirname "$0")/../.." && pwd)
cd $W
mkdir -p benchmark_results tmp
[ -d benchmark_results/inputs ] || cp -al ~/pop_var_caller-windowed-priors/benchmark_results/inputs benchmark_results/inputs
echo "inputs ready $(date)"
./scripts/dev.sh cargo build --release -j 8 > ~/run_fix_build.log 2>&1 || { echo "build failed"; exit 1; }
echo "built $(date) $(git log -1 --format=%h)"
( echo "start $(date)"; W=$W bash scripts/windowed_f/structsim_contam.sh; echo "exit=$? $(date)" ) > ~/run_fix_contam.log 2>&1 &
( echo "start $(date)"; benchmarks/suite/run_suite.sh --only inbreeding_sim --caller pvc --threads 8 --no-wait; echo "exit=$? $(date)" ) > ~/run_fix_inbreeding.log 2>&1 &
wait
echo "all done $(date)"
