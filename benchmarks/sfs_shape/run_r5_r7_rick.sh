#!/bin/bash
# Windowed-spectrum spec §9 R5–R7 on rick, alongside other runs.
#
# Fills rick up to a load of MAX_LOAD (default 30, the owner's target for rick when it computes)
# beside whatever else runs: a new single-thread job starts only while the one-minute load is under
# MAX_LOAD and fewer than JOBS (default 20) of this script's jobs run, and starts are spaced a
# minute apart so the load average catches up. Each job runs under a memory guard:
#
#   R5  simulate + fit_size.py: scenarios neutral and refintro; 20, 63 and 500 samples; 3 and 30
#       reads a position; every sample outbred (F 0) or a third each at F 0, 0.5 and 0.99 (Fmix).
#   R6  seed_vs_grid.py at 63 and 500 samples, 3 reads, F 0, on the full grid (120 interior cells)
#       and on a 20-cell grid (SFS_CELLS=18), on the R5 cohorts.
#   R7  cost_probe.py on the 500-sample R5 cohorts (F 0 and Fmix, 3 and 30 reads).
#
# Genome length: 50 Mb below 500 samples, as the laptop runs; 20 Mb at 500 samples, which still
# gives at least 15 windows at fit_size.py's largest window and keeps one cohort's likelihoods near
# 5 GB. Jobs already done are skipped, so the script can be restarted.
# usage: run_r5_r7_rick.sh <out dir> [jobs] [max load]
set -u
OUT=$(mkdir -p "$1" && cd "$1" && pwd); JOBS=${2:-20}; MAX_LOAD=${3:-30}
cd "$(dirname "$0")"
export PATH=$HOME/.local/bin:$PATH
UVP="uv run --no-project --with numpy --with scipy python"
UVS="uv run --no-project --with msprime --with numpy --with scipy python"
log() { echo "[$(date '+%F %T')] $*"; }

log "start; load $(cut -d' ' -f1-3 /proc/loadavg)"

limit_for() { [ "$1" -ge 500 ] && echo 16 || echo 4; }

r5() {  # scenario samples depth Flabel
  local sc=$1 n=$2 d=$3 fl=$4 tag=${1}_n${2}_d${3}_${4} len=50 F=0
  [ "$n" -ge 500 ] && len=20
  [ "$fl" = Fmix ] && F=0,0.5,0.99
  [ -e "$OUT/r5/$tag.done" ] && return
  export LIMIT_GB=$(limit_for "$n")
  { [ -s "$OUT/npz/$tag.npz" ] || ./run_guarded.sh "sim $tag" $UVS simulate.py "$sc" "$n" "$d" "$len" "$F" 11 \
      "$OUT/npz/$tag.npz" 0.01 0.2; } > "$OUT/r5/$tag.log" 2>&1
  ./run_guarded.sh "fit $tag" $UVP fit_size.py "$OUT/npz/$tag.npz" "$OUT/r5/$tag.json" >> "$OUT/r5/$tag.log" 2>&1
  log "$(tail -1 "$OUT/r5/$tag.log")"
  grep -q "fit $tag exit=0" "$OUT/r5/$tag.log" && touch "$OUT/r5/$tag.done"
}

r6() {  # tag cells
  local tag=$1 cells=$2 n
  n=${tag#*_n}; n=${n%%_*}
  [ -e "$OUT/r6/${tag}_c$cells.done" ] && return
  [ -e "$OUT/r5/$tag.done" ] || { log "r6 $tag: no R5 cohort"; return; }
  export LIMIT_GB=$(limit_for "$n")
  SFS_CELLS=$cells ./run_guarded.sh "r6 ${tag}_c$cells" $UVP seed_vs_grid.py "$OUT/npz/$tag.npz" \
    "$OUT/r6/${tag}_c$cells.json" 500 > "$OUT/r6/${tag}_c$cells.log" 2>&1
  log "$(tail -1 "$OUT/r6/${tag}_c$cells.log")"
  grep -q "exit=0" "$OUT/r6/${tag}_c$cells.log" && touch "$OUT/r6/${tag}_c$cells.done"
}

r7() {  # tag
  local tag=$1
  [ -e "$OUT/r7/$tag.done" ] && return
  [ -e "$OUT/r5/$tag.done" ] || { log "r7 $tag: no R5 cohort"; return; }
  export LIMIT_GB=16
  ./run_guarded.sh "r7 $tag" $UVP cost_probe.py "$OUT/npz/$tag.npz" 20000 > "$OUT/r7/$tag.log" 2>&1
  log "$(tail -2 "$OUT/r7/$tag.log" | head -1)"
  grep -q "exit=0" "$OUT/r7/$tag.log" && touch "$OUT/r7/$tag.done"
}

load1() { cut -d' ' -f1 /proc/loadavg | cut -d. -f1; }
throttle() {
  while [ "$(jobs -rp | wc -l)" -ge "$JOBS" ] || [ "$(load1)" -ge "$MAX_LOAD" ]; do sleep 20; done
  sleep 60  # the next start waits for the load average to count this one
}
mkdir -p "$OUT/npz" "$OUT/r5" "$OUT/r6" "$OUT/r7"

# R5, smallest cohorts first so the first answers come early
for n in 20 63 500; do for d in 3 30; do for fl in F0 Fmix; do for sc in neutral refintro; do
  throttle; r5 $sc $n $d $fl &
done; done; done; done
wait
log "R5 done"

# R6 and R7 on the R5 cohorts; R7 is a timing, so it runs alone after R6
for n in 63 500; do for sc in neutral refintro; do for cells in 120 18; do
  throttle; r6 ${sc}_n${n}_d3_F0 $cells &
done; done; done
wait
log "R6 done"
for tag in neutral_n500_d3_F0 neutral_n500_d30_F0 neutral_n500_d3_Fmix neutral_n500_d30_Fmix; do r7 $tag; done
log "all done"
