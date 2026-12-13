#!/bin/bash
# Windowed-spectrum R5 on rick, second try for the cohorts whose simulation run_r5_r7_rick.sh's memory
# guard stopped (63 samples at 30 reads over 4 GB; 500 samples over 16 GB), then R6 and R7 at 500
# samples, which that script skips when the cohort is missing.
#
# Why smaller genomes: with many samples or many reads nearly every position shows two or more
# non-reference reads somewhere in the cohort, so the simulation keeps about 1 position in 5
# (error_keep 0.2) whether or not it varies. 20 samples at 30 reads over 50 Mb already gave 4.8
# million rows. So:
#   63 samples, 30 reads: 15 Mb (about 80,000 variable sites; windows up to 2,500 sites)
#   500 samples:           5 Mb (about 37,000 variable sites; windows up to 1,000 sites, which
#                          covers the spec's 500)
# Memory guards 16 GB (63 samples) and 48 GB (500 samples); at most BIG (default 3) 500-sample jobs at
# once. Starts follow the load rule of run_r5_r7_rick.sh: under MAX_LOAD (30), a minute apart.
# Cohort tags are the same as run_r5_r7_rick.sh's, so the summaries read both; each log's first line
# gives the genome size.
# usage: run_r5_rerun_rick.sh <out dir> [jobs] [max load] [big]
set -u
OUT=$(cd "$1" && pwd); JOBS=${2:-12}; MAX_LOAD=${3:-30}; BIG=${4:-3}
cd "$(dirname "$0")"
export PATH=$HOME/.local/bin:$PATH
UVP="uv run --no-project --with numpy --with scipy python"
UVS="uv run --no-project --with msprime --with numpy --with scipy python"
log() { echo "[$(date '+%F %T')] $*"; }

r5() {  # scenario samples depth Flabel
  local sc=$1 n=$2 d=$3 fl=$4 tag=${1}_n${2}_d${3}_${4} len=15 F=0
  [ "$n" -ge 500 ] && len=5
  [ "$fl" = Fmix ] && F=0,0.5,0.99
  [ -e "$OUT/r5/$tag.done" ] && return
  export LIMIT_GB=16; [ "$n" -ge 500 ] && LIMIT_GB=48
  { echo "rerun: genome $len Mb, memory guard $LIMIT_GB GB"
    [ -s "$OUT/npz/$tag.npz" ] || ./run_guarded.sh "sim $tag" $UVS simulate.py "$sc" "$n" "$d" "$len" "$F" 11 \
      "$OUT/npz/$tag.npz" 0.01 0.2; } > "$OUT/r5/$tag.log" 2>&1
  [ -s "$OUT/npz/$tag.npz" ] && ./run_guarded.sh "fit $tag" $UVP fit_size.py "$OUT/npz/$tag.npz" \
    "$OUT/r5/$tag.json" >> "$OUT/r5/$tag.log" 2>&1
  log "$(tail -1 "$OUT/r5/$tag.log")"
  grep -q "fit $tag exit=0" "$OUT/r5/$tag.log" && touch "$OUT/r5/$tag.done"
}

r6() {  # tag cells
  local tag=$1 cells=$2
  [ -e "$OUT/r6/${tag}_c$cells.done" ] && return
  [ -e "$OUT/r5/$tag.done" ] || { log "r6 $tag: no R5 cohort"; return; }
  export LIMIT_GB=48
  SFS_CELLS=$cells ./run_guarded.sh "r6 ${tag}_c$cells" $UVP seed_vs_grid.py "$OUT/npz/$tag.npz" \
    "$OUT/r6/${tag}_c$cells.json" 500 > "$OUT/r6/${tag}_c$cells.log" 2>&1
  log "$(tail -1 "$OUT/r6/${tag}_c$cells.log")"
  grep -q "exit=0" "$OUT/r6/${tag}_c$cells.log" && touch "$OUT/r6/${tag}_c$cells.done"
}

r7() {  # tag
  local tag=$1
  [ -e "$OUT/r7/$tag.done" ] && return
  [ -e "$OUT/r5/$tag.done" ] || { log "r7 $tag: no R5 cohort"; return; }
  export LIMIT_GB=48
  ./run_guarded.sh "r7 $tag" $UVP cost_probe.py "$OUT/npz/$tag.npz" 20000 > "$OUT/r7/$tag.log" 2>&1
  log "$(tail -2 "$OUT/r7/$tag.log" | head -1)"
  grep -q "exit=0" "$OUT/r7/$tag.log" && touch "$OUT/r7/$tag.done"
}

load1() { cut -d' ' -f1 /proc/loadavg | cut -d. -f1; }
big_running() { pgrep -fc "sfs_r5_r7/npz/[a-z]*_n500_" || true; }
throttle() {  # [big]
  while [ "$(jobs -rp | wc -l)" -ge "$JOBS" ] || [ "$(load1)" -ge "$MAX_LOAD" ] \
     || { [ "${1:-}" = big ] && [ "$(big_running)" -ge $((BIG * 3)) ]; }; do sleep 20; done
  sleep 60
}
# big_running counts processes: each job shows as run_guarded, uv and python, so 3 per job.
# The sim's command line names its output npz, the fit's its input, so both are counted.

log "start; load $(cut -d' ' -f1-3 /proc/loadavg)"
for sc in neutral refintro; do for fl in F0 Fmix; do
  throttle; r5 $sc 63 30 $fl &
done; done
for d in 3 30; do for fl in F0 Fmix; do for sc in neutral refintro; do
  throttle big; r5 $sc 500 $d $fl &
done; done; done
wait
log "R5 rerun done"
for sc in neutral refintro; do for cells in 120 18; do
  throttle big; r6 ${sc}_n500_d3_F0 $cells &
done; done
wait
for tag in neutral_n500_d3_F0 neutral_n500_d30_F0 neutral_n500_d3_Fmix neutral_n500_d30_Fmix; do r7 $tag; done
log "all done"
