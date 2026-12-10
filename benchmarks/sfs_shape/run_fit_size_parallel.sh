#!/bin/bash
# The window-size test on a shared server: cohorts in parallel, JOBS at a time, one thread each,
# each step under a memory guard (LIMIT_GB, default 3). Cohorts already done are skipped.
# usage: run_fit_size_parallel.sh <out dir> <jobs> "<depths>" "<samples>" <scenario>...
set -u
OUT=$(mkdir -p "$1" && cd "$1" && pwd); JOBS=$2; DEPTHS=$3; SAMPLES=$4; shift 4
cd "$(dirname "$0")"
export LIMIT_GB=${LIMIT_GB:-3}
UV=${UV:-uv}
one() {
  local sc=$1 n=$2 d=$3 tag=${1}_n${2}_d${3} len=100
  [ "$n" -ge 5 ] && len=50
  [ -e "$OUT/$tag.done" ] && return
  { [ -s "$OUT/$tag.npz" ] || ./run_guarded.sh "sim $tag" $UV run --no-project --with msprime --with numpy --with scipy python \
      simulate.py "$sc" "$n" "$d" "$len" 0 11 "$OUT/$tag.npz" 0.01 0.2; } > "$OUT/$tag.log" 2>&1
  ./run_guarded.sh "fit $tag" $UV run --no-project --with numpy --with scipy python \
    fit_size.py "$OUT/$tag.npz" "$OUT/$tag.json" >> "$OUT/$tag.log" 2>&1
  tail -1 "$OUT/$tag.log"
  grep -q "fit $tag exit=0" "$OUT/$tag.log" && touch "$OUT/$tag.done"
}
for d in $DEPTHS; do for n in $SAMPLES; do for sc in "$@"; do
  while [ "$(jobs -rp | wc -l)" -ge "$JOBS" ]; do sleep 5; done
  one "$sc" "$n" "$d" &
done; done; done
wait
echo all done
