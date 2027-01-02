#!/bin/bash
# R1/R2 of the windowed-spectrum spec on the laptop: one cohort at a time, each step under the
# memory guard (LIMIT_GB, default 2) and one thread. Simulates a cohort first if its .npz is missing
# (seed 11, as the window-size runs). Cohorts already done are skipped.
# usage: run_seed_vs_grid.sh <out dir> <tag>...   tag = <scenario>_n<samples>_d<depth>
# inputs are looked for in ../../tmp/fitsize and ../../tmp/regions, else simulated into <out dir>
set -u
OUT=$(cd "$1" && pwd); shift
cd "$(dirname "$0")"
ROOT=$(cd ../.. && pwd)
for tag in "$@"; do
  [ -e "$OUT/$tag.done" ] && continue
  npz=""
  for d in "$ROOT/tmp/fitsize" "$ROOT/tmp/regions" "$OUT"; do
    [ -s "$d/$tag.npz" ] && { npz="$d/$tag.npz"; break; }
  done
  if [ -z "$npz" ]; then
    sc=${tag%%_n*}; rest=${tag#*_n}; n=${rest%%_d*}; dp=${rest#*_d}
    len=100; [ "$n" -ge 5 ] && len=50
    npz="$OUT/$tag.npz"
    ./run_guarded.sh "sim $tag" uv run --no-project --with msprime --with numpy --with scipy python \
      simulate.py "$sc" "$n" "$dp" "$len" 0 11 "$npz" 0.01 0.2 || exit 1
  fi
  ./run_guarded.sh "r1 $tag" uv run --no-project --with numpy --with scipy python \
    seed_vs_grid.py "$npz" "$OUT/$tag.json" 500 > "$OUT/$tag.log" 2>&1
  tail -1 "$OUT/$tag.log"
  grep -q "exit=0" "$OUT/$tag.log" && touch "$OUT/$tag.done" || exit 1
done
echo all done
