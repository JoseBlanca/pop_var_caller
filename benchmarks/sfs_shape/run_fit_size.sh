#!/bin/bash
# The window-size test: simulate, then fit_size.py, one cohort at a time, each step under the
# 2 GB memory guard and one thread. Cohorts already done are skipped. Smallest cohorts first.
# usage: run_fit_size.sh <out dir> <scenario>... (samples 1, 2, 5, 10; 10 reads a position)
set -u
OUT=$(cd "$1" && pwd); shift
cd "$(dirname "$0")"
for n in 1 2 5 10; do for sc in "$@"; do
  tag=${sc}_n${n}_d10
  len=100; [ "$n" -ge 5 ] && len=50
  [ -e "$OUT/$tag.done" ] && continue
  if [ ! -s "$OUT/$tag.npz" ]; then
    ./run_guarded.sh "sim $tag" uv run --no-project --with msprime --with numpy --with scipy python \
      simulate.py "$sc" "$n" 10 "$len" 0 11 "$OUT/$tag.npz" 0.01 0.2 || exit 1
  fi
  ./run_guarded.sh "fit $tag" uv run --no-project --with numpy --with scipy python \
    fit_size.py "$OUT/$tag.npz" "$OUT/$tag.json" > "$OUT/$tag.log" 2>&1
  tail -1 "$OUT/$tag.log"
  grep -q "exit=0" "$OUT/$tag.log" && touch "$OUT/$tag.done" || exit 1
done; done
echo all done
