#!/bin/bash
# Per-site points (adaptive_vs_exact.py) on every cohort quad_vs_grid.py ran on, same rows.
# usage: run_adaptive_vs_exact.sh <quad dir> <grid2 dir>
set -u
Q=$(cd "$1" && pwd); G=$2
cd "$(dirname "$0")"
mkdir -p "$Q/adaptive"
for j in "$Q"/*.json; do
  tag=$(basename "$j" .json)
  npz="$Q/$tag.npz"; [ -s "$npz" ] || npz="$G/$tag.npz"
  n=${tag#*_n}; n=${n%%_d*}
  rows=60000; [ "$n" -ge 200 ] && rows=10000; [ "$n" -ge 1000 ] && rows=3000
  ./run_guarded.sh "adaptive $tag" uv run --no-project --with numpy --with scipy python \
    adaptive_vs_exact.py "$npz" "$j" "$Q/adaptive/$tag.json" "$rows" > "$Q/adaptive/$tag.log" 2>&1
  tail -1 "$Q/adaptive/$tag.log"
done
echo all done
