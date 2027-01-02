#!/bin/bash
# Gauss–Jacobi against the fixed grid (quad_vs_grid.py) over a set of simulated cohorts, one at a
# time under the memory guard. Tags: <scenario>_n<samples>_d<depth>; bottleneck cohorts get F = 0.9.
# usage: run_quad_vs_grid.sh <out dir> <tag>...
set -u
OUT=$(cd "$1" && pwd); shift
cd "$(dirname "$0")"
for tag in "$@"; do
  [ -s "$OUT/$tag.json" ] && continue
  sc=${tag%%_n*}; rest=${tag#*_n}; n=${rest%%_d*}; dp=${rest#*_d}
  F=0; [ "$sc" = bottleneck ] && F=0.9
  len=10; rows=60000; [ "$n" -ge 63 ] && len=2.5; [ "$n" -ge 500 ] && { len=0.3; rows=10000; }  # memory: under 2 GB
  npz="$OUT/$tag.npz"
  [ -s "$npz" ] || ./run_guarded.sh "sim $tag" uv run --no-project --with msprime --with numpy --with scipy \
    python simulate.py "$sc" "$n" "$dp" "$len" "$F" 11 "$npz" 0.01 0.2 || exit 1
  ./run_guarded.sh "quad $tag" uv run --no-project --with numpy --with scipy python \
    quad_vs_grid.py "$npz" "$OUT/$tag.json" "$rows" > "$OUT/$tag.log" 2>&1
  tail -1 "$OUT/$tag.log"
done
echo all done
