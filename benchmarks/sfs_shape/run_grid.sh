#!/bin/bash
# Simulation grid: scenario × samples × depth, 3 jobs at a time, one thread each.
# usage: run_grid.sh <out dir>
set -u
OUT=$1; mkdir -p "$OUT"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
UV="uv run --no-project --with msprime --with numpy --with scipy python"
job() {
  local sc=$1 n=$2 d=$3
  local F=0; [ "$sc" = crop ] && F=0.9
  local len=2; [ "$n" -ge 1000 ] && len=1
  local tag=${sc}_n${n}_d${d}
  [ -s "$OUT/$tag.json" ] && return
  { [ -s "$OUT/$tag.npz" ] || $UV simulate.py "$sc" "$n" "$d" "$len" "$F" 7 "$OUT/$tag.npz" 0.02 > "$OUT/$tag.log" 2>&1; } &&
  $UV evaluate.py "$OUT/$tag.npz" "$OUT/$tag.json" --F-from-truth --genotypes >> "$OUT/$tag.log" 2>&1
}
for n in 5 20 63 200 1000; do for d in 3 10 30; do for sc in neutral crop structured admixed refintro bottleneck; do
  while [ "$(jobs -rp | wc -l)" -ge 3 ]; do sleep 5; done
  job $sc $n $d &
done; done; done
wait
echo done
