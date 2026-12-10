#!/bin/bash
# Regional grid: 10 Mb genomes, spectra per region (200 kb and 1 Mb) against genome-wide ones,
# held-out reads and genotypes. 2 jobs at a time, one thread each.
# usage: run_regions.sh <out dir>
set -u
OUT=$1; mkdir -p "$OUT"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
UV="uv run --no-project --with msprime --with numpy --with scipy python"
job() {
  local sc=$1 n=$2 d=$3
  local F=0; [ "$sc" = crop ] && F=0.9
  local tag=${sc}_n${n}_d${d}
  { [ -s "$OUT/$tag.npz" ] || $UV simulate.py "$sc" "$n" "$d" 10 "$F" 11 "$OUT/$tag.npz" 0.02 > "$OUT/$tag.log" 2>&1; } &&
  for r in 200000 1000000; do
    [ -s "$OUT/${tag}_r$r.json" ] || $UV evaluate.py "$OUT/$tag.npz" "$OUT/${tag}_r$r.json" --F-from-truth --genotypes --regions $r >> "$OUT/$tag.log" 2>&1
  done
}
for n in 1 5 20 63; do for d in 3 10; do for sc in refintro structured crop; do
  while [ "$(jobs -rp | wc -l)" -ge 2 ]; do sleep 5; done
  job $sc $n $d &
done; done; done
wait
echo done
