#!/bin/bash
# Per-window curve-plus-peak models (peak.py) on the three tomato cohorts, one job each, one thread each.
set -u
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
W=/Users/jose/devel/pop_var_caller-windowed-f-en2/tmp/m
O=../../tmp/counts
run() { uv run --no-project --with numpy --with scipy python peak.py $O/$1.npz $O/$1.eval.json $W/$1/params.toml $2 $O/$1.peak4.json > $O/$1.peak4.log 2>&1; echo "$1 exit=$?"; }
run t2 200000 &
run t63f 100000 &
run t63x3f 100000 &
wait
