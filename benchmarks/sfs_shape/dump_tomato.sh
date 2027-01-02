#!/bin/bash
# Every position of the tomato cohorts' psps (dump_psps.py), one cohort after another.
set -eu
B=/Users/jose/devel/pop_var_caller-windowed-f-en2/tmp/bin/pvc_wen2
W=/Users/jose/devel/pop_var_caller-windowed-f-en2/tmp/m
M=/Users/jose/devel/pop_var_caller-mate-overlap/tmp/tomato
O=../../tmp/counts
export OMP_NUM_THREADS=1
mkdir -p $O
run() { uv run --no-project --with numpy --with pandas python dump_psps.py "$@"; }
[ -s $O/t2.npz ] || run $B ../tomato2/regions_n160_200kb.bed $W/t2/az/calls.vcf.gz $O/t2.npz $W/psps/t2/*.psp > $O/t2.log 2>&1
[ -s $O/t63f.npz ] || run $B ../tomato1/regions.bed $W/t63f/az/calls.vcf.gz $O/t63f.npz $M/t63f_mo/psps/*.psp > $O/t63f.log 2>&1
[ -s $O/t63x3f.npz ] || run $B ../tomato1/regions.bed $W/t63x3f/az/calls.vcf.gz $O/t63x3f.npz $M/t63x3f_mo/psps/*.psp > $O/t63x3f.log 2>&1
