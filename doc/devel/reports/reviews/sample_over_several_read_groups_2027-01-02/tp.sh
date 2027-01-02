#!/bin/bash
# tp.sh DATASET SPLIT PARTS TAG: call KX's psps with its own parameters file, PARTS of it replaced (transplant.py)
W=/Users/jose/devel/pop_var_caller-lanes-het; I=$W/tmp/runs/base/$1; O=$W/tmp/runs/$4/$1/$2; mkdir -p $O
uv run --no-project python $W/tmp/scripts/transplant.py $I/k1/p.toml $I/$2/p.toml $O/p.toml $3 && cp $I/$2/p.toml.segments.tsv $O/p.toml.segments.tsv
MODES=fit $W/tmp/scripts/calltag.sh $1 $2 $W/target-exp/release/pvc $4 $O/p.toml; cat $O/fit.out
