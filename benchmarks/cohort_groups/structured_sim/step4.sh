#!/bin/bash
# Step 4 of doc/devel/ng/impl_plan/cohort_groups_prior.md: one simulated structured cohort, called
# by main and by this branch from the same psps, and scored against the simulation's truth.
#
#   step4.sh <work dir> <F_ST> <pvc of main> <pvc of this branch> <tomato reference FASTA>
#
# The cohort is simulate.py's: 48 samples in three groups (24, 16, 10) of inbred, outbred, admixed
# and contaminated samples over 3 Mb of SL4.0ch01. Depths 10x and 3x, thinned from 30x; cohorts
# `all` (48) and `ten`. Each fit and call runs 4 threads, PARALLEL of them at a time (default 6).
set -uo pipefail
here=$(cd "$(dirname "$0")" && pwd)
W=$1; FST=$2; MAIN=$3; BRANCH=$4; GENOME=$5
PARALLEL=${PARALLEL:-6}; export JOBS=${JOBS:-16}
log() { echo "$(date +%T) $*" >> "$W/step4.log"; }
mkdir -p "$W/sim"
if [ ! -s "$W/sim/reference.fa" ]; then
  samtools faidx "$GENOME" SL4.0ch01:8000001-11000000 | sed '1s/.*/>SL4.0ch01_8M/' > "$W/sim/reference.fa"
fi
[ -s "$W/sim/truth.vcf.gz" ] || { log plan; SEED=7 "$here/run.sh" "$W" none plan "$FST"; }
log reads; "$here/run.sh" "$W" none reads
log ladder; "$here/run.sh" "$W" none ladder
[ -s "$W/catalog/reference.repeats.parquet" ] || { log catalog; "$here/run.sh" "$W" "$MAIN" catalog; }
for d in 10x 3x; do log psps $d; "$here/run.sh" "$W" "$MAIN" psps $d; done
job() {
  d=$1; c=$2; arm=$3
  pvc=$MAIN; [ "$arm" = groups ] && pvc=$BRANCH
  D=$W/runs/$d/$c
  [ -s "$D/params_$arm.toml" ] || "$here/run.sh" "$W" "$pvc" fit "$d" "$c" "$arm" || { log FAILED fit $d $c $arm; return; }
  [ -s "$D/calls_$arm.vcf.gz" ] || "$here/run.sh" "$W" "$pvc" call "$d" "$c" "$arm" || { log FAILED call $d $c $arm; return; }
  [ -s "$D/calls_$arm.score.tsv" ] || uv run --quiet --no-project python "$here/score.py" "$W/sim" \
    "$W/sim/reference.fa" "$D/calls_$arm.vcf.gz" "$D/calls_$arm.score.tsv" || log FAILED score $d $c $arm
  log done $d $c $arm
}
export -f job log; export W MAIN BRANCH here
for d in 10x 3x; do for c in all ten; do for arm in main groups; do echo "$d $c $arm"; done; done; done \
  | xargs -P "$PARALLEL" -L 1 bash -c 'job $0 $1 $2'
log finished
