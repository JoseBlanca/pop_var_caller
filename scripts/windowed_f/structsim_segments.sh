#!/bin/bash
# The structured cohort of benchmarks/cohort_groups/structured_sim, called with the windowed
# inbreeding: a third arm beside main and principled (430dccfa) at their defaults, which
# ~/pop_var_caller-principled-ma/tmp/run_structsim_compare.sh ran overnight 2026-12-12 to 13.
#
# Reuses that run's reads, catalog, psps and fitted parameters (read-only; this branch changes
# neither psp generation nor the fit), and calls each case twice:
#   az         PVC_AUTOZYGOSITY=estimate-and-call, frequencies from the whole cohort
#   az_groups  the same, each sample against its own genetic groups' frequency (only where the fit
#              found more than one group)
# principled's own calls (calls_run.vcf.gz) are the base arm: with the feature off this branch writes
# the same bytes. Samples whose segments are untrustworthy are called at inbreeding 0
# (PVC_AUTOZYGOSITY_UNTRUSTWORTHY=not_inbred) instead of halting the run; each run's outcome line
# says how many.
#
# Usage, on rick, from this worktree: scripts/windowed_f/structsim_segments.sh
set -uo pipefail
W=${W:-$(cd "$(dirname "$0")/../.." && pwd)}
SRC=$HOME/pop_var_caller-principled-ma/tmp/structsim
TOP=$W/tmp/structsim_segments
PVC=$W/target-container/release/pvc
SIMDIR=$W/benchmarks/cohort_groups/structured_sim
export PATH=$HOME/.local/bin:$PATH
PARALLEL=2
mkdir -p $TOP
log() { echo "$(date '+%F %T') $*" >> $TOP/run.log; }
groups_of() {
  awk '/^\[population_structure\]/ { s = 1; next } /^\[/ { s = 0 } s && /^groups = / { print $3; f = 1 }
       END { if (!f) print 1 }' $1
}
job() {
  fst=$1 d=$2 c=$3 arm=$4
  P=$SRC/fst$fst/principled; D=$TOP/fst$fst/$d/$c/$arm; mkdir -p $D
  [ -s $D/calls.vcf.gz.score.tsv ] && return
  if [ $arm = az_groups ] && [ "$(groups_of $P/runs/$d/$c/params_run.toml)" -le 1 ]; then
    log "skip $fst $d $c az_groups: one group"; return
  fi
  cp $P/runs/$d/$c/params_run.toml $D/params.toml
  # 430dccfa wrote format 12; the binary at 00ac9324 adds [autozygosity] without raising the
  # version (fixed after), so raise it here: format 13 differs from 12 only by that section.
  sed -i "s/^format_version = 12\$/format_version = 13/" $D/params.toml
  args=(); while read -r s _; do args+=(--psp $P/runs/$d/psps/$s.psp); done < $P/runs/$d/$c/batches_run.tsv
  frequencies=; [ $arm = az_groups ] && frequencies=groups
  start=$(date +%s)
  env PVC_AUTOZYGOSITY=estimate-and-call ${frequencies:+PVC_AUTOZYGOSITY_FREQUENCIES=$frequencies} \
    PVC_AUTOZYGOSITY_UNTRUSTWORTHY=not_inbred PVC_AUTOZYGOSITY_KEEP_EMISSIONS=0 \
    $PVC call-from-psps --reference $P/sim/reference.fa \
    --catalog $P/catalog/reference.repeats.parquet "${args[@]}" --parameters $D/params.toml \
    --threads 4 --output $D/calls.vcf.gz --log $D/call.log --tmp-dir $D --force --quiet \
    2> $D/call.time || { log "FAILED call $fst $d $c $arm"; return; }
  echo "wall_seconds $(( $(date +%s) - start ))" >> $D/call.time
  uv run --quiet --no-project python $SIMDIR/score.py $P/sim $P/sim/reference.fa \
    $D/calls.vcf.gz $D/calls.vcf.gz.score.tsv || { log "FAILED score $fst $d $c $arm"; return; }
  log "done $fst $d $c $arm $(grep -h '^autozygosity: samples by outcome' $D/call.time)"
}
export -f job log groups_of; export SRC TOP PVC SIMDIR
log "start $(git -C $W log -1 --format=%h)"
for fst in 0 0.05 0.25; do for d in 3x 10x 30x; do for c in all ten; do for arm in az az_groups; do
  echo "$fst $d $c $arm"; done; done; done; done | xargs -P $PARALLEL -L 1 bash -c 'job $0 $1 $2 $3'
log "all done"
