#!/bin/bash
# The structured cohort (benchmarks/cohort_groups/structured_sim) with each read group's
# contamination fitted, base and segments arms. Owner's go-ahead 2026-12-13, after
# structsim_segments.sh showed the contaminated samples' false heterozygotes nearly doubling under
# segments when contamination is not fitted.
#
# Reuses principled-ma's reads, catalog and psps (read-only). Per case: a fit with every sample in
# one sequencing batch (the cohort's design: run.sh), started from principled's fit as run.sh
# does; then call-from-psps without segments (base) and with them (az); then the scorer.
# With WAIT_FOR_SUITE=1, waits until the suite's smaller groups (run_wp_{depths,trtrio,stutter}.log)
# have ended (the first launch, from the windowed-priors worktree). The base arm sets
# PVC_AUTOZYGOSITY=off: the windowed inbreeding is on by default since c097cbb3.
#
# Usage, on rick: W=~/pop_var_caller-windowed-priors bash <this script>
set -uo pipefail
W=${W:-$(cd "$(dirname "$0")/../.." && pwd)}
SRC=$HOME/pop_var_caller-principled-ma/tmp/structsim
TOP=$W/tmp/structsim_contam
PVC=$W/target-container/release/pvc
SIMDIR=$W/benchmarks/cohort_groups/structured_sim
export PATH=$HOME/.local/bin:$PATH
PARALLEL=2
mkdir -p $TOP
log() { echo "$(date '+%F %T') $*" >> $TOP/run.log; }
if [ "${WAIT_FOR_SUITE:-0}" = 1 ]; then
  for g in depths trtrio stutter; do
    until grep -q "^exit=" ~/run_wp_$g.log 2>/dev/null; do sleep 300; done
  done
fi
log "start $(git -C $W log -1 --format=%h)"
fit() {
  fst=$1 d=$2 c=$3
  P=$SRC/fst$fst/principled; F=$TOP/fst$fst/$d/$c; mkdir -p $F
  [ -s $F/params.toml ] && return 0
  args=(); while read -r s _; do args+=(--psp $P/runs/$d/psps/$s.psp); done < $P/runs/$d/$c/batches_run.tsv
  start=$(date +%s)
  $PVC estimate-parameters --reference $P/sim/reference.fa --catalog $P/catalog/reference.repeats.parquet \
    "${args[@]}" --sequencing-batches $P/runs/$d/$c/batches_run.tsv \
    --start-from $P/runs/$d/$c/params_run.toml --threads 4 --output $F/params.toml.partial \
    --log $F/fit.log --force --quiet 2> $F/fit.time || { log "FAILED fit $fst $d $c"; return 1; }
  mv $F/params.toml.partial $F/params.toml
  log "fit $fst $d $c $(( $(date +%s) - start )) s"
}
call() {
  fst=$1 d=$2 c=$3 arm=$4
  P=$SRC/fst$fst/principled; F=$TOP/fst$fst/$d/$c; D=$F/$arm; mkdir -p $D
  [ -s $D/calls.vcf.gz.score.tsv ] && return 0
  cp $F/params.toml $D/params.toml
  args=(); while read -r s _; do args+=(--psp $P/runs/$d/psps/$s.psp); done < $P/runs/$d/$c/batches_run.tsv
  mode=off; [ $arm = az ] && mode=estimate-and-call
  env PVC_AUTOZYGOSITY=$mode PVC_AUTOZYGOSITY_UNTRUSTWORTHY=not_inbred PVC_AUTOZYGOSITY_KEEP_EMISSIONS=0 \
    $PVC call-from-psps --reference $P/sim/reference.fa \
    --catalog $P/catalog/reference.repeats.parquet "${args[@]}" --parameters $D/params.toml \
    --threads 4 --output $D/calls.vcf.gz --log $D/call.log --tmp-dir $D --force --quiet \
    2> $D/call.time || { log "FAILED call $fst $d $c $arm"; return 1; }
  uv run --quiet --no-project python $SIMDIR/score.py $P/sim $P/sim/reference.fa \
    $D/calls.vcf.gz $D/calls.vcf.gz.score.tsv || { log "FAILED score $fst $d $c $arm"; return 1; }
  log "done $fst $d $c $arm $(grep -h '^autozygosity: samples by outcome' $D/call.time)"
}
job() { fit $1 $2 $3 && call $1 $2 $3 base && call $1 $2 $3 az; }
export -f job fit call log; export SRC TOP PVC SIMDIR
for fst in 0 0.05 0.25; do for d in 3x 10x 30x; do for c in all ten; do
  echo "$fst $d $c"; done; done; done | xargs -P $PARALLEL -L 1 bash -c 'job $0 $1 $2'
log "all done"
