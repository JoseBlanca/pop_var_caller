#!/bin/bash
# Step 4's cohort-size sweep (cohort_groups_prior.md §7, owner 2026-12-09): on a cohort step4.sh has
# simulated, cohorts of N samples spread evenly over the three groups (alternating outbred and
# inbred within each, the smallest group capped at what it holds), called by main and by this branch
# with the Wigner rule's margin at 1.5 (the default) and at 1.0 (PVC_GROUP_NOISE_MARGIN, a switch
# that existed in d47bf6f7..dc504d12 only; the owner kept 1.5 on 2026-12-10 and it was removed).
#
#   sweep.sh <work dir> <pvc of main> <pvc of this branch> <depth> <sizes...>
set -uo pipefail
here=$(cd "$(dirname "$0")" && pwd)
W=$1; MAIN=$2; BRANCH=$3; DEPTH=$4; shift 4; SIZES=$*
PARALLEL=${PARALLEL:-3}
log() { echo "$(date +%T) $*" >> "$W/sweep.log"; }
mkdir -p "$W/cohorts"
all=$(uv run --quiet --with numpy python "$here/simulate.py" samples)
for n in $SIZES; do
  f=$W/cohorts/n$n.txt; [ -s "$f" ] && continue
  python3 - "$n" $all > "$f" <<'PY'
import sys
n = int(sys.argv[1]); names = sys.argv[2:]
groups = {}
for g in "ABC":
    out = [s for s in names if s.startswith(f"out{g}")]
    inb = [s for s in names if s.startswith(f"inb{g}")]
    mixed = [x for pair in zip(out, inb) for x in pair] + out[len(inb):] + inb[len(out):]
    groups[g] = mixed
take = {g: 0 for g in "ABC"}
while sum(take.values()) < n:
    for g in "ABC":
        if sum(take.values()) < n and take[g] < len(groups[g]):
            take[g] += 1
print("\n".join(s for g in "ABC" for s in groups[g][:take[g]]))
PY
done
job() {
  n=$1; arm=$2; c=sub:n$n; D=$W/runs/$DEPTH/$c
  case $arm in
    main) pvc=$MAIN; env=() ;;
    margin15) pvc=$BRANCH; env=() ;;
    margin10) pvc=$BRANCH; env=(PVC_GROUP_NOISE_MARGIN=1.0) ;;
  esac
  [ -s "$D/params_$arm.toml" ] || env ${env[@]+"${env[@]}"} "$here/run.sh" "$W" "$pvc" fit "$DEPTH" "$c" "$arm" || { log FAILED fit $n $arm; return; }
  [ -s "$D/calls_$arm.vcf.gz" ] || "$here/run.sh" "$W" "$pvc" call "$DEPTH" "$c" "$arm" || { log FAILED call $n $arm; return; }
  [ -s "$D/calls_$arm.score.tsv" ] || uv run --quiet --no-project python "$here/score.py" "$W/sim" \
    "$W/sim/reference.fa" "$D/calls_$arm.vcf.gz" "$D/calls_$arm.score.tsv" || log FAILED score $n $arm
  log done $n $arm
}
export -f job log; export W MAIN BRANCH DEPTH here
for n in $SIZES; do for arm in main margin15 margin10; do echo "$n $arm"; done; done \
  | xargs -P "$PARALLEL" -L 1 bash -c 'job $0 $1'
log finished
