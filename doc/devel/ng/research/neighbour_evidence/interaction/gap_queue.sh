#!/bin/bash
# usage: gap_queue.sh <file of lines "tag ENV=V ENV=V">  — each line's gap_run.sh over $COHORTS,
# P lines at a time (default 2, T=4 each).
S=$HOME/pop_var_caller-interaction/doc/devel/ng/research/neighbour_evidence/interaction
COHORTS=${COHORTS:-"out_5x out_2x f2_2x f2_1x lines_2x self50_5x"}
run_line() {
  set -- $1
  tag=$1; shift
  env "$@" T=4 "$S/gap_run.sh" "$tag" $COHORTS
  echo "$tag done $(date +%T)"
}
export -f run_line; export S COHORTS
grep -v '^#' "$1" | grep . | xargs -P "${P:-2}" -I{} bash -c 'run_line "{}"'
