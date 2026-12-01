#!/usr/bin/env bash
# hg002_calls.sh <arm> <pvc>: HG002 calls at 5x, 10x, 30x, 50x with fix A's hg002_run.sh (two at a
# time, --threads 2 each), then the suite's tract scorer (hg002_score.sh). Outputs in
# the worktree's tmp/hg002/<arm>/<depth>/.
set -euo pipefail
W=/Users/jose/devel/pop_var_caller-cq-fix-a-window
R=$W/doc/devel/reports/reviews/two_alignments_fix_a_window_2026-12-01
arm=$1; pvc=$2
one() { [ -s $W/tmp/hg002/$arm/$1/calls.vcf.gz ] || bash $R/hg002_run.sh $arm $pvc $1; bash $R/hg002_score.sh $arm $1 > /dev/null; echo "$arm $1 done $(date +%T)"; }
one 5x & one 10x & wait
one 30x & one 50x & wait
