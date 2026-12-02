#!/usr/bin/env bash
# run_all.sh: every measurement of the final report for the final build (arm final5), plus the
# duplication-filter panel and 300x runs for main and A-before. At most 4 threads at once.
set -uo pipefail
W=/Users/jose/devel/pop_var_caller-cq-fix-a-window
R=$W/doc/devel/reports/reviews
FC=$R/two_alignments_fix_a_flank_candidates_2026-12-01
FW=$R/two_alignments_fix_a_window_2026-12-01
S=$R/two_alignments_fix_a_final_2026-12-01
B=$W/tmp/runs/pvc_final5
step() { echo "=== $* $(date +%T)"; }
step hg002_calls; bash $FC/hg002_calls.sh final5 $B
step common_scoring; bash $FC/common_scoring.sh final5
step flank_hg002; bash $FC/flank_hg002.sh final5
step flank_tomato; bash $FC/flank_tomato.sh final5 $B
step hg300
for a in main:pvc_main flankcand4:pvc_flankcand4 final5:pvc_final5; do bash $S/hg300.sh ${a%%:*} $W/tmp/runs/${a##*:}; done
step panels
for a in main:pvc_main flankcand4:pvc_flankcand4 final5:pvc_final5; do
  for d in 5x 30x; do
    bash $S/panel_run.sh ${a%%:*} $W/tmp/runs/${a##*:} HG002 $d & bash $S/panel_run.sh ${a%%:*} $W/tmp/runs/${a##*:} HG003 $d & wait
    bash $S/panel_run.sh ${a%%:*} $W/tmp/runs/${a##*:} HG004 $d
  done
done
uv run --no-project python $S/panel_score.py $W/tmp/final/panel/main $W/tmp/final/panel/flankcand4 $W/tmp/final/panel/final5 > $W/tmp/final/panel/scores.tsv
step stutter; bash $FW/stutter_run.sh final5 $B
step catalogue; WORK=/Users/jose/devel/pop_var_caller-cq-two-alignments-cases/tmp/two_alignments THREADS=4 \
  bash /Users/jose/devel/pop_var_caller-cq-two-alignments-cases/benchmarks/two_alignments/run_catalogue.sh $B > $W/tmp/final/catalogue.out 2>&1
step psp_hg30; bash $FW/psp_measure.sh final5 $B hg30
step psp_tomato; bash $FW/psp_measure.sh final5 $B tomato
step done
