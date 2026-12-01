#!/usr/bin/env bash
# run_all.sh: every measurement of this report for the build that writes low-quality window-flank
# bases as unknown (arm final7, commit of this report), calling the earlier reports' scripts
# unchanged where they apply. At most 4 threads at once. The psps are written once, by
# psp_measure.sh (arm final6: the same psp writer as final7, whose changes are all at calling);
# tmp/psp/tomato/final7 is a link to them.
set -uo pipefail
W=/Users/jose/devel/pop_var_caller-cq-fix-a-window
R=$W/doc/devel/reports/reviews
FC=$R/two_alignments_fix_a_flank_candidates_2026-12-01
FW=$R/two_alignments_fix_a_window_2026-12-01
F1=$R/two_alignments_fix_a_final_2026-12-01
S=$R/two_alignments_fix_a_final2_2026-12-01
arm=final7
B=$W/tmp/runs/pvc_$arm
O=$W/tmp/final2; mkdir -p $O
step() { echo "=== $* $(date +%T)"; }
step psps
bash $S/psp_measure.sh final6 $W/tmp/runs/pvc_final6 tomato   # A's psps and these, counted
bash $S/psp_measure.sh final $W/tmp/runs/pvc_final5 tomato
bash $S/psp_measure.sh final6 $W/tmp/runs/pvc_final6 hg30
bash $S/psp_measure.sh final5 $W/tmp/runs/pvc_final5 hg30
[ -e $W/tmp/psp/tomato/$arm ] || ln -s $W/tmp/psp/tomato/final6 $W/tmp/psp/tomato/$arm
step tomato_calls; bash $S/tomato_calls.sh $arm $B
step windows11
uv run --quiet python $F1/windows11.py $S/windows11.tsv \
  main=$W/tmp/flank/tomato/main/calls.vcf.gz A_before=$W/tmp/flankcand/tomato/final5/calls.vcf.gz \
  A_before_tag=$W/tmp/final/tomato_tag/calls.vcf.gz \
  $arm=$W/tmp/flankcand/tomato/$arm/calls.vcf.gz ${arm}_tag=$W/tmp/flankcand/tomato/${arm}_tag/calls.vcf.gz > $O/windows11.txt
uv run --quiet python $F1/site_ad.py SL4.0ch01:15078653,SL4.0ch04:47169660,SL4.0ch05:10783428 \
  $arm=$W/tmp/flankcand/tomato/$arm/calls.vcf.gz > $O/site_ad.txt
step hg002_calls; bash $FC/hg002_calls.sh $arm $B
step common_scoring; bash $FC/common_scoring.sh $arm
step flank_hg002; bash $FC/flank_hg002.sh $arm
step stutter; bash $FW/stutter_run.sh $arm $B
step catalogue; WORK=/Users/jose/devel/pop_var_caller-cq-two-alignments-cases/tmp/two_alignments THREADS=4 \
  bash /Users/jose/devel/pop_var_caller-cq-two-alignments-cases/benchmarks/two_alignments/run_catalogue.sh $B > $O/catalogue.out 2>&1
step done
