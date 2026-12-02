#!/usr/bin/env bash
# final_check.sh: the measurement set once more on the merge-ready build (no switches), checked
# against the measured arm nref + cohort-aware half-strength prior (run_all.sh at 069cce05).
set -euo pipefail
N=/Users/jose/devel/pop_var_caller-cq-flank-handling
M=$N/doc/devel/reports/reviews/fix_a_flank_handling_2026-12-02
C=/Users/jose/devel/pop_var_caller-cq-two-alignments-cases
cd $N
cargo build --release --bin pvc && cp target/release/pvc tmp/runs/pvc_final
B=$N/tmp/runs/pvc_final
bash $M/hg002_arm.sh final $B -
for d in 5x 10x 30x 50x; do
  cmp <(zcat < tmp/hg002/final/$d/calls.vcf.gz | grep -v "^##") <(zcat < tmp/hg002/nref_cohorthalf/$d/calls.vcf.gz | grep -v "^##")
done
bash $M/flank_hg002.sh final
uv run --quiet python $M/summary_hg002.py main base nref_gpriorhalf final > tmp/final_hg002.txt
bash $M/tomato_arm.sh final $B - write
bash $M/tomato_flank.sh final
bash $M/stutter_run.sh final $B || true
uv run --quiet --with pysam --with numpy python benchmarks/suite/lib/stutter_score_callers.py tmp/stutter/final/view pvc=pvc.vcf.gz
WORK=$C/tmp/two_alignments THREADS=4 bash $C/benchmarks/two_alignments/run_catalogue.sh $B > tmp/catalogue/final.out 2>&1
CQ_BIN=$B bash scripts/code_quality_oracle.sh > tmp/gate_final.out 2>&1 || true
