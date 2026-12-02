#!/usr/bin/env bash
# run_all.sh: every measurement of fix_a_flank_handling_2026-12-02.md, in the order they were made.
# One pvc binary built from this branch (cargo build --release; copied to tmp/runs/pvc_arms4) runs
# every alternative; the environment variable PVC_FLANK_ARM picks it (src/locus_generation/mod.rs,
# `FlankArms`). Unset, the binary's outputs are fix A's as on main, byte for byte (checked at 5x,
# 10x, 30x and 50x on HG002). Inputs shared with the earlier fix-A reports are read from the
# cq-fix-a-window and cq-two-alignments-cases worktrees (catalogues, regions, main's calls, the
# flank windows, the case catalogue's inputs); everything is written under this worktree's tmp/.
set -euo pipefail
N=/Users/jose/devel/pop_var_caller-cq-flank-handling
M=$N/doc/devel/reports/reviews/fix_a_flank_handling_2026-12-02
C=/Users/jose/devel/pop_var_caller-cq-two-alignments-cases
P6=/Users/jose/devel/pop_var_caller-cq-fix-a-window/tmp/psp/tomato/final6   # fix A's tomato psps
B=$N/tmp/runs/pvc_arms4
cd $N
# HG002 at 5x/10x/30x/50x: calls, the tract scorer (old and corrected readout), the common scoring.
for a in base:- nref:nref lowq:lowq pad:pad afterrun:afterrun prior:prioralpha gprior:prior \
         gpriorhalf:prior,priorhalf gpriorsub:prior,priorsub nref_gpriorhalf:nref,prior,priorhalf \
         nref_gpriorhalf_pad:nref,prior,priorhalf,pad nref_cohorthalf:nref,prior,priorcohort,priorhalf; do
  bash $M/hg002_arm.sh ${a%%:*} $B ${a#*:}
done
for d in 5x 10x 30x 50x; do bash $M/hg002_score_cov.sh main $d; done
uv run --quiet python $M/summary_hg002.py main base nref lowq pad afterrun prior gprior gpriorhalf gpriorsub \
  nref_gpriorhalf nref_gpriorhalf_pad > $M/results/hg002_all_arms.txt
# False and true flank variants against main (the flank-SNP report's scripts).
for a in base nref pad gprior gpriorhalf afterrun nref_gpriorhalf nref_gpriorhalf_pad; do bash $M/flank_hg002.sh $a; done
# Tomato: 63 accessions x 80 regions, drop and tag mode, the 11 windows, flank changes against main.
bash $M/tomato_arm.sh base $B - $P6
bash $M/tomato_arm.sh gprior $B prior $P6
bash $M/tomato_arm.sh gpriorhalf $B prior,priorhalf $P6
bash $M/tomato_arm.sh nref $B nref write
bash $M/tomato_arm.sh nref_gpriorhalf $B nref,prior,priorhalf $N/tmp/psp/tomato/nref
bash $M/tomato_arm.sh nref_cohorthalf $B nref,prior,priorcohort,priorhalf $N/tmp/psp/tomato/nref
for a in base gprior gpriorhalf nref nref_gpriorhalf nref_cohorthalf; do bash $M/tomato_flank.sh $a; done
# The stuttering benchmark (50 samples x 15x), then its scorer.
bash $M/stutter_run.sh base $B || true
PVC_FLANK_ARM=nref,prior,priorhalf bash $M/stutter_run.sh nref_gpriorhalf $B || true
PVC_FLANK_ARM=nref,prior,priorcohort,priorhalf bash $M/stutter_run.sh nref_cohorthalf $B || true
for a in base nref_gpriorhalf nref_cohorthalf; do
  uv run --quiet --with pysam --with numpy python benchmarks/suite/lib/stutter_score_callers.py tmp/stutter/$a/view pvc=pvc.vcf.gz
done
# The two-alignment case catalogue.
WORK=$C/tmp/two_alignments THREADS=4 bash $C/benchmarks/two_alignments/run_catalogue.sh $B > tmp/catalogue/base.out 2>&1
PVC_FLANK_ARM=nref,prior,priorcohort,priorhalf WORK=$C/tmp/two_alignments THREADS=4 \
  bash $C/benchmarks/two_alignments/run_catalogue.sh $B > tmp/catalogue/best.out 2>&1
# The gate, three passes, instructions against the recorded baseline.
CQ_BIN=$B bash scripts/code_quality_oracle.sh > tmp/gate_base.out 2>&1 || true
CQ_BIN=$B PVC_FLANK_ARM=nref,prior,priorcohort,priorhalf bash scripts/code_quality_oracle.sh > tmp/gate_best.out 2>&1 || true
