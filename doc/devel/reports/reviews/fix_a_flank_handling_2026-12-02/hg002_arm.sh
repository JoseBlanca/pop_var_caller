#!/usr/bin/env bash
# hg002_arm.sh <arm> <pvc> <PVC_FLANK_ARM flags or "-">: HG002 calls at 5x, 10x, 30x, 50x (all four at
# once, --threads 2 each) with fix A's hg002_run.sh, the suite's tract scorer, and the common
# scoring (haplotypes over tract +-15, atomised score, losses against main).
set -euo pipefail
N=/Users/jose/devel/pop_var_caller-cq-flank-handling
M=$N/doc/devel/reports/reviews/fix_a_flank_handling_2026-12-02
arm=$1; pvc=$2; flags=$3; [ "$flags" = - ] && flags=
one() { [ -s $N/tmp/hg002/$arm/$1/calls.vcf.gz ] || bash $M/hg002_run.sh $arm $pvc $1 PVC_FLANK_ARM=$flags; bash $M/hg002_score.sh $arm $1 > /dev/null; bash $M/hg002_score_cov.sh $arm $1; }
one 5x & one 10x & one 30x & one 50x & wait
bash $M/common_scoring.sh $arm > /dev/null 2>&1
echo "$arm done $(date +%T)"
