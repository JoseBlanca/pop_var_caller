#!/bin/bash
# One calling arm over a psp directory.
# usage: run_case.sh <psp dir> <reference> <catalog> <parameters> <out dir> <arm>
#   arm: base (genome-wide F) | az (PVC_AUTOZYGOSITY=estimate-and-call) | use (PVC_AUTOZYGOSITY=use)
set -euo pipefail
PSPS=$1; REF=$2; CAT=$3; PAR=$4; O=$5; ARM=$6
PVC=${PVC:-/Users/jose/devel/pop_var_caller-windowed-f/tmp/bin/pvc_az}
mkdir -p $O
args=(); for p in $PSPS/*.psp; do args+=(--psp $p); done
case $ARM in
  base) export -n PVC_AUTOZYGOSITY || true; unset PVC_AUTOZYGOSITY ;;
  az) export PVC_AUTOZYGOSITY=estimate-and-call ;;
  use) export PVC_AUTOZYGOSITY=use ;;
  estimate) export PVC_AUTOZYGOSITY=estimate ;;
esac
/usr/bin/time -l $PVC call-from-psps --reference $REF --catalog $CAT "${args[@]}" --parameters $PAR \
  --threads ${THREADS:-4} --hidden-dup-tag --output $O/calls.vcf.gz --log $O/pvc.log --tmp-dir $O \
  --force --quiet 2> $O/time.txt
