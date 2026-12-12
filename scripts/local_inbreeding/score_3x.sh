#!/bin/bash
# Score the ~3x calls of the het-block samples against the same samples at full depth (truth where the
# full-depth fit and F=0 runs agree at GQ >= 20), for arm B = f0het (F = 0) and B = fbg (F from sites
# outside blocks), A = fit (the fitted genome-wide F). Also the shallow second run of SRS3394641
# against its deep first run, at full depth.
set -euo pipefail
T=/Users/jose/devel/pop_var_caller-local-inbreeding/tmp
S=/Users/jose/devel/pop_var_caller-local-inbreeding/scripts/local_inbreeding
H=(SRS3394606 SRS3394707 SRS3394598 SRS3394701 SRS3394699 SRS3394698 SRS3394697 SRS3394695 SRS3394641 SRS3394641_SRR7279529)
for arm in f0het fbg; do
  out=$T/score_t63x3f_fit_vs_$arm.tsv; : > $out
  for s in "${H[@]}"; do
    uv run $S/truth_check.py $T/t63f/calls/fit/calls.vcf.gz $T/t63f/calls/f0het/calls.vcf.gz $s \
      $T/t63x3f/calls/fit/calls.vcf.gz $T/t63x3f/calls/$arm/calls.vcf.gz $s >> $out
  done
  out=$T/score_t63f_pair_fit_vs_$arm.tsv
  uv run $S/truth_check.py $T/t63f/calls/fit/calls.vcf.gz $T/t63f/calls/f0het/calls.vcf.gz SRS3394641 \
    $T/t63f/calls/fit/calls.vcf.gz $T/t63f/calls/$arm/calls.vcf.gz SRS3394641_SRR7279529 > $out
done
