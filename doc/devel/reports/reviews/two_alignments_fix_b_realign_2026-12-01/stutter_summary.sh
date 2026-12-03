#!/usr/bin/env bash
# stutter_summary.sh <arm...>: outcome counts over segments and bundles, per arm.
W=/Users/jose/devel/pop_var_caller-cq-fix-b-realign/tmp/stutter
for a in "$@"; do
  for f in score_summary score_bundle_summary; do
    awk -F'\t' -v a=$a -v f=$f 'NR==1{for(i=1;i<=NF;i++)h[$i]=i; next}{c[$(h["outcome"])]+=$(h["cells"])} END{printf "%s\t%s", a, f; n=split("right length_right wrong called_reference false_call no_call ref_right",o," "); for(i=1;i<=n;i++) printf "\t%s=%d", o[i], c[o[i]]; print ""}' $W/$a/view/$f.tsv
  done
done
