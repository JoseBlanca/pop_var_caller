#!/bin/bash
# rescore.sh <cohort dir>...: score2.<callset>.tsv for every call set present, with the current score.py
S=$HOME/pop_var_caller-interaction/doc/devel/ng/research/neighbour_evidence/interaction
for D in "$@"; do
  pop=$(basename "$D" | sed -E 's/_[0-9]+x(_c)?$//'); P=$HOME/pvc_interaction/pop/$pop
  for v in $(cd "$D" && ls *.off.vcf.gz *.on.vcf.gz beagle/phased.vcf.gz stitch/calls.vcf.gz 2>/dev/null); do
    out=$D/score2.$(echo "${v%.vcf.gz}" | tr / _).tsv
    [ -s "$out" ] || ~/.local/bin/uv run --no-project python "$S/score.py" "$P/sim/truth.vcf.gz" "$D/$v" "$D/depth.tsv.gz" "$D/groups.tsv" > "$out"
  done
done
