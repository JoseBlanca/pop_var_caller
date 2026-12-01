#!/usr/bin/env bash
# per_run.sh <results dir>: per run (dataset x config), direct mode: cases right/split/wrong, invented.
for f in $1/*.direct.score.tsv; do
  n=$(basename $f .direct.score.tsv)
  awk -F'\t' -v n=$n 'NR>1 {c[$4]++; inv+=$11} END {printf "%s\tright %d\tsplit %d\twrong %d\tambig %d\tinvented %d\n", n, c["right"], c["split"], c["wrong"], c["ambiguous"], inv}' $f
done
