#!/bin/bash
# run_half.sh <half: A|B> [arm to keep the psp files of, e.g. principled.3x]
# The six arms of one half, one after the other, then the allele tables, the singleton
# extraction and the reads at every singleton position. The psp files of an arm are deleted as
# soon as its calls are written (they are 15 to 40 GB an arm), except the arm named.
set -u
. "$(dirname "$0")/config.sh"
S=$(dirname "$0")
half=$1; keep=${2:-none}
for arm in principled.full main.full main.3x main.10x principled.10x principled.3x; do
  build=${arm%%.*}; depth=${arm#*.}
  $S/run_arm.sh $half $build $depth || { echo "$half $arm FAILED"; exit 1; }
  if [ "$arm" != "$keep" ]; then
    for f in $W/runs/$half/$arm/psps/*.psp; do [ -f "$f" ] && rm "$f"; done
  fi
done
wait_for_load
$S/alleles.sh $half
python3 $S/singletons.py extract $half || exit 1
for level in 3x 10x; do
  wait_for_load
  xargs -P $THREADS -I{} python3 $S/singletons.py reads $half $level {} < $IN/samples.txt
done
echo "half $half done"
