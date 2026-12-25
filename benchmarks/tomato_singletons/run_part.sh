#!/bin/bash
# run_part.sh <part: A|B|C> [arm to keep the psp files of, e.g. principled.3x]
# The six arms of one part, one after the other, then the allele tables, the singleton
# extraction and the reads at every singleton position. The psp files of an arm are deleted as
# soon as its calls are written (they are 15 to 40 GB an arm), except the arm named.
set -u
. "$(dirname "$0")/config.sh"
S=$(dirname "$0")
part=$1; keep=${2:-none}
ARMS=${ARMS:-"principled.full main.full main.3x main.10x principled.10x principled.3x"}
for arm in $ARMS; do
  build=${arm%%.*}; depth=${arm#*.}
  $S/run_arm.sh $part $build $depth || { echo "$part $arm FAILED"; exit 1; }
  if [ "$arm" != "$keep" ]; then
    for f in $W/runs/$part/$arm/psps/*.psp; do [ -f "$f" ] && rm "$f"; done
  fi
done
wait_for_load
$S/alleles.sh $part
python3 $S/singletons.py extract $part || exit 1
for level in 3x 10x; do
  wait_for_load
  xargs -P $THREADS -I{} python3 $S/singletons.py reads $part $level {} < $IN/samples.txt
done
echo "part $part done"
