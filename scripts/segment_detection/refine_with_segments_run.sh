#!/bin/bash
# run.sh: simulated cohorts at 3 and 10 reads, then tomato (0-30 Mb, 63 accessions, full and 3x). Four arms of the calling step:
# plain: with segments, no refinement; keep: both, the carriers' ./. kept; fill: both, refinement free to fill them; noseg: refinement, no segments
export W=~/dv-gap-day/refine-segments; export B=$W/pvc; cd $W
sim() { k=$1; d=$2; a=$3; case $k in out*) sg=cmd; ns=noseg;; *) sg=indel; ns=base;; esac; I=sim/$k; D=sim/$k.$d; o=$D/$a; mkdir -p $o; x=""; [ $a = plain ] || x="--refine-genotypes"
 if [ $a = noseg ]; then g="--parameters $D/$ns/fit.toml"; else g="--parameters $D/$sg/fit.toml --segments $D/$sg/segments.txt"; fi; [ $a = fill ] && export PVC_TEST_REFINE_FILLS=1
 nice -n 10 $B call-from-psps --reference $I/reference.fa --psp $D/psps_base --catalog $I/cat.parquet $g $x --hidden-dup-tag --threads 3 --force --output $o/calls.vcf.gz --log $o/call.log > $o/call.out 2>&1 && echo "ok $k $d $a $(date +%T)" || echo "FAILED $k $d $a"; }
export -f sim
for d in 3x 10x; do for k in old new outlow outhigh; do for a in plain keep fill noseg; do echo $k $d $a; done; done; done | xargs -P 9 -n 3 bash -c 'sim $0 $1 $2'
echo "simulated done $(date)"
. ~/dv-gap-day/tomato-singletons/scripts/config.sh; export TREF TCAT; K=~/dv-gap-day/segment-comparison; export K
tom() { d=$1; a=$2; o=tomato/$d.$a; mkdir -p $o; [ $a = fill ] && export PVC_TEST_REFINE_FILLS=1
 nice -n 10 $B call-from-psps --reference $TREF --psp ~/dv-gap-day/inbred-stretches/spsps/$d --catalog $TCAT --parameters $K/$d/beside/fit.toml --segments $K/$d/beside/segments.txt --refine-genotypes --refine-window-bytes 12000000000 --hidden-dup-tag --threads 7 --force --output $o/calls.vcf.gz --log $o/call.log > $o/call.out 2>&1 && echo "ok tomato $d $a $(date +%T)" || echo "FAILED tomato $d $a"; }
export -f tom; for d in full 3x; do for a in keep fill; do echo $d $a; done; done | xargs -P 4 -n 2 bash -c 'tom $0 $1'; echo "exit=0 $(date)"
