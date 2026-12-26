#!/bin/bash
# tomato_cmp.sh <full|3x>: tomato chromosome 1, 0-30 Mb, 63 accessions. Finds the duplicated segments, takes each carrier's
# reads out of its own segments, and fits and calls with all reads (base) and with those reads out (seg). Same binary in both.
l=$1; K=~/dv-gap-day/segment-comparison; . ~/dv-gap-day/tomato-singletons/scripts/config.sh; S=~/dv-gap-day/inbred-stretches/spsps/$l; D=$K/$l
until grep -q "^exit=" $K/build.log; do sleep 10; done; grep -q "^exit=0" $K/build.log || { echo "exit=1 build"; exit 1; }
export B=$K/bin/pvc BED=$IN/regions.A.bed L=$IN/$l D TREF TCAT; mkdir -p $D/beds $D/crams $D/psps $D/base $D/seg
end() { echo "exit=1 $1 $(date)"; exit 1; }
[ -s $D/found.samples.tsv ] || nice -n 10 $K/bin/segment_detection --reference $TREF --output $D/found --threads 6 $S 2> $D/found.log || end detection
echo "segments $(wc -l < $D/found.duplicated.tsv) $(date)"
one() { s=$1; [ -f $D/psps/$s.ok ] && return 0; awk -v s=$s -v OFS='\t' '$1==s{print $2,$3-1,$4}' $D/found.duplicated.tsv > $D/beds/$s.bed; mkdir -p $D/crams/$s; a=""
  for f in $L/$s/*.cram; do o=$D/crams/$s/$(basename $f)
    if [ -s $D/beds/$s.bed ]; then samtools view -T $TREF -C -L $D/beds/$s.bed -U $o -o /dev/null $f SL4.0ch01:1-30010000 && samtools index $o || { echo "FAILED cram $s"; return 1; }; else o=$f; fi
    a="$a --alignment $o"; done
  nice -n 10 $B generate-psps --reference $TREF --catalog $TCAT $a --regions $BED --output-dir $D/psps --force > $D/psps/$s.log 2>&1 && touch $D/psps/$s.ok || echo "FAILED $s"; }
export -f one; wait_for_load; xargs -P 5 -I{} bash -c 'one {}' < $IN/samples.txt
[ "$(ls $D/psps/*.ok | wc -l)" = 63 ] || end generate; echo "psps $(date)"
arm() { a=$1; p=$2; wait_for_load; nice -n 10 $B estimate-parameters --reference $TREF --catalog $TCAT --psp $p --threads 5 --output $D/$a/fit.toml --log $D/$a/fit.log --force > $D/$a/fit.out 2>&1 || { echo "FAILED fit $a"; return 1; }; echo "fit $a $(date)"
  nice -n 10 $B call-from-psps --reference $TREF --catalog $TCAT --psp $p --parameters $D/$a/fit.toml --hidden-dup-tag --threads 5 --output $D/$a/calls.vcf.gz --log $D/$a/call.log --force > $D/$a/call.out 2>&1 || { echo "FAILED call $a"; return 1; }; echo "call $a $(date)"; }
arm base $S & p1=$!; arm seg $D/psps & p2=$!; wait $p1; r1=$?; wait $p2; r2=$?; echo "exit=$((r1+r2)) $(date)"
