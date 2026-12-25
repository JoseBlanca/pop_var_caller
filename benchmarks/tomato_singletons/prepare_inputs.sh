#!/bin/bash
# The reads of chromosome 1 for the first 63 accessions of the suite's catalogue: at full depth
# (links to the suite's CRAMs, one a sequencing run), and thinned to 10 and to 3 reads a position
# (samtools view -s, seed 42, a read pair kept or dropped whole; every run of an accession by the
# same fraction). An accession at or below the target depth is linked unthinned at that level.
# Depth is samtools coverage's mean depth over the chromosome, all runs of the accession together.
set -u
. "$(dirname "$0")/config.sh"
mkdir -p $IN/full $IN/10x $IN/3x $IN/depth
len=$(awk -v c=$CHROM '$1==c{print $2}' $TREF.fai)
printf '%s\t0\t30000000\n' $CHROM > $IN/regions.A.bed
printf '%s\t30000000\t60000000\n' $CHROM > $IN/regions.B.bed
printf '%s\t60000000\t%s\n' $CHROM $len > $IN/regions.C.bed
cut -f1 $CATALOGUE | awk '!seen[$0]++' | head -63 > $IN/samples.txt

one() {
  s=$1
  [ -f $IN/depth/$s.done ] && return 0
  mkdir -p $IN/full/$s $IN/10x/$s $IN/3x/$s
  files=$(awk -v s=$s '$1==s{print $3}' $CATALOGUE)
  for f in $files; do ln -sf $f $IN/full/$s/; ln -sf $f.crai $IN/full/$s/; done
  d=$(samtools coverage -H --reference $TREF -r $CHROM $files | cut -f7)
  echo "$s $d" > $IN/depth/$s.full
  for t in 10 3; do
    if [ "$(awk -v d=$d -v t=$t 'BEGIN{print (d > t)}')" = 1 ]; then
      fr=$(awk -v d=$d -v t=$t 'BEGIN{printf "%.6f", t/d}')
      for f in $files; do
        o=$IN/${t}x/$s/$(basename $f)
        samtools view -C -T $TREF -s 42${fr#0} -o $o $f && samtools index $o || return 1
      done
      echo "$s thinned $fr" > $IN/depth/$s.${t}x
    else
      for f in $files; do ln -sf $f $IN/${t}x/$s/; ln -sf $f.crai $IN/${t}x/$s/; done
      echo "$s unthinned 1" > $IN/depth/$s.${t}x
    fi
    echo "$s $(samtools coverage -H --reference $TREF -r $CHROM $IN/${t}x/$s/*.cram | cut -f7) $(cut -d' ' -f2,3 $IN/depth/$s.${t}x)" > $IN/depth/$s.${t}x
  done
  touch $IN/depth/$s.done
}
export -f one; export IN CHROM TREF CATALOGUE
wait_for_load
xargs -P $THREADS -I{} bash -c 'one {} || echo FAILED {}' < $IN/samples.txt
for l in full 10x 3x; do cat $IN/depth/*.$l > $IN/depth.$l.txt; done
echo "inputs done: $(ls $IN/depth/*.done | wc -l) accessions"
