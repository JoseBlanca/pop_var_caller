#!/usr/bin/env bash
# tomato_arm.sh <arm> <pvc> <PVC_FLANK_ARM flags or "-"> <psp dir or "write">: the tomato cohort (63
# accessions x 80 regions) called from psps in drop mode (the default) and tag mode
# (--hidden-dup-tag), then the 11 windows. "write" writes the arm's own psps first (arms that change
# what the psps hold), into tmp/psp/tomato/<arm>, and counts their rows as fix A's
# count_obs_unknown.py does. Outputs in tmp/tomato/<arm>/.
set -euo pipefail
N=/Users/jose/devel/pop_var_caller-cq-flank-handling
WA=/Users/jose/devel/pop_var_caller-cq-fix-a-window
M=$N/doc/devel/reports/reviews/fix_a_flank_handling_2026-12-02
F2=$N/doc/devel/reports/reviews/two_alignments_fix_a_final2_2026-12-01
B=/Users/jose/devel/pop_var_caller/benchmarks/tomato1
REF=/Users/jose/genomes/s_lycopersicum/4.00/S_lycopersicum_chromosomes.4.00.fa
CAT=$N/tmp/catalog/tomato.repeats.parquet
arm=$1; pvc=$2; flags=$3; psp=$4; [ "$flags" = - ] && flags=
O=$N/tmp/tomato/$arm; mkdir -p $O $N/tmp/pvc_tmp
if [ "$psp" = write ]; then
  psp=$N/tmp/psp/tomato/$arm; mkdir -p $psp
  # One command per CRAM, four at a time (generate-psps writes its samples one after another).
  crams=($B/crams/*.bench.cram)
  stream() { local i; for ((i = $1; i < ${#crams[@]}; i += 4)); do
    env PVC_FLANK_ARM=$flags $pvc generate-psps --reference $REF --catalog $CAT --alignment "${crams[$i]}" \
      --regions $B/regions.bed --output-dir $psp --force --quiet; done; }
  ls $psp/*.psp > /dev/null 2>&1 || { stream 0 & stream 1 & stream 2 & stream 3 & wait; }
  [ -s $psp/counts_unknown.txt ] || { for p in $psp/*.psp; do $pvc dev inspect-psp --psp $p --regions $B/regions.bed --quiet; done \
    | uv run --quiet python $F2/count_obs_unknown.py > $psp/counts_unknown.txt; du -k $psp/*.psp | awk '{s+=$1} END {print "psp_kb\t"s}' >> $psp/counts_unknown.txt; }
fi
[ -s $O/calls.vcf.gz ] || env PVC_FLANK_ARM=$flags /usr/bin/time -l $pvc call-from-psps --reference $REF --catalog $CAT --psp $psp \
  --output $O/calls.vcf.gz --defaults --threads 4 --force --quiet --tmp-dir $N/tmp/pvc_tmp 2> $O/time.txt
[ -s $O/tag.vcf.gz ] || env PVC_FLANK_ARM=$flags $pvc call-from-psps --reference $REF --catalog $CAT --psp $psp \
  --output $O/tag.vcf.gz --defaults --hidden-dup-tag --threads 4 --force --quiet --tmp-dir $N/tmp/pvc_tmp
uv run --quiet python $M/windows_written.py $F2/windows11.tsv $WA/tmp/flank/tomato/main/calls.vcf.gz \
  $arm=$O/calls.vcf.gz ${arm}_tag=$O/tag.vcf.gz > $O/windows11.txt
tail -1 $O/windows11.txt
