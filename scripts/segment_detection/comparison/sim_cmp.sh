#!/bin/bash
# In the container. sim_cmp.sh: simulated cohorts of 30, at 3, 10 and 30 reads: fits and calls with today's principled (today), with the
# corrected filter (base), and with the carriers' reads out of their duplicated segments (seg). One cohort at a time, 6 threads.
R=/Users/jose/devel/pop_var_caller-dup-inbred-segments; export N=$R/tmp/cmp/pvc P=$R/tmp/cmp/pvc_principled; O=$R/tmp/cmp/sim; which samtools || { echo "exit=1 no samtools"; exit 1; }
for d in 3x 10x 30x; do for k in new old; do export D=$O/$k.$d I=$R/tmp/seg/sim/$k d k; mkdir -p $D/{beds,bams,today,base,seg}/ $D/psps_today $D/psps_seg; [ -f $D/done ] && continue
 $R/tmp/cmp/segment_detection --reference $I/reference.fa --output $D/found --threads 6 $I/psps/$d/C*.psp 2> $D/found.log || { echo "exit=1 detection"; exit 1; }
 one() { s=$1; b=$(ls $I/bam/$s.$d.bam /Users/jose/devel/pop_var_caller-sim-dup-introg/benchmark_results/inputs/dup_introg_sim/bam/$d/$s/*.bam 2>/dev/null | head -1); [ $k = old ] && b=$(ls /Users/jose/devel/pop_var_caller-sim-dup-introg/benchmark_results/inputs/dup_introg_sim/bam/$d/$s/*.bam)
  awk -v s=$s -v OFS='\t' '$1==s{print $2,$3-1,$4}' $D/found.duplicated.tsv > $D/beds/$s.bed; o=$D/bams/$s.bam
  samtools view -b -L $D/beds/$s.bed -U $o -o /dev/null $b && samtools index $o || echo "FAILED bam $s"
  $P generate-psps --reference $I/reference.fa --catalog $I/cat.parquet --alignment $b --output-dir $D/psps_today --force > $D/psps_today/$s.out 2>&1 || echo "FAILED today $s"
  $N generate-psps --reference $I/reference.fa --catalog $I/cat.parquet --alignment $o --output-dir $D/psps_seg --force > $D/psps_seg/$s.out 2>&1 || echo "FAILED seg $s"; }
 export -f one; seq -f 'C%02g' 30 | xargs -P 5 -I{} bash -c 'one {}'
 mkdir -p $D/psps_base; for f in $I/psps/$d/C*.psp; do ln -sf $f $D/psps_base/; done
 for a in today base seg; do B=$N; [ $a = today ] && B=$P
  $B estimate-parameters --reference $I/reference.fa --catalog $I/cat.parquet --psp $D/psps_$a --threads 6 --output $D/$a/fit.toml --log $D/$a/fit.log --force > $D/$a/fit.out 2>&1 || echo "FAILED fit $k $d $a"
  $B call-from-psps --reference $I/reference.fa --catalog $I/cat.parquet --psp $D/psps_$a --parameters $D/$a/fit.toml --hidden-dup-tag --threads 6 --output $D/$a/calls.vcf.gz --log $D/$a/call.log --force > $D/$a/call.out 2>&1 || echo "FAILED call $k $d $a"
 done; touch $D/done; echo "$k $d $(date)"; done; done; echo "exit=0 $(date)"
