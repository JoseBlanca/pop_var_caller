#!/usr/bin/env bash
# tr_summary.sh <arm...>: tract right / tract±10 right per period class and depth (scores if missing).
W=/Users/jose/devel/pop_var_caller-cq-fix-b-realign/tmp
for a in "$@"; do for d in 5x 10x 30x 50x; do
  [ -s $W/hg002/$a/$d/calls.vcf.gz ] || continue
  [ -s $W/hg002/$a/$d/tr/genotype.tsv ] || $W/score_tr.sh $a $d > /dev/null
  awk -F'\t' -v a=$a -v d=$d 'NR==1{for(i=1;i<=NF;i++)c[$i]=i; next} $5!="flagged_truth_error"{h[$5]=$(c["genotype_right"])"/"$(c["right_in_neighbourhood"])} END{print a"\t"d"\thomopolymer "h["homopolymer"]"\tperiod2+ "h["period2plus"]}' $W/hg002/$a/$d/tr/genotype.tsv
done; done
