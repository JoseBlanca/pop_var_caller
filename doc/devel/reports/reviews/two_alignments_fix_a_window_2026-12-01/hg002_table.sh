#!/usr/bin/env bash
# hg002_table.sh <depth> <arm...>: genotype right / both-call / neighbourhood right per class.
W=/Users/jose/devel/pop_var_caller-cq-fix-a-window
d=$1; shift
printf "arm\tdepth\tclass\ttruth\tboth_call\tright\tright_nbhd\tnever_offered\n"
for a in "$@"; do f=$W/tmp/hg002/$a/$d/genotype.tsv; [ -s $f ] || continue
awk -F'\t' -v a=$a -v d=$d 'NR==1{for(i=1;i<=NF;i++)h[$i]=i;next} $5!="flagged_truth_error"{print a"\t"d"\t"$5"\t"$h["tracts_truth_calls"]"\t"$h["tracts_both_call"]"\t"$h["genotype_right"]"\t"$h["right_in_neighbourhood"]"\t"$h["truth_allele_never_offered"]}' $f; done
