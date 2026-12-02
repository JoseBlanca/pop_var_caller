#!/usr/bin/env bash
# Indel counts from vcfeval's non-SNP table (last row = every call), suite's cut truth vs truth cut with 100-base pad.
R=$HOME/pop_var_caller/benchmark_results; P=$HOME/pop_var_caller/tmp/fixA_diag/vcfeval_pad100
row() { zcat $2/non_snp_roc.tsv.gz | awk -v n="$1" -F'\t' '/^#total baseline/{split($0,a,": "); t=a[2]} !/^#/ && NF{l=$0} END{split(l,f,"\t"); printf "%s\ttruth=%d\tfalse_calls=%d\tmissed=%d\n", n, t, f[3], t-f[2]}'; }
for d in 5x 10x 30x 50x; do for c in d589b239 9486bc6f; do
  row "suite_truth  pvc_${c}_$d" $R/pvc/$c/hg002_tr/$d/pvc_defaults/score_HG002/vcfeval_genotype
  [ -f $P/pvc_${c}_$d/non_snp_roc.tsv.gz ] && row "padded_truth pvc_${c}_$d" $P/pvc_${c}_$d
done; done
for a in gatk deepvariant freebayes hipstr; do
  row "suite_truth  ${a}_30x" $R/competitors/hg002_tr/30x/$a/score_HG002/vcfeval_genotype
  [ -f $P/${a}_30x/non_snp_roc.tsv.gz ] && row "padded_truth ${a}_30x" $P/${a}_30x
done
