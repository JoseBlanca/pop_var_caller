#!/usr/bin/env bash
# vcfeval.sh <form> <depth>: RTG vcfeval as the benchmark suite runs it on HG002 TR regions
# (PASS records carrying a variant; genotype match and allele match), inside the dev container.
set -euo pipefail
W=/Users/jose/devel/pop_var_caller-cq-str-record-form
form=$1; d=$2; dir=$W/tmp/srf/forms/$form/$d
TRUTH=$W/tmp/srf/truth/HG002_GRCh38_TandemRepeats_v1.0.1_50000.vcf.gz
BED=$W/tmp/srf/truth/regions.bed
bcftools view --no-version -f PASS,. $dir/calls.vcf.gz | bcftools view --no-version -c 1 -Oz -o $dir/eval_in.vcf.gz
bcftools index -f -t $dir/eval_in.vcf.gz
for squash in no yes; do
  out=$dir/vcfeval_$squash; rm -rf $out
  flag=""; [ $squash = yes ] && flag=--squash-ploidy
  $W/scripts/dev.sh java -Xmx4g -jar $W/tmp/tools/rtg-tools-3.13/RTG.jar vcfeval -b $TRUTH -c $dir/eval_in.vcf.gz \
    -t $W/tmp/rtg/grch38.sdf -e $BED -o $out --ref-overlap --vcf-score-field QUAL -T 2 $flag > $out.log 2>&1
done
