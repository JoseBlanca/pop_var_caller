#!/usr/bin/env bash
# make_forms.sh <arm-dir-name> <forms...>: write every form of hg002/<arm>/<depth>/calls.vcf.gz.
set -euo pipefail
W=/Users/jose/devel/pop_var_caller-cq-str-record-form/tmp/srf
arm=$1; shift
for f in "$@"; do for d in 5x 10x 30x 50x; do
  o=$W/forms/$f/$d; mkdir -p $o
  REF=/Users/jose/genomes/h_sapiens/gca_grch38/GCA_000001405.15_GRCh38_no_alt_plus_hs38d1_analysis_set.fna
  case $f in
    norm|splitnorm)  # the base form, then bcftools norm -f (trim and left-align every record)
      base=${f%norm}; [ -z "$base" ] && base=joint
      uv run --quiet python $W/scripts/record_form.py $base $W/hg002/$arm/$d/calls.vcf.gz $o/pre.vcf 2> $o/form.log
      bcftools norm --no-version -f $REF -c w $o/pre.vcf 2>> $o/form.log | bcftools sort -Oz -o $o/calls.vcf.gz 2>> $o/form.log
      rm $o/pre.vcf ;;
    *)
      uv run --quiet python $W/scripts/record_form.py $f $W/hg002/$arm/$d/calls.vcf.gz $o/calls.vcf 2> $o/form.log
      bgzip -f $o/calls.vcf ;;
  esac
  bcftools index -f -t $o/calls.vcf.gz
done; done
