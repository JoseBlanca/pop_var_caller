#!/bin/bash
# alleles.sh <half>: for each of the six call sets of a half, one line per alternative allele
# (multi-allelic records split, indels left-aligned and trimmed by bcftools norm), with each
# accession's GT, GQ, DP and AD. This is what singletons.py reads.
set -u
. "$(dirname "$0")/config.sh"
half=$1
for d in $W/runs/$half/*/; do
  [ -f $d/calls.vcf.gz ] || continue
  [ -f $d/alleles.tsv.gz ] && continue
  bcftools norm -m -any -f $TREF $d/calls.vcf.gz 2> $d/norm.stderr \
    | bcftools query -f '%POS\t%REF\t%ALT\t%QUAL\t%FILTER\t%INFO/STR\t%INFO/ABPEN[\t%GT:%GQ:%DP:%AD]\n' \
    | gzip > $d/alleles.partial.gz && mv $d/alleles.partial.gz $d/alleles.tsv.gz
done
