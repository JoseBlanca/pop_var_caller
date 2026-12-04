#!/usr/bin/env bash
# usage: runfit.sh <label> <depth> <pvc binary> : fitted arm, then score via runscore (calls exist)
set -euo pipefail
T=/Users/jose/devel/pop_var_caller-dvgap-indel/tmp
DATA=/Users/jose/devel/pop_var_caller/tmp/dv_gap/data
G=/Users/jose/genomes/h_sapiens/gca_grch38/GCA_000001405.15_GRCh38_no_alt_plus_hs38d1_analysis_set.fna
CAT=$DATA/tracts/reference/GRCh38.fna.repeats.parquet
label=$1; depth=$2; bin=$3
out=$T/runs/$label/$depth; mkdir -p $out
"$bin" generate-psps --reference $G --catalog $CAT --alignment $DATA/bam/HG002.$depth.seed42.bam --regions $DATA/regions/regions.bed --output-dir $out/psps --force --call-satellites > $out/gen.log 2>&1
"$bin" estimate-parameters --reference $G --catalog $CAT --psp $out/psps/HG002.psp --threads 4 --output $out/fitted.toml --log $out/fit.log --force > $out/fit.stdout 2>&1
"$bin" call-from-psps --reference $G --catalog $CAT --psp $out/psps/HG002.psp --parameters $out/fitted.toml --refine-genotypes off --threads 4 --output $out/calls.vcf.gz --log $out/pvc.log --force > $out/call.stdout 2>&1
$T/runscore.sh $label $depth $bin
