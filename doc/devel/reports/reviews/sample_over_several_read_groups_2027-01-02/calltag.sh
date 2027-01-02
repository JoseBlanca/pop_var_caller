#!/bin/bash
# calltag.sh DATASET SPLIT [BIN TAG MODES EXTRA]: call again from stored psps, keeping what the hidden-duplication filter removes
set -euo pipefail
W=/Users/jose/devel/pop_var_caller-lanes-het
ds=$1; k=$2; P=${3:-$W/target-host/release/pvc}; tag=${4:-tag}; par=${5:-}
case $ds in hg*) R=$HOME/genomes/h_sapiens/gca_grch38/GCA_000001405.15_GRCh38_no_alt_plus_hs38d1_analysis_set.fna; C=$W/tmp/ref/hg.parquet;;
 *) R=$HOME/genomes/s_lycopersicum/4.00/S_lycopersicum_chromosomes.4.00.fa; C=$W/tmp/ref/tom.parquet;; esac
I=$W/tmp/runs/base/$ds/$k; O=$W/tmp/runs/$tag/$ds/$k; mkdir -p $O
for m in ${MODES:-def fit}; do
 [ -e $O/$m.vcf.gz.tbi ] && continue
 [ $m = def ] && a=--defaults || a="--parameters ${par:-$I/p.toml}"
 $P call-from-psps --quiet --reference $R --catalog $C --psp $(ls $I/psp/*.psp) $a ${EXTRA:---hidden-dup-tag} --output $O/$m.vcf.gz --log $O/$m.log --force --threads 4 > $O/$m.out 2>&1
 bcftools index -tf $O/$m.vcf.gz
done
