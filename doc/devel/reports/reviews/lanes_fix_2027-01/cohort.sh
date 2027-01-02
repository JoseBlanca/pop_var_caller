#!/bin/bash
# cohort.sh BUILD COHORT NAME BAM...: one psp a BAM, then one fit and two calls over all of them (ds hg* or to* picks the reference).
set -euo pipefail
W=/Users/jose/devel/pop_var_caller-lanes-fix; D=/Users/jose/devel/pop_var_caller-lanes-het/tmp; B=/Users/jose/devel/pop_var_caller/benchmarks
tag=$1; ds=$2; k=$3; shift 3; P=$W/tmp/bin/pvc-$tag
case $ds in
 hg*|trio*) R=$HOME/genomes/h_sapiens/gca_grch38/GCA_000001405.15_GRCh38_no_alt_plus_hs38d1_analysis_set.fna
      C=$D/ref/hg.parquet; BED=$B/giab/mendelian/bed/trio_common_evaluable.random_100.seed42.bed; X=--call-satellites;;
 *)   R=$HOME/genomes/s_lycopersicum/4.00/S_lycopersicum_chromosomes.4.00.fa; C=$D/ref/tom.parquet; BED=$B/tomato1/regions.bed; X=;;
esac
O=$W/tmp/runs/$tag/$ds/$k; mkdir -p $O; [ -e $O/done ] && exit 0; export RAYON_NUM_THREADS=4; s=$SECONDS
PT=${PSPS_OF:-$tag}; pp=()
for b in "$@"; do q=$W/tmp/runs/$PT/$ds/psps/$(echo ${b#$W/tmp/data/} | tr / _ | sed 's/\.[a-z]*$//; s/\.p1\.bench//')
 [ -e $q/done ] || { mkdir -p $q; perl -e 'alarm 900; exec @ARGV' $P generate-psps --quiet --reference $R --catalog $C --alignment $b --regions $BED --output-dir $q --force $X > $q/gen.out 2>&1; touch $q/done; }
 pp+=(--psp $(ls $q/*.psp)); done
/usr/bin/time -l perl -e 'alarm 900; exec @ARGV' $P estimate-parameters --quiet --reference $R --catalog $C "${pp[@]}" --output $O/p.toml --log $O/est.log --force --threads 4 > $O/est.out 2>&1
for m in def fit; do [ $m = def ] && a=--defaults || a="--parameters $O/p.toml"
 /usr/bin/time -l perl -e 'alarm 900; exec @ARGV' $P call-from-psps --quiet --reference $R --catalog $C "${pp[@]}" $a --output $O/$m.vcf.gz --log $O/$m.log --force --threads 4 > $O/$m.out 2>&1; bcftools index -tf $O/$m.vcf.gz; done
touch $O/done; echo "$tag $ds $k $((SECONDS-s)) s"
