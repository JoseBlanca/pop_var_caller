#!/bin/bash
# run.sh BUILD DATASET SPLIT: generate-psps (or the psps of build PSPS_OF), estimate-parameters, then
# call-from-psps with the defaults and with the fitted parameters. BUILD names tmp/bin/pvc-BUILD.
set -euo pipefail
W=/Users/jose/devel/pop_var_caller-lanes-fix; D=/Users/jose/devel/pop_var_caller-lanes-het/tmp
B=/Users/jose/devel/pop_var_caller/benchmarks
tag=$1; ds=$2; k=$3; P=$W/tmp/bin/pvc-$tag; T=${THREADS:-4}; MODES=${MODES:-def fit}
case $ds in
 hg*) R=$HOME/genomes/h_sapiens/gca_grch38/GCA_000001405.15_GRCh38_no_alt_plus_hs38d1_analysis_set.fna
      C=$D/ref/hg.parquet; BED=$B/human_genome_bottle/HG002_bench_azar_merged_1000.bed; X=--call-satellites;;
 *)   R=$HOME/genomes/s_lycopersicum/4.00/S_lycopersicum_chromosomes.4.00.fa
      C=$D/ref/tom.parquet; BED=$B/tomato1/regions.bed; X=;;
esac
O=$W/tmp/runs/$tag/$ds/$k; mkdir -p $O; [ -e $O/done ] && exit 0
export RAYON_NUM_THREADS=$T; s=$SECONDS
if [ -n "${PSPS_OF:-}" ]; then p=$(ls $W/tmp/runs/$PSPS_OF/$ds/$k/psp/*.psp); else
 al=(); for f in ${BAMS:-$D/data/$ds/$k.bam}; do al+=(--alignment $f); done
 /usr/bin/time -l perl -e 'alarm 900; exec @ARGV' $P generate-psps --quiet --reference $R --catalog $C "${al[@]}" --regions ${REGIONS:-$BED} --output-dir $O/psp --force $X > $O/gen.out 2>&1
 p=$(ls $O/psp/*.psp); fi
pp=(); for f in $p; do pp+=(--psp $f); done
/usr/bin/time -l perl -e 'alarm 900; exec @ARGV' $P estimate-parameters --quiet --reference $R --catalog $C "${pp[@]}" --output $O/p.toml --log $O/est.log --force --threads $T > $O/est.out 2>&1
for m in $MODES; do
 [ $m = def ] && a=--defaults || a="--parameters $O/p.toml"
 /usr/bin/time -l perl -e 'alarm 900; exec @ARGV' $P call-from-psps --quiet --reference $R --catalog $C "${pp[@]}" $a --output $O/$m.vcf.gz --log $O/$m.log --force --threads $T > $O/$m.out 2>&1
 bcftools index -tf $O/$m.vcf.gz
done
touch $O/done; echo "$tag $ds $k $((SECONDS-s)) s"
