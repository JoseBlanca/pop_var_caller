#!/bin/bash
# Runs for the local-inbreeding study (doc/devel/reports/local_inbreeding_2026-12-06.md).
# Binary: candidate-main eca1d428, copied to tmp/bin/pvc_cand.
#
# tomato1 (63 runs, 80 regions of 100 kb): psps and parameters already made today under
#   /Users/jose/devel/pop_var_caller-candidate/tmp/tom/{t63f,t63x3f} (full depth, thinned to ~3x).
# tomato2 (59 runs, 160 regions of 200 kb): made here, full depth, case t2f.
#
# usage: run.sh psps t2f
#        run.sh params t2f
#        run.sh call <case> <arm> <params.toml>   (case t63f, t63x3f or t2f)
set -euo pipefail
WT=/Users/jose/devel/pop_var_caller-local-inbreeding
MAIN=/Users/jose/devel/pop_var_caller
CAND=/Users/jose/devel/pop_var_caller-candidate/tmp
PVC=${PVC:-$WT/tmp/bin/pvc_cand}   # PVC=$WT/target/release/pvc with PVC_LOCAL_INBREEDING for the prototype
REF=$MAIN/tmp/code_quality_oracle/in/tomato/S_lycopersicum_chromosomes.4.00.fa
CAT=$CAND/catalog/tomato.repeats.parquet
mode=$1; c=$2
pspdir() { case $1 in t63f|t63x3f) echo $CAND/tom/$1/psps ;; *) echo $WT/tmp/$1/psps ;; esac; }
psps() { for p in $(pspdir $c)/*.psp; do echo --psp $p; done; }
case $mode in
  psps)
    [ $c = t2f ] || { echo "only t2f"; exit 1; }
    BED=$MAIN/benchmarks/tomato2/regions_n160_200kb.bed
    files=($(ls $MAIN/benchmarks/tomato2/bams/*.cram))
    mkdir -p $WT/tmp/$c/psps
    for g in 0 1 2 3; do
      A=(); for i in "${!files[@]}"; do [ $((i % 4)) = $g ] && A+=(--alignment "${files[$i]}"); done
      /usr/bin/time -l $PVC generate-psps --reference $REF --catalog $CAT "${A[@]}" --regions $BED \
        --output-dir $WT/tmp/$c/psps --force --quiet 2> $WT/tmp/$c/psps_time_$g.txt &
    done
    wait ;;
  params)
    /usr/bin/time -l $PVC estimate-parameters --reference $REF --catalog $CAT $(psps) --threads 4 \
      --output $WT/tmp/$c/params.toml --log $WT/tmp/$c/params.log --force 2> $WT/tmp/$c/params_time.txt ;;
  call)
    arm=$3; par=$4
    O=$WT/tmp/$c/calls/$arm; mkdir -p $O
    /usr/bin/time -l $PVC call-from-psps --reference $REF --catalog $CAT $(psps) --parameters $par --threads 4 \
      --hidden-dup-tag --output $O/calls.vcf.gz --log $O/pvc.log --tmp-dir $O --force --quiet 2> $O/time.txt ;;
esac
echo "$mode $c ${3:-} done"
