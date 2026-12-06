#!/bin/bash
# The simulation's pvc runs: psps per sample and depth, then per cohort and depth the parameters,
# the genome-wide-F calls, the autozygosity step and its calls, and calls with the true segments.
# usage: sim_pipeline.sh psps <depth>              (all 50 samples)
#        sim_pipeline.sh cohort <name> <depth> <sample,sample,...>
set -euo pipefail
W=/Users/jose/devel/pop_var_caller-windowed-f
D=$W/tmp/sim
S=$W/scripts/windowed_f
PVC=${PVC:-$W/tmp/bin/pvc_az}
REF=$D/reference.fa; CAT=$D/catalog.repeats.parquet
mode=$1
case $mode in
  psps)
    depth=$2; O=$D/psps/$depth; mkdir -p $O
    export PVC REF CAT O
    ls $D/bam/*.$depth.bam | xargs -P 4 -n 1 sh -c \
      'RAYON_NUM_THREADS=1 /usr/bin/time -l $PVC generate-psps --reference $REF --catalog $CAT --alignment "$0" --output-dir $O --force --quiet 2> $O/$(basename "$0" .bam).time'
    ;;
  cohort)
    name=$2; depth=$3; members=$4
    C=$D/runs/$name/$depth; mkdir -p $C/psps
    rm -f $C/psps/*.psp
    for s in ${members//,/ }; do ln -sf $D/psps/$depth/$s.psp $C/psps/$s.psp; done
    args=(); for p in $C/psps/*.psp; do args+=(--psp $p); done
    /usr/bin/time -l $PVC estimate-parameters --reference $REF --catalog $CAT "${args[@]}" --threads 4 \
      --output $C/params.toml --log $C/params.log --force 2> $C/params.time
    $S/run_case.sh $C/psps $REF $CAT $C/params.toml $C/base base
    $S/run_case.sh $C/psps $REF $CAT $C/params.toml $C/az az
    # calls with the true segments: the estimate's file, its coefficients replaced by the truth
    cp $C/params.toml.autozygosity_segments.tsv $C/estimated_segments.tsv
    uv run --no-project python $S/true_segments.py $D/truth_segments.tsv $C/estimated_segments.tsv \
      > $C/params.toml.autozygosity_segments.tsv
    $S/run_case.sh $C/psps $REF $CAT $C/params.toml $C/truth use
    cp $C/estimated_segments.tsv $C/params.toml.autozygosity_segments.tsv
    for arm in base az truth; do
      uv run --no-project python $S/score_sim.py $D $C/$arm/calls.vcf.gz $members $C/$arm/score \
        --parameters $C/params.toml $( [ $arm = az ] && echo --segments $C/estimated_segments.tsv )
    done
    ;;
esac
