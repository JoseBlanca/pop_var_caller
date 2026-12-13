#!/bin/bash
# Calls with the decision build (changes 1-4), scored against the genome-wide arm, the previous
# build and (simulation) the true coefficient. Untrustworthy samples are called not inbred so the
# rest of a cohort can be measured (PVC_AUTOZYGOSITY_UNTRUSTWORTHY=not_inbred); which samples the
# rule stops is read from the estimate runs.
set -uo pipefail
W=/Users/jose/devel/pop_var_caller-windowed-f
S=$W/scripts/windowed_f
B=${B:-$W/tmp/bin/pvc_c5}
T=${TAG:-c5}
L=/Users/jose/devel/pop_var_caller-local-inbreeding
LS=$L/scripts/local_inbreeding
REF=/Users/jose/devel/pop_var_caller/tmp/code_quality_oracle/in/tomato/S_lycopersicum_chromosomes.4.00.fa
CAT=/Users/jose/devel/pop_var_caller-candidate/tmp/catalog/tomato.repeats.parquet
HT=/Users/jose/devel/pop_var_caller-error-model/tmp/in/ref
export PVC_AUTOZYGOSITY_UNTRUSTWORTHY=not_inbred
call() { # case outdir [env...]
  local c=$1 O=$2; shift 2
  [ -s $O/calls.vcf.gz ] || env "$@" $S/estimate_case.sh $c $B $O estimate-and-call; }
score_sim() { # cohort depth outdir
  local C=$W/tmp/sim/runs/$1/$2 O=$3
  local members=$(ls $C/psps | sed 's/\.psp$//' | paste -sd, -)
  [ -s $O/score.genotypes.tsv ] || uv run --no-project python $S/score_sim.py $W/tmp/sim $O/calls.vcf.gz \
    $members $O/score --parameters $O/params.toml --segments $O/params.toml.autozygosity_segments.tsv
}
for cohort in c10 c50 one_inbred_01 one_hybrid_01 one_outbred_01; do for d in 3x 10x 30x; do
  O=$W/tmp/$T/sim_${cohort}_$d/az; call sim:$cohort:$d $O X=1; score_sim $cohort $d $O
done; done
O=$W/tmp/$T/sim_c50_3x/az_noclusters; call sim:c50:3x $O PVC_AUTOZYGOSITY_CLUSTERS=off; score_sim c50 3x $O
for c in hg10 hg30; do call $c $W/tmp/$T/$c/az X=1; done
# tomato1 about 3x, scored against full depth (the research's truth); full depth and tomato2 by blocks.
for v in "" _noclusters; do
  env_=X=1; [ -n "$v" ] && env_=PVC_AUTOZYGOSITY_CLUSTERS=off
  for c in t63x3f t63f t2; do call $c $W/tmp/$T/$c/az$v $env_; done
  O=$W/tmp/$T/t63x3f/az$v
  [ -s $O/score.tsv ] || uv run $LS/score_all.py $L/tmp/t63f/calls/unset/calls.vcf.gz \
    $L/tmp/t63f/calls/f0all_new/calls.vcf.gz $W/tmp/t63x3f/base/calls.vcf.gz $O/calls.vcf.gz $O/score.tsv
  for c in t63f t2; do
    base=$W/tmp/$c/base; [ $c = t2 ] && base=$W/tmp/t2b/base
    O=$W/tmp/$T/$c/az$v
    [ -s $O/cmp.tsv ] || uv run $LS/compare_arms.py $base/calls.vcf.gz $O/calls.vcf.gz $O/cmp.tsv \
      $(bcftools query -l $base/calls.vcf.gz | tr '\n' ' ')
  done
done
# With each read group's contamination fitted: both arms, since contamination moves calling too.
for c in t63x3f t63f t2; do
  for arm in base az; do
    O=$W/tmp/$T/${c}_contam/$arm
    [ -s $O/calls.vcf.gz ] && continue
    if [ $arm = base ]; then
      PSPS=/Users/jose/devel/pop_var_caller-candidate/tmp/tom/$c/psps; [ $c = t2 ] && PSPS=$L/tmp/t2f/psps
      mkdir -p $O; cp $W/tmp/contam/$c/params.toml $O/params.toml
      PVC=$B $S/run_case.sh $PSPS $REF $CAT $O/params.toml $O base
    else
      PARAMS=$W/tmp/contam/$c/params.toml $S/estimate_case.sh $c $B $O estimate-and-call
    fi
  done
done
for c in t63f t2; do
  O=$W/tmp/$T/${c}_contam
  [ -s $O/cmp.tsv ] || uv run $LS/compare_arms.py $O/base/calls.vcf.gz $O/az/calls.vcf.gz $O/cmp.tsv \
    $(bcftools query -l $O/base/calls.vcf.gz | tr '\n' ' ')
done
O=$W/tmp/$T/t63x3f_contam
[ -s $O/score.tsv ] || uv run $LS/score_all.py $L/tmp/t63f/calls/unset/calls.vcf.gz \
  $L/tmp/t63f/calls/f0all_new/calls.vcf.gz $O/base/calls.vcf.gz $O/az/calls.vcf.gz $O/score.tsv
# Where HG002, HG003 and HG004 put their inbred-looking stretches: segments forced, estimate only.
for c in hg10 hg30 hg3_10 hg3_30 hg4_10 hg4_30; do
  O=$W/tmp/$T/$c/forced
  [ -s $O/params.toml.autozygosity_segments.tsv ] || PVC_AUTOZYGOSITY_PRIOR=segments \
    $S/estimate_case.sh $c $B $O
done
echo calls queue done
