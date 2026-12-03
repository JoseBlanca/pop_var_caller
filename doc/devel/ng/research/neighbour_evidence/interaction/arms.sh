#!/bin/bash
# usage: arms.sh <population> <depth> [contaminated]  — plan.md §3.4, after cohort.sh:
#   batches:     estimate-parameters --sequencing-batches (every sample one batch), calls off/on
#   truef:       the default fit with each sample's F set to its truth, calls off/on
#   truecontam:  (contaminated cohorts) the batches fit with each library's share set to its truth
# then Beagle from each arm's refinement-off call, and scores.
set -euo pipefail
pop=$1; depth=$2; contam=${3:-}
W=${W:-$HOME/pop_var_caller-interaction}
ROOT=${ROOT:-$HOME/pvc_interaction}
T=${T:-8}
export PATH=$HOME/.cargo/bin:$HOME/.local/bin:$PATH
S=$W/doc/devel/ng/research/neighbour_evidence/interaction
P=$ROOT/pop/$pop
name=${pop}_${depth}x${contam:+_c}
D=$ROOT/cohort/$name
pvc=$W/target/release/pvc
ref=$P/sim/reference.fa
psps=(); for f in "$D"/psps/sim*.psp; do psps+=(--psp "$f"); done
ARMS=${ARMS:-batches truef${contam:+ truecontam}}

call() {
  local arm=$1 mode
  for mode in off on; do
    [ -s "$D/$arm.$mode.vcf.gz" ] || $pvc call-from-psps --reference "$ref" \
      --catalog "$P/repeats.parquet" "${psps[@]}" --parameters "$D/$arm.parameters.toml" \
      --refine-genotypes $mode --output "$D/$arm.$mode.vcf.gz" --log "$D/logs/$arm.$mode.log" \
      --threads "$T" --force > /dev/null
  done
}
for arm in $ARMS; do
  case $arm in
    batches)
      awk -v OFS='\t' '{ print $1, "one" }' "$P/sim/samples.txt" > "$D/batches.tsv"
      [ -s "$D/batches.parameters.toml" ] || $pvc estimate-parameters --reference "$ref" \
        --catalog "$P/repeats.parquet" "${psps[@]}" --sequencing-batches "$D/batches.tsv" \
        --output "$D/batches.parameters.toml" --log "$D/logs/batches.fit.log" --threads "$T" --force > /dev/null ;;
    truef)
      uv run --no-project python "$S/edit_params.py" "$D/default.parameters.toml" "$D/truef.parameters.toml" f "$P/sim/truth_f.tsv" ;;
    truecontam)
      uv run --no-project python "$S/edit_params.py" "$D/batches.parameters.toml" "$D/truecontam.parameters.toml" contamination "$D/truth_contamination.tsv" ;;
  esac
  call "$arm"
  for mode in off on; do
    v=$arm.$mode
    [ -s "$D/score.$v.tsv" ] || uv run --no-project python "$S/score.py" "$P/sim/truth.vcf.gz" \
      "$D/$v.vcf.gz" "$D/depth.tsv.gz" "$D/groups.tsv" > "$D/score.$v.tsv"
  done
done
echo "$name arms done"
