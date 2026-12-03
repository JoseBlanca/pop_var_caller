#!/bin/bash
# usage: hetfree.sh <cohort name>  — the `hetfree` arm: the batches fit rerun with the prototype of
# branch contam-free-het (the contamination fit lets the sample's own heterozygosity rise above what
# its F allows before reads are put down to another sample), then calls off/on and scores.
# Starts from the cohort's batches fit when there is one. Runs on rick after cohort.sh and arms.sh.
set -euo pipefail
name=$1
ROOT=${ROOT:-$HOME/pvc_interaction}
T=${T:-8}
export PATH=$HOME/.cargo/bin:$HOME/.local/bin:$PATH
S=$HOME/pop_var_caller-interaction/doc/devel/ng/research/neighbour_evidence/interaction
pvc=${PVC:-$HOME/pop_var_caller-contam-het/target/release/pvc}
pop=$(echo "$name" | sed -E 's/_[0-9]+x(_c)?$//'); P=$ROOT/pop/$pop
D=$ROOT/cohort/$name
ref=$P/sim/reference.fa
psps=(); for f in "$D"/psps/sim*.psp; do psps+=(--psp "$f"); done
awk -v OFS='\t' '{ print $1, "one" }' "$P/sim/samples.txt" > "$D/batches.tsv"
start=(); [ -s "$D/batches.parameters.toml" ] && start=(--start-from "$D/batches.parameters.toml")
[ -s "$D/hetfree.parameters.toml" ] || $pvc estimate-parameters --reference "$ref" \
  --catalog "$P/repeats.parquet" "${psps[@]}" --sequencing-batches "$D/batches.tsv" "${start[@]}" \
  --output "$D/hetfree.parameters.toml" --log "$D/logs/hetfree.fit.log" --threads "$T" --force > /dev/null
for mode in off on; do
  [ -s "$D/hetfree.$mode.vcf.gz" ] || $pvc call-from-psps --reference "$ref" \
    --catalog "$P/repeats.parquet" "${psps[@]}" --parameters "$D/hetfree.parameters.toml" \
    --refine-genotypes $mode --output "$D/hetfree.$mode.vcf.gz" --log "$D/logs/hetfree.$mode.log" \
    --threads "$T" --force > /dev/null
  [ -s "$D/score2.hetfree.$mode.tsv" ] || uv run --no-project python "$S/score.py" "$P/sim/truth.vcf.gz" \
    "$D/hetfree.$mode.vcf.gz" "$D/depth.tsv.gz" "$D/groups.tsv" > "$D/score2.hetfree.$mode.tsv"
done
echo "$name hetfree done"
