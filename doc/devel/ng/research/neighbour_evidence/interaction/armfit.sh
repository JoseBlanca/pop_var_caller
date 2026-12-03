#!/bin/bash
# usage: armfit.sh <cohort name> <arm>  — the batches fit rerun with the pvc binary named by PVC
# under the arm name <arm> (outputs <arm>.parameters.toml, <arm>.{off,on}.vcf.gz, score2.<arm>.*.tsv).
# Fits from scratch; START_FROM=1 starts from the batches fit. Runs on rick after cohort.sh and arms.sh.
set -euo pipefail
# rick busy: with this file present, start nothing (2026-12-02).
[ -e "$HOME/pvc_interaction/STOP_QUEUES" ] && { echo "$1 skipped (STOP_QUEUES)"; exit 0; }
name=$1; arm=$2
ROOT=${ROOT:-$HOME/pvc_interaction}
T=${T:-8}
export PATH=$HOME/.cargo/bin:$HOME/.local/bin:$PATH
S=$HOME/pop_var_caller-interaction/doc/devel/ng/research/neighbour_evidence/interaction
pvc=${PVC:?PVC must name the pvc binary}
pop=$(echo "$name" | sed -E 's/_[0-9]+x(_c)?$//'); P=$ROOT/pop/$pop
D=$ROOT/cohort/$name
ref=$P/sim/reference.fa
psps=(); for f in "$D"/psps/sim*.psp; do psps+=(--psp "$f"); done
awk -v OFS='\t' '{ print $1, "one" }' "$P/sim/samples.txt" > "$D/batches.tsv"
start=(); [ -n "${START_FROM:-}" ] && [ -s "$D/batches.parameters.toml" ] && start=(--start-from "$D/batches.parameters.toml")  # off by default: on the F2 at 15x it crawled (2 h against 17 min from scratch)
[ -s "$D/$arm.parameters.toml" ] || $pvc estimate-parameters --reference "$ref" \
  --catalog "$P/repeats.parquet" "${psps[@]}" --sequencing-batches "$D/batches.tsv" "${start[@]}" \
  --output "$D/$arm.parameters.toml" --log "$D/logs/$arm.fit.log" --threads "$T" --force > /dev/null
for mode in off on; do
  [ -s "$D/$arm.$mode.vcf.gz" ] || $pvc call-from-psps --reference "$ref" \
    --catalog "$P/repeats.parquet" "${psps[@]}" --parameters "$D/$arm.parameters.toml" \
    --refine-genotypes $mode --output "$D/$arm.$mode.vcf.gz" --log "$D/logs/$arm.$mode.log" \
    --threads "$T" --force > /dev/null
  [ -s "$D/score2.$arm.$mode.tsv" ] || uv run --no-project python "$S/score.py" "$P/sim/truth.vcf.gz" \
    "$D/$arm.$mode.vcf.gz" "$D/depth.tsv.gz" "$D/groups.tsv" > "$D/score2.$arm.$mode.tsv"
done
echo "$name $arm done"
