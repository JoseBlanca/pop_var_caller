#!/bin/bash
# usage: diag.sh <cohort name> [arm]  — rerun the batches fit with a pvc built with the
# contamination diagnostics (PVC_CONTAM_DEBUG prints, per read group, the fitted share with the
# sample's heterozygosity held at its F and left free, and each likelihood ratio), keeping stderr.
# PVC names the binary; the arm (default `diag`) names the outputs <arm>.parameters.toml and
# logs/<arm>.stderr. Starts from the cohort's batches fit.
set -euo pipefail
# rick busy: with this file present, start nothing (2026-12-02).
[ -e "$HOME/pvc_interaction/STOP_QUEUES" ] && { echo "$1 skipped (STOP_QUEUES)"; exit 0; }
name=$1; arm=${2:-diag}
ROOT=${ROOT:-$HOME/pvc_interaction}
T=${T:-8}
pvc=${PVC:?PVC must name the pvc binary}
pop=$(echo "$name" | sed -E 's/_[0-9]+x(_c)?$//'); P=$ROOT/pop/$pop
D=$ROOT/cohort/$name
ref=$P/sim/reference.fa
psps=(); for f in "$D"/psps/sim*.psp; do psps+=(--psp "$f"); done
awk -v OFS='\t' '{ print $1, "one" }' "$P/sim/samples.txt" > "$D/batches.tsv"
start=(); [ -s "$D/batches.parameters.toml" ] && start=(--start-from "$D/batches.parameters.toml")
[ -s "$D/$arm.parameters.toml" ] || PVC_CONTAM_DEBUG=1 $pvc estimate-parameters --reference "$ref" \
  --catalog "$P/repeats.parquet" "${psps[@]}" --sequencing-batches "$D/batches.tsv" "${start[@]}" \
  --output "$D/$arm.parameters.toml" --log "$D/logs/$arm.fit.log" --threads "$T" --force \
  > /dev/null 2> "$D/logs/$arm.stderr"
echo "$name $arm done"
