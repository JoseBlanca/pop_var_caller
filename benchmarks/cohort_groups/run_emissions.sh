#!/bin/bash
# Per-sample genotype likelihoods at a cohort's two-allele SNP sites, from psps, with the first pass
# of the inbreeding-segment model (branch windowed-f-en2). Writes <out>/params.toml.autozygosity_emissions.bin
# and <out>/samples.txt (the run's sample order, the --psp order).
#   run_emissions.sh <pvc binary> <reference.fa> <catalog.parquet> <parameters.toml> <psp dir> <out dir>
set -euo pipefail
PVC=$1; REF=$2; CAT=$3; PARAMS=$4; PSPS=$5; OUT=$6
mkdir -p "$OUT"
cp "$PARAMS" "$OUT/params.toml"   # estimate mode rewrites its --parameters
args=()
: > "$OUT/samples.txt"
for p in "$PSPS"/*.psp; do args+=(--psp "$p"); basename "$p" .psp >> "$OUT/samples.txt"; done
PVC_AUTOZYGOSITY=estimate PVC_AUTOZYGOSITY_KEEP_EMISSIONS=1 /usr/bin/time -l "$PVC" call-from-psps \
  --reference "$REF" --catalog "$CAT" "${args[@]}" --parameters "$OUT/params.toml" --threads 3 \
  --output "$OUT/calls.vcf.gz" --log "$OUT/pvc.log" --tmp-dir "$OUT" --force --quiet 2> "$OUT/time.txt"
ls -la "$OUT/params.toml.autozygosity_emissions.bin"
