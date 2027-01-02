#!/bin/bash
# Per-sample genotype likelihoods at a cohort's two-allele SNP sites, from psps: the file the
# first pass of the inbreeding-segment estimate writes, which `emissions.py` reads.
# Writes <out>/params.toml.autozygosity_emissions.bin and <out>/samples.txt (the file's sample
# order).
#   run_emissions.sh <pvc binary> <reference.fa> <catalog.parquet> <psp dir> <out dir>
#
# `estimate-parameters --no-duplicated-segments` computes the likelihoods, under the parameters it
# fits from the psps, which it leaves in <out>/params.toml with the segments file beside it;
# `PVC_AUTOZYGOSITY_KEEP_EMISSIONS=1` keeps them beside `--output`. Without the flag, a cohort of
# five samples or more finds its inbred segments before the fits and computes none.
#
# **The samples are in sample-name order, by bytes**, whatever order the psps are named in:
# `estimate-parameters` sorts the cohort so. A psp is named for its sample by `generate-psps`,
# so samples.txt is the psps' names sorted the same way (`LC_ALL=C`); a psp renamed by hand
# would put a file name there and not its sample's name.
set -euo pipefail
PVC=$1; REF=$2; CAT=$3; PSPS=$4; OUT=$5
mkdir -p "$OUT"
args=()
for p in "$PSPS"/*.psp; do args+=(--psp "$p"); done
for p in "$PSPS"/*.psp; do basename "$p" .psp; done | LC_ALL=C sort > "$OUT/samples.txt"
# Time and peak memory go to <out>/time.txt where /usr/bin/time exists (`-l` on macOS, `-v` on
# Linux); the dev container has none, and the command then runs untimed.
timed=()
if [[ -x /usr/bin/time ]]; then
  if /usr/bin/time -l true > /dev/null 2>&1; then timed=(/usr/bin/time -l); else timed=(/usr/bin/time -v); fi
fi
PVC_AUTOZYGOSITY_KEEP_EMISSIONS=1 ${timed[@]+"${timed[@]}"} "$PVC" estimate-parameters \
  --reference "$REF" --catalog "$CAT" "${args[@]}" --output "$OUT/params.toml" --threads 3 \
  --no-duplicated-segments --log "$OUT/pvc.log" --force --quiet 2> "$OUT/time.txt"
ls -la "$OUT/params.toml.autozygosity_emissions.bin"
