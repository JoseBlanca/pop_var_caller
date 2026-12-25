#!/bin/bash
# Per-sample genotype likelihoods at a cohort's two-allele SNP sites, from psps: the file the
# first pass of the inbreeding-segment estimate writes, which `emissions.py` reads.
# Writes <out>/params.toml.autozygosity_emissions.bin and <out>/samples.txt (the file's sample
# order).
#   run_emissions.sh <pvc binary> <reference.fa> <catalog.parquet> <psp dir> <out dir>
#
# **`estimate-parameters` makes the file since 2026-12-24**, when the inbreeding-segment estimate
# moved into it: `PVC_AUTOZYGOSITY_KEEP_EMISSIONS=1` keeps the first pass's likelihoods beside
# `--output`. Until then this script set `PVC_AUTOZYGOSITY=estimate` on `call-from-psps`, a word
# the variable no longer takes, and took a parameters file as its fourth argument. There is no
# such argument now: the likelihoods are computed under the parameters this same command fits
# from the psps, which it leaves in <out>/params.toml with the segments file beside it. They are
# the likelihoods the old script gave where the file handed to it was these psps' own fit.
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
  --log "$OUT/pvc.log" --force --quiet 2> "$OUT/time.txt"
ls -la "$OUT/params.toml.autozygosity_emissions.bin"
