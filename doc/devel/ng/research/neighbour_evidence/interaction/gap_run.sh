#!/bin/bash
# usage: gap_run.sh <tag> <cohort>...   (environment: PVC_GAP_* knobs, PVC binary, T threads)
# PVC_GAP_TRUTH=TRUTH reads $ROOT/gap/truth_hap.<population>.tsv (gap_truth_haplotypes.py).
# One refinement-on call of each cohort with the cohort's default parameters, into
# $ROOT/gap/runs/<cohort>/<tag>/, then score.py. Skips a cohort whose score exists.
set -uo pipefail
tag=$1; shift
ROOT=${ROOT:-$HOME/pvc_interaction}
S=$HOME/pop_var_caller-interaction/doc/devel/ng/research/neighbour_evidence/interaction
PVC=${PVC:-$HOME/pop_var_caller-imputation/target/release/pvc}
T=${T:-4}
for name in "$@"; do
  D=$ROOT/cohort/$name
  pop=$(echo "$name" | sed -E 's/_[0-9]+x(_c)?$//'); P=$ROOT/pop/$pop
  O=$ROOT/gap/runs/$name/$tag; mkdir -p "$O"
  [ -s "$O/score.tsv" ] && continue
  # PVC_GAP_TRUTH=TRUTH: the truth-template oracle with this population's truth haplotypes
  if [ "${PVC_GAP_TRUTH:-}" = TRUTH ] || [ -n "${TRUTH_POP:-}" ]; then
    export TRUTH_POP=1 PVC_GAP_TRUTH=$ROOT/gap/truth_hap.$pop.tsv
  fi
  env | grep '^PVC_GAP_' > "$O/knobs.txt"
  psps=(); for f in "$D"/psps/sim*.psp; do psps+=(--psp "$f"); done
  "$PVC" call-from-psps --reference "$P/sim/reference.fa" --catalog "$P/repeats.parquet" "${psps[@]}" \
    --parameters "$D/default.parameters.toml" --refine-genotypes on --output "$O/on.vcf.gz" \
    --log "$O/run.log" --threads "$T" --force > /dev/null 2>&1 || { echo "$name $tag FAILED"; continue; }
  ~/.local/bin/uv run --no-project python "$S/score.py" "$P/sim/truth.vcf.gz" "$O/on.vcf.gz" \
    "$D/depth.tsv.gz" "$D/groups.tsv" > "$O/score.tsv"
done
