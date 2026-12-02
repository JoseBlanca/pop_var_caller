#!/usr/bin/env bash
# Call four of the code-quality gate's inputs (scripts/code_quality_oracle.sh) with --defaults and
# the duplication filter tagging instead of dropping, so every scored record stays in the file:
#
#   tomato63   63 accessions over two 100 kb regions (regions2.bed), about 11 reads a sample
#   tomato16   the first 16 accessions over one region (regions1.bed)
#   tomato1    one accession (SRR7279481) over 80 regions, 8 Mb
#   hg002_317kb HG002 at about 290 reads a position over the first 50 benchmark regions
#
# The gate runs tomato16 and hg002 with a fitted parameters file; here every run uses --defaults.
# Inputs are the gate's own (`$IN`, its tmp/code_quality_oracle/in); outputs go to $W/tmp/gate/.
set -euo pipefail
W=${W:-/Users/jose/devel/pop_var_caller-cq-dup-prior}
IN=${IN:-/Users/jose/devel/pop_var_caller-code-quality/tmp/code_quality_oracle/in}
CAT=${CAT:-/Users/jose/devel/pop_var_caller-code-quality/tmp/code_quality_oracle/outputs/baseline/catalog}
PVC=${PVC:-$W/target/release/pvc}
O=$W/tmp/gate
mkdir -p "$O"
T=$IN/tomato
tomato="--reference $T/S_lycopersicum_chromosomes.4.00.fa --catalog $CAT/S_lycopersicum_chromosomes.4.00.repeats.parquet"
human="--reference $IN/hg002/GCA_000001405.15_GRCh38_no_alt_plus_hs38d1_analysis_set.fna --catalog $CAT/GCA_000001405.15_GRCh38_no_alt_plus_hs38d1_analysis_set.fna.repeats.parquet"
all=(); for c in $(cd "$T" && ls *.bench.cram); do all+=(--alignment "$T/$c"); done
first16=("${all[@]:0:32}")
common=(--defaults --threads 3 --hidden-dup-tag --force --quiet)

run() { local name=$1; shift; [ -s "$O/$name.vcf" ] || "$PVC" call-from-alignments "$@" --output "$O/$name.vcf" "${common[@]}"; }
# shellcheck disable=SC2086
run tomato63 $tomato "${all[@]}" --regions "$T/regions2.bed"
# shellcheck disable=SC2086
run tomato16 $tomato "${first16[@]}" --regions "$T/regions1.bed"
# shellcheck disable=SC2086
run tomato1 $tomato --alignment "$T/SRR7279481.p1.bench.cram" --regions "$T/regions80.bed"
# shellcheck disable=SC2086
run hg002_317kb $human --alignment "$IN/hg002/HG002_reads_selected_1000_rg.cram" --regions "$IN/hg002/regions50.bed"
