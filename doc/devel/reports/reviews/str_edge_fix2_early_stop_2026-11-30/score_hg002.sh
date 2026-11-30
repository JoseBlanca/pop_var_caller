#!/usr/bin/env bash
# score_hg002.sh <base arm> <test arm> [depths...]: per-site comparison against the GIAB truth.
set -euo pipefail
W=${W:-/Users/jose/devel/pop_var_caller-cq-fix2-early-stop}  # outputs go under $W/tmp; catalogs are expected in $W/tmp/catalog (copies of the gate's, made by `pvc repeat-catalog`)
base=$1; test=$2; shift 2
depths=("$@"); [ ${#depths[@]} -gt 0 ] || depths=(5x 10x 30x 50x)
for d in "${depths[@]}"; do
  printf "%s\t%s vs %s\t" "$d" "$test" "$base"
  uv run --quiet --with pysam python "$(dirname "$0")/sitecmp.py" \
    --ref /Users/jose/genomes/h_sapiens/gca_grch38/GCA_000001405.15_GRCh38_no_alt_plus_hs38d1_analysis_set.fna \
    --truth /Users/jose/devel/pop_var_caller/benchmarks/ssr_hg002/truth/HG002_GRCh38_TandemRepeats_v1.0.1_50000.vcf.gz \
    --base $W/tmp/hg002/$base/$d/calls.vcf.gz --test $W/tmp/hg002/$test/$d/calls.vcf.gz \
    --tsv $W/tmp/hg002/sites_${test}_vs_${base}_$d.tsv
done
