#!/usr/bin/env bash
# sitecmp_all.sh <base arm> <test arm>: the fix-2 review's per-site scorer over four depths.
W=/Users/jose/devel/pop_var_caller-cq-fix-a-window
for d in 5x 10x 30x 50x; do
  printf "%s\t" $d
  uv run --quiet --with pysam python $W/doc/devel/reports/reviews/str_edge_fix2_early_stop_2026-11-30/sitecmp.py \
    --ref /Users/jose/genomes/h_sapiens/gca_grch38/GCA_000001405.15_GRCh38_no_alt_plus_hs38d1_analysis_set.fna \
    --truth /Users/jose/devel/pop_var_caller/benchmarks/ssr_hg002/truth/HG002_GRCh38_TandemRepeats_v1.0.1_50000.vcf.gz \
    --base $W/tmp/hg002/$1/$d/calls.vcf.gz --test $W/tmp/hg002/$2/$d/calls.vcf.gz \
    --tsv $W/tmp/hg002/sites_$2_vs_$1_$d.tsv | tail -1
done
