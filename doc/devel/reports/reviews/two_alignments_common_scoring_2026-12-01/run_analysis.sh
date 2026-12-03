#!/usr/bin/env bash
# run_analysis.sh: after run_all.sh — the score tables, the classification of tract-alone losses and
# gains (every depth, plus a 30-tract random sample at 30x for A and D), and A's region-edge sites
# against GIAB v4.2.1. Outputs under the cases worktree's tmp/common_scoring.
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
C=/Users/jose/devel/pop_var_caller-cq-two-alignments-cases
AW=/Users/jose/devel/pop_var_caller-cq-fix-a-window
O=$C/tmp/common_scoring
REF=/Users/jose/genomes/h_sapiens/gca_grch38/GCA_000001405.15_GRCh38_no_alt_plus_hs38d1_analysis_set.fna
G=/Users/jose/devel/pop_var_caller/benchmarks/giab/all_bench_regions
uv run --quiet python $here/summarise.py $O /Users/jose/devel/pop_var_caller-cq-fix-d-pairhmm/tmp/fix_d/hg002_tr/win.cases.tsv > $O/tables.txt
for f in A B D; do for d in 5x 10x 30x 50x; do
  extra=()
  [ $d = 30x ] && [ $f != B ] && extra=(--sample 30 --sample-out $O/losses_${f}_$d.sample.tsv)
  uv run --quiet python $here/classify_losses.py --main-verdicts $O/a_main_$d.verdicts.tsv \
    --fix-verdicts $O/a_${f}_$d.verdicts.tsv --main-atom $O/c_main_$d.tracts.tsv \
    --fix-atom $O/c_${f}_$d.tracts.tsv ${extra[@]+"${extra[@]}"} > $O/losses_${f}_$d.txt
done; done
uv run --quiet --with pysam python $here/edge_sites_v421.py --ref $REF \
  --sites $AW/tmp/hg002/sites_final4_vs_main_30x.tsv --regions $AW/tmp/hg002/regions.bed \
  --v421 $G/vcfs/HG002_GRCh38_1_22_v4.2.1_benchmark.vcf.gz \
  --v421-bed $G/bed/HG002_GRCh38_1_22_v4.2.1_benchmark_noinconsistent.bed \
  --base $AW/tmp/hg002/main/30x/calls.vcf.gz --test $AW/tmp/hg002/final4/30x/calls.vcf.gz \
  --out $O/edge_sites_A_30x.tsv > $O/edge_sites_A_30x.summary.txt
