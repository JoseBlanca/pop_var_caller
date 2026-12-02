#!/usr/bin/env bash
# run_hg002.sh: fix A's psps at 5x/10x/30x, the windows, the flank sites main and A disagree on,
# and the reads behind them. Reuses the VCFs of fix A's report (tmp/hg002/{main,final4}/<depth>,
# written by ../two_alignments_fix_a_window_2026-12-01/hg002_run.sh with tmp/runs/pvc_main and
# tmp/runs/pvc_final4). Writes under the worktree's tmp/flank/.
set -euo pipefail
W=/Users/jose/devel/pop_var_caller-cq-fix-a-window
D=/Users/jose/devel/pop_var_caller/benchmarks
S=$(cd "$(dirname "$0")" && pwd)
F=$W/tmp/flank; mkdir -p $F
REF=/Users/jose/genomes/h_sapiens/gca_grch38/GCA_000001405.15_GRCh38_no_alt_plus_hs38d1_analysis_set.fna
filt() { awk -F'\t' '/^#/ || $1=="contig" || $4=="repeat_tract" || $4=="repeat_bundle"'; }
for d in 5x 10x 30x; do
  out=$F/psp_a/$d; mkdir -p $out
  [ -s $out/HG002.psp ] || RAYON_NUM_THREADS=4 $W/tmp/runs/pvc_final4 generate-psps --reference $W/tmp/hg002/typing/GRCh38.fna \
    --catalog $W/tmp/catalog/grch38.repeats.parquet --alignment $D/ssr_hg002/bam/$d/HG002_TR_v1.0.1_Tier_$d.bam \
    --regions $W/tmp/hg002/regions.bed --output-dir $out --call-satellites --force --quiet
  [ -s $F/rows_a_$d.tsv ] || $W/tmp/runs/pvc_final4 dev inspect-psp --psp $out/HG002.psp --regions $W/tmp/hg002/regions.bed --quiet | filt > $F/rows_a_$d.tsv
done
# main's STR loci (the unwidened repeats), from main's 30x psp of fix A's report.
[ -s $F/rows_main_30x.tsv ] || $W/tmp/runs/pvc_main dev inspect-psp --psp $W/tmp/psp/hg30/main/HG002.psp --regions $W/tmp/hg002/regions.bed --quiet | filt > $F/rows_main_30x.tsv
uv run --quiet python $S/windows.py --a $F/rows_a_30x.tsv $F/rows_a_10x.tsv $F/rows_a_5x.tsv --main $F/rows_main_30x.tsv > $F/windows_hg002.tsv
for d in 5x 10x 30x; do
  uv run --quiet --with pysam python $S/flank_sites.py --ref $REF --windows $F/windows_hg002.tsv \
    --main $W/tmp/hg002/main/$d/calls.vcf.gz --a $W/tmp/hg002/final4/$d/calls.vcf.gz \
    --truth $D/ssr_hg002/truth/HG002_GRCh38_TandemRepeats_v1.0.1_50000.vcf.gz --truth-bed $W/tmp/hg002/regions.bed \
    --out $F/sites_hg002_$d.tsv 2>/dev/null
  uv run --quiet --with pysam python $S/site_reads.py --sites $F/sites_hg002_$d.tsv --rows $F/rows_a_$d.tsv --ref $REF \
    --aln HG002=$D/ssr_hg002/bam/$d/HG002_TR_v1.0.1_Tier_$d.bam --out $F/reads_hg002_$d.tsv
done
uv run --quiet python $S/summarize.py 5x=$F/reads_hg002_5x.tsv 10x=$F/reads_hg002_10x.tsv 30x=$F/reads_hg002_30x.tsv
