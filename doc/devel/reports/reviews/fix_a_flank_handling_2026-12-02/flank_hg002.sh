#!/usr/bin/env bash
# flank_hg002.sh <arm>: the flank-SNP report's count of flank variants on HG002 at 5x, 10x, 30x,
# for two pairs of call sets: main against <arm>, and A (final4) against <arm>. Reuses that
# report's windows (A's psps are unchanged by the candidate rule, which acts at calling) and its
# scripts unchanged. Outputs in the worktree's tmp/flankcand/.
set -euo pipefail
W=/Users/jose/devel/pop_var_caller-cq-flank-handling
WA=/Users/jose/devel/pop_var_caller-cq-fix-a-window
D=/Users/jose/devel/pop_var_caller/benchmarks
S=$WA/doc/devel/reports/reviews/two_alignments_fix_a_flank_snps_2026-12-01
F=$WA/tmp/flank; O=$W/tmp/flankvar; mkdir -p $O
REF=/Users/jose/genomes/h_sapiens/gca_grch38/GCA_000001405.15_GRCh38_no_alt_plus_hs38d1_analysis_set.fna
arm=$1
pair() {  # base-arm depth
  local base=$1 d=$2 out=$O/sites_${1}_vs_${arm}_$2.tsv
  [ -s $out ] || uv run --quiet --with pysam python $S/flank_sites.py --ref $REF --windows $F/windows_hg002.tsv \
    --main $W/tmp/hg002/$base/$d/calls.vcf.gz --a $W/tmp/hg002/$arm/$d/calls.vcf.gz \
    --truth $D/ssr_hg002/truth/HG002_GRCh38_TandemRepeats_v1.0.1_50000.vcf.gz --truth-bed $W/tmp/hg002/regions.bed \
    --out $out 2>/dev/null
  [ -s $O/reads_${base}_vs_${arm}_$d.tsv ] || uv run --quiet --with pysam python $S/site_reads.py --sites $out \
    --rows $F/rows_a_$d.tsv --ref $REF \
    --aln HG002=$D/ssr_hg002/bam/$d/HG002_TR_v1.0.1_Tier_$d.bam --out $O/reads_${base}_vs_${arm}_$d.tsv
}
for d in 5x 10x 30x; do pair main $d & pair base $d & wait; done
for base in main base; do
  uv run --quiet python $S/summarize.py 5x=$O/reads_${base}_vs_${arm}_5x.tsv 10x=$O/reads_${base}_vs_${arm}_10x.tsv \
    30x=$O/reads_${base}_vs_${arm}_30x.tsv > $O/summary_${base}_vs_${arm}.txt
done
