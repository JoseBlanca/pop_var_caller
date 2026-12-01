#!/usr/bin/env bash
# tomato_explain.sh <pvc>: §4's inputs. The tomato flank changes main calls and A does not although
# the cohort had them as candidates (from the flank-SNP report's site_reads.tsv), their windows as a
# BED, then call-from-psps --explain-loci over those windows with <pvc> on A's psps and with main's
# binary on main's psps, and the classification of where each locus-sample is lost.
# Outputs in the worktree's tmp/flankcand/job2/.
set -euo pipefail
W=/Users/jose/devel/pop_var_caller-cq-fix-a-window
S=$(cd "$(dirname "$0")" && pwd)
J=$W/tmp/flankcand/job2; mkdir -p $J $W/tmp/pvc_tmp
TREF=/Users/jose/genomes/s_lycopersicum/4.00/S_lycopersicum_chromosomes.4.00.fa
CAT=$W/tmp/catalog/tomato.repeats.parquet
uv run --quiet python $S/tomato_lost_loci.py $W/tmp/flank/tomato/site_reads.tsv $J/candidate_loci.tsv \
  --sample 30 --sample-out $J/sample30.tsv
awk -F'\t' 'NR>1{print $1"\t"$2"\t"$3}' $J/candidate_loci.tsv | sort -k1,1 -k2,2n -u > $J/windows515.bed
$1 call-from-psps --reference $TREF --catalog $CAT --psp $W/tmp/psp/tomato/final --output $J/d_explain.vcf.gz \
  --defaults --threads 4 --force --quiet --tmp-dir $W/tmp/pvc_tmp --explain-loci $J/windows515.bed $J/d_explain.tsv
$W/tmp/runs/pvc_main call-from-psps --reference $TREF --catalog $CAT --psp $W/tmp/psp/tomato/main --output $J/main_explain.vcf.gz \
  --defaults --threads 4 --force --quiet --tmp-dir $W/tmp/pvc_tmp --explain-loci $J/windows515.bed $J/main_explain.tsv
uv run --quiet python $S/tomato_where_lost.py $W/tmp/flank/tomato/site_reads.tsv $J/d_explain.tsv $J/where_lost_d.tsv
# One locus by hand: tomato_dump_locus.py where_lost_d.tsv d_explain.tsv CONTIG WIN_START SIDE SIG,
# and the alignments: tomato_read_bases.py CONTIG START END SAMPLE...
