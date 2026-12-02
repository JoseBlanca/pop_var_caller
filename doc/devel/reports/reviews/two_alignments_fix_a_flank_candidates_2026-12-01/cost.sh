#!/usr/bin/env bash
# cost.sh <label> <pvc>: what one build costs on HG002 at 30x (50,000 regions) and on the tomato
# cohort, measured with /usr/bin/time -l (instructions retired, peak memory, wall time):
#   generate-psps on the 30x BAM; call-from-psps from A's 30x psp; call-from-psps from A's tomato
#   psps; and, for the candidate count, call-from-psps with --explain-loci over every region.
# Each step runs at --threads 4 / RAYON_NUM_THREADS=4. Outputs in tmp/flankcand/cost/<label>/.
set -euo pipefail
W=/Users/jose/devel/pop_var_caller-cq-fix-a-window
D=/Users/jose/devel/pop_var_caller/benchmarks
REF=/Users/jose/genomes/h_sapiens/gca_grch38/GCA_000001405.15_GRCh38_no_alt_plus_hs38d1_analysis_set.fna
TREF=/Users/jose/genomes/s_lycopersicum/4.00/S_lycopersicum_chromosomes.4.00.fa
label=$1; pvc=$2
O=$W/tmp/flankcand/cost/$label; mkdir -p $O/psp $W/tmp/pvc_tmp
T=(/usr/bin/time -l)
RAYON_NUM_THREADS=4 "${T[@]}" $pvc generate-psps --reference $W/tmp/hg002/typing/GRCh38.fna \
  --catalog $W/tmp/catalog/grch38.repeats.parquet --alignment $D/ssr_hg002/bam/30x/HG002_TR_v1.0.1_Tier_30x.bam \
  --regions $W/tmp/hg002/regions.bed --output-dir $O/psp --call-satellites --force --quiet 2> $O/generate.time
cmp $O/psp/HG002.psp $W/tmp/flank/psp_a/30x/HG002.psp && echo "psp identical to A's" > $O/psp_identical.txt
for run in 1 2; do
  "${T[@]}" $pvc call-from-psps --reference $REF --catalog $W/tmp/catalog/grch38.repeats.parquet \
    --psp $W/tmp/flank/psp_a/30x --output $O/hg002_30x.vcf.gz \
    --defaults --refine-genotypes off --threads 4 --force --quiet --tmp-dir $W/tmp/pvc_tmp 2> $O/call_hg002.$run.time
  "${T[@]}" $pvc call-from-psps --reference $TREF --catalog $W/tmp/catalog/tomato.repeats.parquet \
    --psp $W/tmp/psp/tomato/final --output $O/tomato.vcf.gz \
    --defaults --threads 4 --force --quiet --tmp-dir $W/tmp/pvc_tmp 2> $O/call_tomato.$run.time
done
$pvc call-from-psps --reference $REF --catalog $W/tmp/catalog/grch38.repeats.parquet \
  --psp $W/tmp/flank/psp_a/30x --output $O/hg002_30x.explain.vcf.gz \
  --defaults --refine-genotypes off --threads 4 --force --quiet --tmp-dir $W/tmp/pvc_tmp \
  --explain-loci $W/tmp/hg002/regions.bed $O/hg002_30x.explain.tsv
