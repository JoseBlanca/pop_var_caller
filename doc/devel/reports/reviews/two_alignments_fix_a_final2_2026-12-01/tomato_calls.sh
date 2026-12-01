#!/usr/bin/env bash
# tomato_calls.sh <arm> <pvc>: the tomato cohort (63 accessions x 80 regions) called from <arm>'s own
# psps (tmp/psp/tomato/<arm>, psp_measure.sh) in drop mode (the default) and in tag mode
# (--hidden-dup-tag), then the flank-SNP report's flank-variant comparison against main and against
# A's first build, with its scripts unchanged (as the flank-candidate report's flank_tomato.sh).
set -euo pipefail
W=/Users/jose/devel/pop_var_caller-cq-fix-a-window
B=/Users/jose/devel/pop_var_caller/benchmarks/tomato1
S=$W/doc/devel/reports/reviews/two_alignments_fix_a_flank_snps_2026-12-01
T=$W/tmp/flank/tomato; O=$W/tmp/flankcand/tomato; mkdir -p $O/$1 $O/${1}_tag $W/tmp/pvc_tmp
REF=/Users/jose/genomes/s_lycopersicum/4.00/S_lycopersicum_chromosomes.4.00.fa
CAT=$W/tmp/catalog/tomato.repeats.parquet
arm=$1; pvc=$2
[ -s $O/$arm/calls.vcf.gz ] || /usr/bin/time -l $pvc call-from-psps --reference $REF --catalog $CAT --psp $W/tmp/psp/tomato/$arm \
  --output $O/$arm/calls.vcf.gz --defaults --threads 4 --force --quiet --tmp-dir $W/tmp/pvc_tmp 2> $O/$arm/time.txt
[ -s $O/${arm}_tag/calls.vcf.gz ] || $pvc call-from-psps --reference $REF --catalog $CAT --psp $W/tmp/psp/tomato/$arm \
  --output $O/${arm}_tag/calls.vcf.gz --defaults --hidden-dup-tag --threads 4 --force --quiet --tmp-dir $W/tmp/pvc_tmp
alns=$(uv run --quiet --with pysam python -c "
import glob, pysam
for p in sorted(glob.glob('$B/crams/*.bench.cram')):
    h = pysam.AlignmentFile(p, reference_filename='$REF').header.to_dict()
    for sm in sorted({rg['SM'] for rg in h.get('RG', [])}):
        print(f'{sm}={p}')
")
for base in main a; do
  [ -s $O/sites_${base}_vs_$arm.tsv ] || uv run --quiet --with pysam python $S/flank_sites.py --ref $REF --windows $T/windows.tsv \
    --main $T/$base/calls.vcf.gz --a $O/$arm/calls.vcf.gz --out $O/sites_${base}_vs_$arm.tsv 2>/dev/null
  [ -s $O/reads_${base}_vs_$arm.tsv ] || uv run --quiet --with pysam python $S/site_reads.py --sites $O/sites_${base}_vs_$arm.tsv \
    --rows $T/rows_a/*.tsv --ref $REF --aln $alns --out $O/reads_${base}_vs_$arm.tsv 2>/dev/null
  uv run --quiet python $S/summarize.py tomato=$O/reads_${base}_vs_$arm.tsv > $O/summary_${base}_vs_$arm.txt
done
