#!/usr/bin/env bash
# run_tomato.sh: the tomato cohort (63 accessions x 80 regions) from the psps of fix A's report
# (tmp/psp/tomato/{main,final}; A's were written by tmp/runs/pvc_final2, the build before the
# requested-region rule changed, and are called here by pvc_final4), called with --defaults,
# then the flank sites main and A disagree on and the reads behind them. No truth.
set -euo pipefail
W=/Users/jose/devel/pop_var_caller-cq-fix-a-window
B=/Users/jose/devel/pop_var_caller/benchmarks/tomato1
S=$(cd "$(dirname "$0")" && pwd)
F=$W/tmp/flank/tomato; mkdir -p $F/main $F/a $F/rows_a $F/rows_main $W/tmp/pvc_tmp
REF=/Users/jose/genomes/s_lycopersicum/4.00/S_lycopersicum_chromosomes.4.00.fa
CAT=$W/tmp/catalog/tomato.repeats.parquet
[ -s $F/main/calls.vcf.gz ] || $W/tmp/runs/pvc_main call-from-psps --reference $REF --catalog $CAT --psp $W/tmp/psp/tomato/main \
  --output $F/main/calls.vcf.gz --defaults --threads 4 --force --quiet --tmp-dir $W/tmp/pvc_tmp
[ -s $F/a/calls.vcf.gz ] || $W/tmp/runs/pvc_final4 call-from-psps --reference $REF --catalog $CAT --psp $W/tmp/psp/tomato/final \
  --output $F/a/calls.vcf.gz --defaults --threads 4 --force --quiet --tmp-dir $W/tmp/pvc_tmp
one() { $W/tmp/runs/$1 dev inspect-psp --psp $2 --regions $B/regions.bed --quiet \
  | awk -F'\t' '/^#/ || $1=="contig" || $4=="repeat_tract" || $4=="repeat_bundle"' > $3; }
i=0
for arm in final:pvc_final4:rows_a main:pvc_main:rows_main; do
  IFS=: read dir bin rows <<< "$arm"
  for p in $W/tmp/psp/tomato/$dir/*.psp; do
    n=$(basename $p .psp)
    [ -s $F/$rows/$n.tsv ] || { one $bin $p $F/$rows/$n.tsv & i=$((i + 1)); }
    [ $((i % 4)) -eq 0 ] && wait
  done
done
wait
uv run --quiet python $S/windows.py --a $F/rows_a/*.tsv --main $F/rows_main/*.tsv > $F/windows.tsv
uv run --quiet --with pysam python $S/flank_sites.py --ref $REF --windows $F/windows.tsv \
  --main $F/main/calls.vcf.gz --a $F/a/calls.vcf.gz --out $F/sites.tsv 2>/dev/null
# Sample name (SM) -> CRAM.
alns=$(uv run --quiet --with pysam python -c "
import glob, pysam
for p in sorted(glob.glob('$B/crams/*.bench.cram')):
    h = pysam.AlignmentFile(p, reference_filename='$REF').header.to_dict()
    for sm in sorted({rg['SM'] for rg in h.get('RG', [])}):
        print(f'{sm}={p}')
")
uv run --quiet --with pysam python $S/site_reads.py --sites $F/sites.tsv --rows $F/rows_a/*.tsv --ref $REF \
  --aln $alns --out $F/site_reads.tsv
uv run --quiet python $S/summarize.py tomato=$F/site_reads.tsv
