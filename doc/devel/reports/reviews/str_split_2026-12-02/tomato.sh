#!/usr/bin/env bash
# tomato.sh <arm> <pvc>: the tomato cohort (63 accessions x 80 regions) called from cq-flank-handling's
# final psps (its merge-ready build; the record form does not touch psps) in drop mode, tag mode
# (--hidden-dup-tag) and with refinement on; then the 11 windows and the flank changes against main.
set -euo pipefail
W=/Users/jose/devel/pop_var_caller-cq-str-split
N=/Users/jose/devel/pop_var_caller-cq-flank-handling
WA=/Users/jose/devel/pop_var_caller-cq-fix-a-window
M=$N/doc/devel/reports/reviews/fix_a_flank_handling_2026-12-02
F2=$N/doc/devel/reports/reviews/two_alignments_fix_a_final2_2026-12-01
S=$WA/doc/devel/reports/reviews/two_alignments_fix_a_flank_snps_2026-12-01
REF=/Users/jose/genomes/s_lycopersicum/4.00/S_lycopersicum_chromosomes.4.00.fa
CAT=$N/tmp/catalog/tomato.repeats.parquet
PSP=$N/tmp/psp/tomato/final
arm=$1; pvc=$2; O=$W/tmp/srf/tomato/$arm; mkdir -p $O $W/tmp/pvc_tmp
run() { local out=$1; shift; [ -s $O/$out.vcf.gz ] || /usr/bin/time -l $pvc call-from-psps --reference $REF --catalog $CAT --psp $PSP \
  --output $O/$out.vcf.gz --defaults --threads 4 --force --quiet --tmp-dir $W/tmp/pvc_tmp "$@" 2> $O/$out.time.txt; }
run drop; run tag --hidden-dup-tag; run refined --refine-genotypes on
uv run --quiet python $M/windows_written.py $F2/windows11.tsv $WA/tmp/flank/tomato/main/calls.vcf.gz \
  $arm=$O/drop.vcf.gz ${arm}_tag=$O/tag.vcf.gz ${arm}_refined=$O/refined.vcf.gz > $O/windows11.txt
[ -s $O/flank_sites.tsv ] || uv run --quiet --with pysam python $S/flank_sites.py --ref $REF --windows $WA/tmp/flank/tomato/windows.tsv \
  --main $WA/tmp/flank/tomato/main/calls.vcf.gz --a $O/drop.vcf.gz --out $O/flank_sites.tsv 2>/dev/null
awk -F"\t" 'NR==1{for(i=1;i<=NF;i++)h[$i]=i;next}{w=$h["who"]; n[w]++; k=w SUBSEP $1":"$2; if(!(k in seen)){seen[k]=1; l[w]++}} END{for(w in n) print w"\t"n[w]"\t("l[w]" loci)"}' $O/flank_sites.tsv | sort > $O/flank_counts.txt
for v in drop tag refined; do
  bcftools index -f -t $O/$v.vcf.gz
  echo "$v norm: $(bcftools norm -c e -f $REF $O/$v.vcf.gz -Ou -o /dev/null 2>&1 | grep -c -i error) errors; shared positions: $(zcat < $O/$v.vcf.gz | grep -v '^#' | cut -f1,2 | uniq -d | wc -l | tr -d ' ')"
done > $O/validate.txt
