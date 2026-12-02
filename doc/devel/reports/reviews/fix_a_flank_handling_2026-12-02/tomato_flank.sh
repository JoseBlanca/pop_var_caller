#!/usr/bin/env bash
# tomato_flank.sh <arm>: the flank-SNP report's flank_sites.py on tomato, main against <arm>'s
# drop-mode calls: flank changes (locus-samples) only main calls, and only the arm calls.
set -euo pipefail
N=/Users/jose/devel/pop_var_caller-cq-flank-handling
WA=/Users/jose/devel/pop_var_caller-cq-fix-a-window
S=$WA/doc/devel/reports/reviews/two_alignments_fix_a_flank_snps_2026-12-01
REF=/Users/jose/genomes/s_lycopersicum/4.00/S_lycopersicum_chromosomes.4.00.fa
arm=$1; O=$N/tmp/tomato/$arm
[ -s $O/flank_sites.tsv ] || uv run --quiet --with pysam python $S/flank_sites.py --ref $REF --windows $WA/tmp/flank/tomato/windows.tsv \
  --main $WA/tmp/flank/tomato/main/calls.vcf.gz --a $O/calls.vcf.gz --out $O/flank_sites.tsv 2>/dev/null
awk -F"\t" 'NR==1{for(i=1;i<=NF;i++)h[$i]=i;next}{w=$h["who"]; n[w]++; k=w SUBSEP $1":"$2; if(!(k in seen)){seen[k]=1; l[w]++}} END{for(w in n) print w"\t"n[w]"\t("l[w]" loci)"}' $O/flank_sites.tsv | sort
