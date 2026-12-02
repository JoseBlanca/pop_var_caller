#!/usr/bin/env bash
# vcfeval with the uncut GIAB tandem-repeat truth and the same evaluation regions. Runs on rick.
set -euo pipefail
R=$HOME/pop_var_caller/benchmark_results
OUT=$HOME/pop_var_caller/tmp/fixA_diag/vcfeval_pad100
WHOLE=$HOME/pop_var_caller/tmp/fixA_diag/truth_pad100.vcf.gz
mkdir -p "$OUT"; : > "$OUT/jobs.txt"
add() { # name prepared
  [ -s "$OUT/$1/non_snp_roc.tsv.gz" ] && return
  echo "java -Xmx6g -jar $HOME/pop_var_caller/tmp/tools/rtg-tools-3.13/RTG.jar vcfeval -b $WHOLE -c $2 -t $R/inputs/refs/GRCh38.sdf/sdf -e $R/inputs/hg002_tr/regions/regions.bed -o $OUT/$1 --ref-overlap --vcf-score-field QUAL -T 4 --sample HG002,HG002 > $OUT/$1.log 2>&1" >> "$OUT/jobs.txt"
  rm -rf "$OUT/$1"
}
for d in 5x 10x 30x 50x; do
  for c in d589b239 9486bc6f; do add pvc_${c}_$d $R/pvc/$c/hg002_tr/$d/pvc_defaults/score_HG002/calls.prepared.vcf.gz; done
done
for a in gatk deepvariant freebayes hipstr; do add ${a}_30x $R/competitors/hg002_tr/30x/$a/score_HG002/calls.prepared.vcf.gz; done
xargs -P 3 -I{} bash -c '{}' < "$OUT/jobs.txt"
echo done
