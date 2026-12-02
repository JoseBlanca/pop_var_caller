#!/usr/bin/env bash
# Rescore pvc (two commits) and competitors with both tract readouts. Runs on rick.
set -euo pipefail
R=$HOME/pop_var_caller/benchmark_results
OUT=$HOME/pop_var_caller/tmp/fixA_diag/rescore
S=$HOME/pop_var_caller/tmp/fixA_diag/tract_qual_experiment.py
mkdir -p "$OUT"
jobs_file=$OUT/jobs.txt; : > "$jobs_file"
for depth in 5x 10x 30x 50x; do
  for arm in pvc:d589b239 pvc:9486bc6f gatk deepvariant freebayes hipstr; do
    case $arm in
      pvc:*) c=${arm#pvc:}; q=$R/pvc/$c/hg002_tr/$depth/pvc_defaults/calls.vcf.gz; name=pvc_$c;;
      freebayes) q=$R/competitors/hg002_tr/$depth/freebayes/score_tracts/calls.min_qual.vcf.gz; name=freebayes;;
      *) q=$R/competitors/hg002_tr/$depth/$arm/calls.vcf.gz; name=$arm;;
    esac
    for mode in tract covering edges; do
      d=$OUT/$name/$depth/$mode; mkdir -p "$d"
      truth=$R/inputs/giab/cut/hg002_tr/truth.vcf.gz; conf=$R/inputs/hg002_tr/regions/regions.bed; ro=$mode
      if [ $mode = edges ]; then truth=$HOME/pop_var_caller/tmp/fixA_diag/truth_pad100.vcf.gz; conf=$HOME/pop_var_caller/tmp/fixA_diag/regions_pad10.bed; ro=covering; fi
      [ -s "$d/verdicts.tsv" ] && continue
      echo "python3 $S --reference $R/inputs/giab/reference/GCA_000001405.15_GRCh38_no_alt_plus_hs38d1_analysis_set.fna --truth $truth --query $q --confident-bed $conf --tract-bed $R/inputs/hg002_tr/tracts/tracts.bed --arm $name --ground hg002_tr --depth $depth --sample HG002 --calibration-out $d/cal.tsv --sweep-out $d/sweep.tsv --genotype-out $d/genotype.tsv --verdicts-out $d/verdicts.tsv --genotype-sample HG002 --truth-errors $HOME/pop_var_caller/benchmarks/suite/data/hg002_tr/truth_errors.tsv --tract-readout $ro > $d/log 2>&1" >> "$jobs_file"
    done
  done
done
wc -l < "$jobs_file"
xargs -P 3 -I{} bash -c '{}' < "$jobs_file"
echo done
