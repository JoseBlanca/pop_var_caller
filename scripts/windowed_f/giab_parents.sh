#!/bin/bash
# HG003 and HG004 chromosome 20 at 10x and 30x (GIAB, seed-42 downsamples from rick, sliced to
# chr20 by fetch_chr20.sh): psps (--call-satellites, as HG002's) and parameters, one sample each.
set -euo pipefail
W=/Users/jose/devel/pop_var_caller-windowed-f
PVC=${PVC:-$W/tmp/bin/pvc_c4}
REF=$HOME/genomes/h_sapiens/gca_grch38/GCA_000001405.15_GRCh38_no_alt_plus_hs38d1_analysis_set.fna
CAT=/Users/jose/devel/pop_var_caller-error-model/tmp/in/grch38.repeats.parquet
BED=/Users/jose/devel/pop_var_caller-error-model/tmp/in/chr20.bed
for s in 3 4; do for c in 10 30; do
  G=$W/tmp/giab_parents/hg${s}_$c; mkdir -p $G/psps
  [ -s $G/params.toml ] && continue
  RAYON_NUM_THREADS=4 /usr/bin/time -l $PVC generate-psps --reference $REF --catalog $CAT \
    --alignment $W/tmp/giab_parents/HG00$s.${c}x.chr20.cram --regions $BED --call-satellites \
    --output-dir $G/psps --force --quiet 2> $G/psps.time
  /usr/bin/time -l $PVC estimate-parameters --reference $REF --catalog $CAT --psp $G/psps/*.psp \
    --threads 4 --output $G/params.toml --log $G/params.log --force --quiet 2> $G/params.time
done; done
echo giab parents done
