#!/usr/bin/env bash
# check_reuse.sh DEPTH: rerun A, B and D's release binaries (each worktree's target-host/release/pvc)
# at one depth with the reports' call settings, and compare the records with the call sets reused
# by run_all.sh. Prints one line per arm: identical or differs. 2 threads, one arm at a time.
set -euo pipefail
d=${1:-5x}
C=/Users/jose/devel/pop_var_caller-cq-two-alignments-cases
O=$C/tmp/common_scoring/reuse; mkdir -p $O/pvc_tmp
BEN=/Users/jose/devel/pop_var_caller/benchmarks/ssr_hg002
REF=/Users/jose/genomes/h_sapiens/gca_grch38/GCA_000001405.15_GRCh38_no_alt_plus_hs38d1_analysis_set.fna
CAT=$C/tmp/two_alignments/results/20261201_114253/catalog.grch38.parquet
REGIONS=/Users/jose/devel/pop_var_caller-cq-fix-a-window/tmp/hg002/regions.bed
declare -a arms=(
  "A /Users/jose/devel/pop_var_caller-cq-fix-a-window /Users/jose/devel/pop_var_caller-cq-fix-a-window/tmp/hg002/final4/$d/calls.vcf.gz"
  "B /Users/jose/devel/pop_var_caller-cq-fix-b-realign /Users/jose/devel/pop_var_caller-cq-fix-b-realign/tmp/hg002/final/$d/calls.vcf.gz"
  "D /Users/jose/devel/pop_var_caller-cq-fix-d-pairhmm /Users/jose/devel/pop_var_caller-cq-fix-d-pairhmm/tmp/fix_d/hg002_tr_final/test/$d/calls.vcf.gz"
)
for row in "${arms[@]}"; do
  read -r arm wt old <<< "$row"
  new=$O/${arm}_$d.vcf.gz
  "$wt/target-host/release/pvc" call-from-alignments --reference $REF --catalog $CAT \
    --alignment $BEN/bam/$d/HG002_TR_v1.0.1_Tier_$d.bam --regions $REGIONS --output "$new" \
    --defaults --threads 2 --call-satellites --refine-genotypes off --force --quiet --tmp-dir $O/pvc_tmp
  if cmp -s <(gzip -dc "$old" | grep -v '^#') <(gzip -dc "$new" | grep -v '^#'); then
    echo "$arm $d identical"
  else
    echo "$arm $d differs: $(diff <(gzip -dc "$old" | grep -v '^#') <(gzip -dc "$new" | grep -v '^#') | grep -c '^[<>]') lines"
  fi
done
