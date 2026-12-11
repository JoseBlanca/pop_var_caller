#!/bin/bash
set -euo pipefail
C=/Users/jose/devel/pop_var_caller/benchmarks/tomato1/crams
files=()
for s in SRR7279482 SRR7279485 SRR7279505 SRR7279506 SRR7279511 SRR7279512 SRR7279513 SRR7279514 SRR7279538 SRR7279543; do
  files+=("$C/$s.p1.bench.cram")
done
target-container/release/examples/bq_recal_first_pass /Users/jose/genomes/s_lycopersicum/4.00/S_lycopersicum_chromosomes.4.00.fa tmp/bq_c/regions80.bed tmp/bq_c/deep10.tsv "${files[@]}"
