set -euo pipefail
D=/Users/jose/devel/pop_var_caller-lanes-het/tmp/data; S="k1:1:0 k4a:4:1 k4b:4:2 k2a:2:1 k8a:8:1"
T=$HOME/genomes/s_lycopersicum/4.00/S_lycopersicum_chromosomes.4.00.fa
H=$HOME/genomes/h_sapiens/gca_grch38/GCA_000001405.15_GRCh38_no_alt_plus_hs38d1_analysis_set.fna
run() { mkdir -p $D/$1; uv run --no-project --with pysam python /Users/jose/devel/pop_var_caller-lanes-het/tmp/scripts/deal.py $2 $3 $4 $D/$1 $S; }
TC=/Users/jose/devel/pop_var_caller/benchmarks/tomato1/crams/SRR7279540.p1.bench.cram
HC=/Users/jose/devel/pop_var_caller/benchmarks/human_genome_bottle/crams/HG002_reads_selected_1000_rg.cram
run tom30 $TC $T 1; run tom18 $TC $T 0.585; run tom10 $TC $T 0.325
run hg30 $HC $H 0.0974; run hg18 $HC $H 0.0584; run hg10 $HC $H 0.0325
run hg300 $HC $H 1
