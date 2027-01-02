#!/bin/bash
# truth.sh DATASET SPLIT MODE [TAG]: vcfeval, annotated, inside the benchmark regions
W=/Users/jose/devel/pop_var_caller-lanes-fix/tmp; t=${4:-base}; o=$W/eval2/$t/$1/$2.$3; [ -e $o/done ] && exit; mkdir -p $W/eval2/$t/$1
RTG_MEM=3G /Users/jose/devel/tools/rtg-tools-3.13/rtg vcfeval -T 2 -t ~/genomes/h_sapiens/gca_grch38/*.sdf -b /Users/jose/devel/pop_var_caller-lanes-het/tmp/truth/truth.vcf.gz -c $W/runs/$t/$1/$2/$3.vcf.gz -e /Users/jose/devel/pop_var_caller/benchmarks/human_genome_bottle/HG002_bench_azar_merged_1000.bed --output-mode=annotate -f QUAL -o $o > $o.log 2>&1
