#!/bin/bash
# usage: simulate.sh <population>   — one population of 100 samples at 30x, mapped.
# Populations: out self50 self90 lines lines_hyb f2 (plan.md §3.1). Runs on rick, natively.
# Output: $ROOT/pop/<population>/{sim/,master/simNNN.bam,repeats.parquet}
set -euo pipefail
pop=$1
W=${W:-$HOME/pop_var_caller-interaction}
ROOT=${ROOT:-$HOME/pvc_interaction}
export PATH=$HOME/.cargo/bin:$HOME/.local/bin:$PATH
D=$ROOT/pop/$pop; mkdir -p "$D/sim" "$D/master"
sim=$W/target/release/examples/ng_str_stutter_benchmark
pvc=$W/target/release/pvc
uv=$HOME/pop_var_caller/benchmark_results/inputs/uv
N=100
GENOME=${GENOME:-"genome_bp=4000000 contigs=4"}  # f2c12: GENOME="genome_bp=3600000 contigs=12"

haplotypes() {  # <file> <inbreeding>
  [ -s "$1" ] || UV_CACHE_DIR=$uv/cache UV_PYTHON_INSTALL_DIR=$uv/python \
    uv run --no-project --python 3.12 --with msprime==1.3.3 python "$W/scripts/msprime_haplotypes.py" \
    "$1" --samples $N --contigs 4 --contig-bp 1500000 --inbreeding "$2"
}

case $pop in
  out) F=0 ;; self50) F=0.5 ;; self90) F=0.9 ;; lines|lines_hyb) F=0.98 ;; f2|f2c12) F= ;;
  *) echo "unknown population $pop"; exit 2 ;;
esac

if [ ! -s "$D/sim/truth.vcf.gz" ]; then
  if [[ "$pop" = f2* ]]; then
    settings="cross=f2 samples=$N depth=30"
  else
    H=$ROOT/pop/haplotypes_F$F.tsv
    haplotypes "$H" "$F"
    settings="samples=$N depth=30 haplotypes=$H inbreeding=$F"
    [ "$pop" = lines_hyb ] && settings="$settings hybrids=10"
  fi
  $sim "$D/sim" $GENOME $settings threads=8 > "$D/sim/simulate.log"
  samtools faidx "$D/sim/reference.fa"
  bgzip -f "$D/sim/truth.vcf" && tabix -p vcf "$D/sim/truth.vcf.gz"
fi

seq -f %03g 0 $((N - 1)) | xargs -P "${MAPJOBS:-6}" -I{} bash -c '
  s=sim{}; D='"$D"'
  [ -s $D/master/$s.bam.bai ] && exit 0
  minimap2 -ax sr -t 4 -R "@RG\tID:$s\tSM:$s\tLB:$s\tPL:ILLUMINA" $D/sim/reference.fa \
    $D/sim/${s}_R1.fastq.gz $D/sim/${s}_R2.fastq.gz 2>/dev/null \
    | samtools sort -@ 2 -o $D/master/$s.bam - && samtools index $D/master/$s.bam \
    && rm -f $D/sim/${s}_R?.fastq.gz'
[ -s "$D/repeats.parquet" ] || $pvc repeat-catalog --reference "$D/sim/reference.fa" \
  --output "$D/repeats.parquet" --log "$D/catalog.log" --force > /dev/null
# Truth F: each sample's realised homozygote excess against the cohort's true frequencies.
bcftools query -l "$D/sim/truth.vcf.gz" > "$D/sim/samples.txt"
bcftools view -m2 -M2 -v snps "$D/sim/truth.vcf.gz" | bcftools query -f '[%GT\t]\n' \
  | uv run --no-project python "$W/doc/devel/ng/research/neighbour_evidence/interaction/truth_f.py" \
    "$D/sim/samples.txt" > "$D/sim/truth_f.tsv"
echo "$pop ready"
