#!/bin/bash
# usage: cohort.sh <population> <depth> [contaminated]
# One cohort of plan.md §3: the population's 30x reads downsampled to <depth>; with
# `contaminated`, sim010-019 take 5% of their reads from sim(i+50) and sim020-029 take 2%.
# Then the default arm: psps, estimate-parameters, calls with refinement off and on, Beagle 4.1
# from the off call's PL, STITCH at the off call's SNP sites, the read-depth matrix, and scores.
# Every step is skipped when its output exists. Runs on rick, natively (STITCH in podman).
set -euo pipefail
pop=$1; depth=$2; contam=${3:-}
W=${W:-$HOME/pop_var_caller-interaction}
ROOT=${ROOT:-$HOME/pvc_interaction}
T=${T:-8}
export PATH=$HOME/.cargo/bin:$HOME/.local/bin:$PATH
S=$W/doc/devel/ng/research/neighbour_evidence/interaction
P=$ROOT/pop/$pop
name=${pop}_${depth}x${contam:+_c}
D=$ROOT/cohort/$name; mkdir -p "$D/bam" "$D/psps" "$D/logs"
pvc=$W/target/release/pvc
ref=$P/sim/reference.fa
N=100
frac() { awk -v a="$1" 'BEGIN { printf "%.6f", a / 30 }' | sed 's/^0//'; }

# ---- reads --------------------------------------------------------------------------------------
: > "$D/truth_contamination.tsv.part"
for i in $(seq 0 $((N - 1))); do
  s=$(printf sim%03d "$i"); out=$D/bam/$s.bam
  alpha=0
  if [ -n "$contam" ]; then
    if [ "$i" -ge 10 ] && [ "$i" -lt 20 ]; then alpha=0.05; elif [ "$i" -ge 20 ] && [ "$i" -lt 30 ]; then alpha=0.02; fi
  fi
  if [ ! -s "$out.bai" ]; then
    if [ "$alpha" = 0 ]; then
      samtools view -b -s "7$(frac "$depth")" -o "$out" "$P/master/$s.bam"
    else
      c=$(printf sim%03d $(((i + 50) % N)))
      own=$(awk -v d="$depth" -v a="$alpha" 'BEGIN { print d * (1 - a) }')
      foreign=$(awk -v d="$depth" -v a="$alpha" 'BEGIN { print d * a }')
      samtools view -b -s "7$(frac "$own")" -o "$D/bam/$s.own.bam" "$P/master/$s.bam"
      samtools view -h -s "11$(frac "$foreign")" "$P/master/$c.bam" \
        | awk -v OFS='\t' '/^@/ { next } { $1 = "contam_" $1; sub(/\tRG:Z:[^\t]*/, ""); print $0 "\tRG:Z:'"$s"'" }' \
        | cat <(samtools view -H "$D/bam/$s.own.bam") - \
        | samtools view -b -o "$D/bam/$s.foreign.bam" -
      # -c -p: one read group for own and foreign reads (without -c, merge renames the second
      # file's colliding @RG, so the foreign reads would form a read group of their own).
      samtools merge -f -c -p -o "$out" "$D/bam/$s.own.bam" "$D/bam/$s.foreign.bam"
      rm -f "$D/bam/$s.own.bam" "$D/bam/$s.foreign.bam"
    fi
    samtools index "$out"
  fi
  if [ "$alpha" != 0 ]; then
    total=$(samtools view -c "$out")
    foreign_reads=$(samtools view "$out" | grep -c '^contam_' || true)
    echo -e "$s\t$alpha\t$(awk -v f="$foreign_reads" -v t="$total" 'BEGIN { printf "%.5f", f / t }')" >> "$D/truth_contamination.tsv.part"
  fi
done
mv "$D/truth_contamination.tsv.part" "$D/truth_contamination.tsv"
# Sample groups for the scores: the population role, and the contamination level if any.
for i in $(seq 0 $((N - 1))); do
  role=all
  [ "$pop" = lines_hyb ] && { [ "$i" -ge 90 ] && role=hybrid || role=line; }
  [[ "$pop" = f2* ]] && { [ "$i" -lt 2 ] && role=parent || role=F2; }
  if [ -n "$contam" ]; then
    if [ "$i" -ge 10 ] && [ "$i" -lt 20 ]; then role="$role,contam5"; elif [ "$i" -ge 20 ] && [ "$i" -lt 30 ]; then role="$role,contam2"; else role="$role,clean"; fi
  fi
  printf 'sim%03d\t%s\n' "$i" "$role"
done > "$D/groups.tsv"
ls "$D"/bam/sim*.bam > "$D/bams.list"

# ---- pvc ----------------------------------------------------------------------------------------
ls "$D"/bam/sim*.bam | xargs -P "$T" -I{} sh -c "f={}; s=\$(basename \$f .bam); [ -s $D/psps/\$s.psp ] || \
  $pvc generate-psps --reference $ref --catalog $P/repeats.parquet --alignment \$f \
  --regions $P/sim/confident.bed --output-dir $D/psps --force > /dev/null 2>&1"
psps=(); for f in "$D"/psps/sim*.psp; do psps+=(--psp "$f"); done
[ "${#psps[@]}" = $((2 * N)) ] || { echo "$name: $((${#psps[@]} / 2)) psps, expected $N"; exit 1; }

fit() {  # <arm> [extra estimate-parameters options]
  local arm=$1; shift
  [ -s "$D/$arm.parameters.toml" ] || $pvc estimate-parameters --reference "$ref" \
    --catalog "$P/repeats.parquet" "${psps[@]}" "$@" --output "$D/$arm.parameters.toml" \
    --log "$D/logs/$arm.fit.log" --threads "$T" --force > /dev/null
}
call() {  # <arm>: refinement off and on, from <arm>.parameters.toml
  local arm=$1 mode
  for mode in off on; do
    [ -s "$D/$arm.$mode.vcf.gz" ] || $pvc call-from-psps --reference "$ref" \
      --catalog "$P/repeats.parquet" "${psps[@]}" --parameters "$D/$arm.parameters.toml" \
      --refine-genotypes $mode --output "$D/$arm.$mode.vcf.gz" --log "$D/logs/$arm.$mode.log" \
      --threads "$T" --force > /dev/null
  done
}
fit default
call default
if [ -n "${SKIP_COMPETITORS:-}" ]; then B=; else

# ---- competitors --------------------------------------------------------------------------------
case $pop in out) F=0 ;; self50) F=0.5 ;; self90) F=0.9 ;; lines|lines_hyb) F=0.98 ;; f2) F= ;; esac
B=$D/beagle; mkdir -p "$B"
if [ ! -s "$B/phased.vcf.gz" ]; then
  if [ -n "$F" ]; then  # the population's effective recombination (selfing scales it by 1 - F)
    awk -v OFS='\t' -v F="$F" '{ print $1, ".", 0, 1; print $1, ".", $2 * 1e-6 * (1 - F), $2 }' "$ref.fai" > "$B/genetic.map"
    ne="ne=$(awk -v F="$F" 'BEGIN { printf "%d", 10000 / (1 + F) }')"
  else  # the F2: one crossover a contig a meiosis
    awk -v OFS='\t' '{ print $1, ".", 0, 1; print $1, ".", 100, $2 }' "$ref.fai" > "$B/genetic.map"
    ne=""
  fi
  jar=$HOME/pop_var_caller/tmp/tools/beagle/beagle.27Jan18.7e1.jar
  bc="java -Xmx8g -jar $jar map=$B/genetic.map $ne nthreads=$T"
  $bc gl="$D/default.off.vcf.gz" out="$B/imputed" > "$B/imputed.stdout"
  $bc gt="$B/imputed.vcf.gz" out="$B/phased" > "$B/phased.stdout"
fi
X=$D/stitch; mkdir -p "$X/tmp"
[ -s "$D/default.off.vcf.gz.tbi" ] || bcftools index -t -f "$D/default.off.vcf.gz"
if [ ! -s "$X/calls.vcf.gz" ]; then
  if [ -n "$F" ]; then K=20; ngen=$(awk -v F="$F" 'BEGIN { printf "%d", 4 * 10000 / (1 + F) / 20 }'); else K=2; ngen=2; fi
  sed "s#^#$D/bam/#; s#\$#.bam#" "$P/sim/samples.txt" > "$X/bams.list"
  vcfs=()
  while read -r chrom len _; do
    bcftools view -H -r "$chrom" -m2 -M2 -v snps "$D/default.off.vcf.gz" | cut -f1,2,4,5 | awk "length(\$3) == 1 && length(\$4) == 1" > "$X/$chrom.pos"
    rate=$(awk -v F="$F" -v L="$len" 'BEGIN { if (F == "") printf "%.6f", 100 / (L / 1e6); else printf "%.6f", (1 - F) }')
    [ -s "$X/stitch.$chrom.vcf.gz" ] || podman run --rm -v "$ROOT:$ROOT" quay.io/biocontainers/r-stitch:1.8.5--r44h64f727c_0 \
      STITCH.R --chr="$chrom" --bamlist="$X/bams.list" --posfile="$X/$chrom.pos" --outputdir="$X" \
      --tempdir="$X/tmp" --K=$K --nGen="$ngen" --expRate="$rate" --method=diploid --nCores="$T" \
      > "$X/stitch.$chrom.log" 2>&1
    bcftools reheader --fai "$ref.fai" -o "$X/rh.$chrom.vcf.gz" "$X/stitch.$chrom.vcf.gz"
    vcfs+=("$X/rh.$chrom.vcf.gz")
  done < "$ref.fai"
  bcftools concat --no-version -Oz -o "$X/calls.vcf.gz" "${vcfs[@]}" && bcftools index -t -f "$X/calls.vcf.gz"
  rm -rf "$X/tmp"
fi
fi  # SKIP_COMPETITORS

# ---- which sample has reads where, then scores --------------------------------------------------
if [ ! -s "$D/depth.tsv.gz" ]; then
  bcftools query -f '%CHROM\t%POS0\t%END\n' "$P/sim/truth.vcf.gz" > "$D/sites.bed"
  sed "s#^#$D/bam/#; s#\$#.bam#" "$P/sim/samples.txt" > "$D/bams.ordered"
  samtools depth -a -J -b "$D/sites.bed" -f "$D/bams.ordered" | gzip > "$D/depth.tsv.gz"
fi
for v in default.off default.on ${SKIP_COMPETITORS:+_}beagle/phased ${SKIP_COMPETITORS:+_}stitch/calls; do
  [ "${v#_}" = "$v" ] || continue
  [ -s "$D/score.${v//\//_}.tsv" ] || uv run --no-project python "$S/score.py" "$P/sim/truth.vcf.gz" \
    "$D/$v.vcf.gz" "$D/depth.tsv.gz" "$D/groups.tsv" > "$D/score.${v//\//_}.tsv"
done
echo "$name done"
