#!/usr/bin/env bash
# **The gate for a behaviour-preserving change** — a refactor, a cleanup, a rename. It answers two
# questions about the pvc built from the working tree, in about six minutes on the owner's laptop:
#
#   1. Is every output byte-identical to the recorded baseline?
#   2. Did any step get slower, or use more memory, beyond the noise measured when the baseline
#      was recorded?
#
# Usage:
#
#   scripts/code_quality_oracle.sh              # check against scripts/code_quality_oracle.baseline
#   scripts/code_quality_oracle.sh --identity   # one pass, outputs only, no timing (about 2.5 min)
#   scripts/code_quality_oracle.sh --record     # run five times and write a new baseline
#
# Exit status: 0 identical and within noise; 1 an output differs from the baseline, or two passes
# of the same build disagree; 3 outputs identical but a step got slower or larger; 2 the run could
# not be made (missing input, failed build, a step that exited non-zero).
#
# **What runs.** One pass is twenty-five steps, each a separate `pvc` process, at --threads 4:
#
#   catalog-tomato, catalog-grch38       repeat-catalog over the whole tomato and human references
#   tomato16-*                           16 tomato accessions over one 100 kb region: generate-psps,
#                                        estimate-parameters, then call-from-psps and
#                                        call-from-alignments with the fitted file (the fit
#                                        splits them into two genetic groups, so this is the
#                                        gate's one split cohort), and call-from-psps again
#                                        with --refine-genotypes. The fit runs twice: once
#                                        without the inbreeding segments, for the two calls
#                                        compared with each other, and once as a user runs
#                                        it, for the refined call and the call with segments
#   tomato63-call-from-alignments        all 63 accessions over two regions, --defaults
#   tomato1-call-from-alignments         one accession over all 80 regions (8 Mb), --defaults
#   hg002-*                              GIAB HG002 at about 290 reads a position over the first 50
#                                        benchmark regions (317 kb): generate-psps, a one-sample
#                                        estimate-parameters, call-from-psps and
#                                        call-from-alignments with that fit
#   tomato3x-*                           one sample at about 3 reads a position: accession
#                                        SRR7279529 over the first 4 regions (400 kb), read once
#                                        from its CRAM and once from a BAM copy — generate-psps
#                                        from each, a one-sample estimate-parameters,
#                                        call-from-psps, call-from-alignments from each
#   tomato315-*                          315 samples at about 3 reads a position over 30 kb:
#                                        generate-psps, call-from-psps and call-from-alignments
#                                        with --defaults, call-from-psps with --refine-genotypes
#
# Every tomato case reads benchmarks/tomato1/crams: 63 accessions, one run and one sample each,
# without the BAQ rewrite of their base qualities (pvc does not support BAQ'd input; the BAQ'd
# set this gate read until 2026-11-30 is in `crams_baq_old/`). About 11 reads a sample at a called
# record in these regions. The human reads are benchmarks/human_genome_bottle's. Both are
# git-ignored, so they are read from the main checkout (`CQ_DATA`, default the `benchmarks/`
# beside the git common directory); references come from `CQ_GENOMES` (default ~/genomes).
#
# **The two cases at the ends of the input range** have inputs made by this script with
# `samtools`, which must be on the PATH:
#
#   tomato3x   SRR7279529 is the accession nearest 3× in these regions (2.97 reads a position over
#              the first region; the 63 range from 2.4 to 30, mean 10.5). Its BAM is the whole
#              CRAM decoded and rewritten (`samtools view -b`); before it is used, its records
#              are checked equal to the CRAM's, so any difference in pvc's outputs is pvc's.
#   tomato315  five copies of each of the 63 accessions over the first 30 kb of the first region,
#              copy k a different 30% of the reads (`samtools view -s k.3`, which keeps or drops a
#              whole pair by a hash of its name, so it is the same subset on every machine) and
#              its read group and sample renamed `<name>_c<k>`. 315 files, 315 samples at about 3×
#              each (the six second runs of an accession carry their own sample name,
#              `<SM>_<SRR>`, so no two files merge). The copies are related (each pair of copies
#              shares about 30% of its reads), which is fine for a gate: it checks that outputs do
#              not move, not that they are right.
#
# Both are made once into `CQ_WORK/in` and remade when their recipe or their source files change.
# Every pass checks them: the checksum of their decoded records (`samtools view`, so a samtools that
# compresses differently does not count as a change) is one of the compared digests.
#
# **What the gate does not cover**, so a change touching these needs its own test:
#
#   - thousands of samples (315 is the most here), and a fit (estimate-parameters) over more than 16;
#   - read lengths other than 2 × 150 Illumina, and so the caps that only long reads reach;
#   - many read groups in one sample (every sample here has one; HG002's file has one);
#   - log text, warnings, errors and `--help`; every run here succeeds;
#   - a CRAM written by a tool other than samtools, and a CRAM 3.1 file;
#   - thread counts other than 4 (scripts/run_invariance_oracle.sh covers that).
#
# **What is compared, and what is left out of it.** Checksums of: both catalogs; every psp; both
# parameters files; every VCF; the window coverage and per-sample histograms each calling step
# writes (NG_WINDOW_COVERAGE_FILE, the hidden-duplication filter's input, which never reaches the
# VCF). Left out, because they legitimately differ between two runs of one build:
#
#   VCF   the `##commandline=` and `##pvcLog=` header lines
#   psp   the header's `created =`, `command-line =` and `commit =` lines (the timestamp, the
#         command, and the commit pvc was built from). The builds this script makes all name one
#         made-up commit; a binary given as CQ_BIN must come from a clean tree, because a commit
#         followed by `-dirty` makes the header longer
#   windows  row order (the rows are sorted first; the format does not promise an order)
#
# Every input is reached through a symbolic link under `CQ_WORK/in` and every path on a command
# line is relative, so the command lines — which a psp header and a VCF header record — are the
# same in every worktree. Two checks come free with the passes: each pass after the first must
# reproduce the first pass's checksums (a run-to-run difference is exit 1), and the two calling
# routes must agree with each other (call-from-psps and call-from-alignments with one parameters
# file, or both with --defaults, write the same VCF, on tomato16, hg002, tomato3x and tomato315).
# A third check is tomato3x's: the CRAM and its BAM copy must give byte-identical psps (but for
# the header's `input-alignments` line, which names the input file, and the three lines left out
# above) and the same VCF, window coverage and histograms.
#
# **How time and memory are judged.** Every step is measured with /usr/bin/time: wall seconds, peak
# resident memory, and on macOS the CPU instructions retired, which hardly move with machine load
# and so catch a slowdown that wall time hides in its noise. A check makes three passes and takes
# each step's fastest (minimum) figure; the baseline holds the minimum, median and maximum of its
# own five passes. A step is flagged when its minimum exceeds the baseline's minimum by more than
# its tolerance: 2%, or the baseline's own spread ((max − min) / min) where that is larger. The
# whole run's total wall time is judged the same way. The tolerance used is printed beside every
# step, so a reader can see which rule applied.
#
# The timing half is only meaningful on the machine and thread count it was recorded on, and on a
# quiet machine: the baseline names its host, and a check on another host compares outputs only.
# The 1-minute load average is printed before each pass; above 4 the wall times are suspect (the
# laptop has six fast cores).
#
# **Recording a new baseline** — needed after an owner-approved change that moves an output, or
# when the timing has shifted for a reason outside the code (a new OS, a new toolchain):
#
#   scripts/code_quality_oracle.sh --record
#   git diff scripts/code_quality_oracle.baseline    # which checksums moved
#
# and say in the commit which lines moved and why. Recording also keeps a copy of every output in
# `CQ_WORK/outputs/baseline`, which a later check diffs against to show *what* changed, not only
# that something did. A worktree that has never recorded has no such copy and reports checksums
# alone; record once on the base commit to get one.
#
# Settings (environment):
#   CQ_BIN      a pvc binary to use instead of building one (CARGO_TARGET_DIR=target-host, release)
#   CQ_REPS     passes to make (default 3 to check, 5 to record)
#   CQ_WORK     working directory (default tmp/code_quality_oracle)
#   CQ_BASELINE the baseline file (default scripts/code_quality_oracle.baseline)
#   CQ_DATA, CQ_GENOMES  where the reads and the references are (see above)
set -euo pipefail

root=$(cd "$(dirname "$0")/.." && pwd)

mode=check
case "${1:-}" in
  "") ;;
  --record) mode=record ;;
  --identity) mode=identity ;;
  -h|--help) sed -n '2,${/^#/!q;p;}' "$0"; exit 0 ;;
  *) echo "unknown argument: $1 (try --help)" >&2; exit 2 ;;
esac

threads=4
work=${CQ_WORK:-$root/tmp/code_quality_oracle}
baseline=${CQ_BASELINE:-$root/scripts/code_quality_oracle.baseline}
genomes=${CQ_GENOMES:-$HOME/genomes}
if [ -z "${CQ_DATA:-}" ]; then
  common=$(git -C "$root" rev-parse --path-format=absolute --git-common-dir)
  CQ_DATA=$(cd "$common/.." && pwd)/benchmarks
fi
data=$CQ_DATA
case $mode in
  record) reps=${CQ_REPS:-5} ;;
  identity) reps=1 ;;
  *) reps=${CQ_REPS:-3} ;;
esac

die() { echo "code_quality_oracle: $*" >&2; exit 2; }

# The working directory is wiped between passes, so it must be one this script owns.
case "$work" in
  "$root"/tmp/*) ;;
  *) die "CQ_WORK must lie under $root/tmp, not $work" ;;
esac

if command -v md5sum >/dev/null 2>&1; then
  md5_stdin() { md5sum | cut -d' ' -f1; }
else
  md5_stdin() { md5 -q; }
fi

# ---------------------------------------------------------------------------------------------
# Inputs
# ---------------------------------------------------------------------------------------------
tomato_fa=$genomes/s_lycopersicum/4.00/S_lycopersicum_chromosomes.4.00.fa
human_fa=$genomes/h_sapiens/gca_grch38/GCA_000001405.15_GRCh38_no_alt_plus_hs38d1_analysis_set.fna
tomato_crams=$data/tomato1/crams
tomato_bed=$data/tomato1/regions.bed
hg002_cram=$data/human_genome_bottle/crams/HG002_reads_selected_1000_rg.cram
hg002_bed=$data/human_genome_bottle/HG002_bench_azar_merged_1000.bed

for needed in "$tomato_fa" "$tomato_fa.fai" "$human_fa" "$human_fa.fai" "$tomato_bed" \
              "$hg002_cram" "$hg002_cram.crai" "$hg002_bed" "$tomato_crams/SRR7279481.p1.bench.cram"; do
  [ -r "$needed" ] || die "missing input $needed (set CQ_DATA / CQ_GENOMES)"
done
tomato_count=$(ls "$tomato_crams"/*.bench.cram | wc -l | tr -d ' ')
[ "$tomato_count" = 63 ] || die "expected 63 tomato CRAMs in $tomato_crams, found $tomato_count"
crai_count=$(ls "$tomato_crams"/*.bench.cram.crai 2>/dev/null | wc -l | tr -d ' ')
[ "$crai_count" = 63 ] || die "expected 63 .crai indexes in $tomato_crams, found $crai_count"
# The two cases at the ends of the range read the same set; one name for it keeps their recipes
# readable.
nobaq_crams=$tomato_crams
command -v samtools >/dev/null 2>&1 || die "samtools is not on the PATH (it makes tomato3x's and tomato315's inputs)"

in=$work/in
mkdir -p "$in/tomato" "$in/hg002" "$work/bin"
for f in "$tomato_fa" "$tomato_fa.fai" "$tomato_crams"/*.bench.cram "$tomato_crams"/*.bench.cram.crai; do
  ln -sf "$f" "$in/tomato/"
done
for f in "$human_fa" "$human_fa.fai" "$hg002_cram" "$hg002_cram.crai"; do
  ln -sf "$f" "$in/hg002/"
done
# The regions are copied, not linked, so a later edit to the benchmark's BED shows as a different
# slice (the baseline records each file's checksum) rather than as moved outputs.
head -n 1 "$tomato_bed" > "$in/tomato/regions1.bed"
head -n 2 "$tomato_bed" > "$in/tomato/regions2.bed"
cp "$tomato_bed" "$in/tomato/regions80.bed"
head -n 50 "$hg002_bed" > "$in/hg002/regions50.bed"

# The inputs this script makes: tomato3x's BAM copy and tomato315's 315 files (see the header).
# Each directory keeps the recipe it was made by; a different recipe, or a source file of another
# size, remakes it.
size_of() { wc -c < "$1" | tr -d ' '; }
# The checksum of the files' headers and records as samtools decodes them, in the order given.
decoded() {
  local f
  for f in "$@"; do samtools view -h --no-PG --reference "$tomato_fa" "$f"; done | md5_stdin
}
mkdir -p "$in/tomato3x" "$in/tomato315"

# The BAM's name is as long as the CRAM's, and so are the two psp directories (psps_c, psps_b):
# a psp header records its input's name and its command line, and a header of another length
# moves every offset in the block index, so equal lengths leave those two lines the only bytes
# that differ.
x3_cram=SRR7279529.p1.bench.cram
x3_bam=SRR7279529.p1.as_bam.bam
head -n 4 "$tomato_bed" > "$in/tomato3x/regions4.bed"
ln -sf "$nobaq_crams/$x3_cram" "$nobaq_crams/$x3_cram.crai" "$in/tomato3x/"
recipe="bam copy, version 1: samtools view -b --no-PG to $x3_bam; source $(size_of "$nobaq_crams/$x3_cram") bytes"
if [ "$(cat "$in/tomato3x/recipe" 2>/dev/null || true)" != "$recipe" ]; then
  echo "=== making tomato3x's BAM copy of $x3_cram ==="
  rm -f "$in/tomato3x/recipe" "$in/tomato3x"/*.bam "$in/tomato3x"/*.bam.bai
  samtools view -b --no-PG --reference "$tomato_fa" -o "$in/tomato3x/$x3_bam" "$in/tomato3x/$x3_cram" \
    && samtools index "$in/tomato3x/$x3_bam" || die "samtools could not make $x3_bam"
  [ "$(decoded "$in/tomato3x/$x3_cram")" = "$(decoded "$in/tomato3x/$x3_bam")" ] \
    || die "the BAM copy of $x3_cram does not hold the same records"
  echo "$recipe" > "$in/tomato3x/recipe"
fi
tomato3x_reads=$(decoded "$in/tomato3x/$x3_bam")

read -r cohort_chrom cohort_start _ < "$tomato_bed"
cohort_end=$((cohort_start + 30000))
printf '%s\t%d\t%d\n' "$cohort_chrom" "$cohort_start" "$cohort_end" > "$in/tomato315/region.bed"
recipe="copies, version 1: k = 1..5, samtools view -s k.3 $cohort_chrom:$((cohort_start + 1))-$cohort_end, read group and sample renamed <name>_c<k>; sources $(for f in "$nobaq_crams"/*.bench.cram; do size_of "$f"; done | md5_stdin)"
if [ "$(cat "$in/tomato315/recipe" 2>/dev/null || true)" != "$recipe" ]; then
  echo "=== making tomato315's 315 files ==="
  rm -f "$in/tomato315/recipe" "$in/tomato315"/*.bam "$in/tomato315"/*.bam.bai
  for cram in "$nobaq_crams"/*.bench.cram; do
    name=$(basename "$cram" .p1.bench.cram)
    for k in 1 2 3 4 5; do
      out=$in/tomato315/${name}_c$k.bam
      # Renames the read group's ID and SM in the header, and the RG tag of every record.
      samtools view -h --no-PG --reference "$tomato_fa" -s "$k.3" "$cram" \
          "$cohort_chrom:$((cohort_start + 1))-$cohort_end" \
        | awk -v k="$k" 'BEGIN { OFS = FS = "\t" }
            /^@RG/ { for (i = 2; i <= NF; i++) if ($i ~ /^(ID|SM):/) $i = $i "_c" k; print; next }
            /^@/ { print; next }
            { for (i = 12; i <= NF; i++) if ($i ~ /^RG:Z:/) $i = $i "_c" k; print }' \
        | samtools view -b --no-PG -o "$out" - \
        && samtools index "$out" || die "samtools could not make $out"
    done
  done
  echo "$recipe" > "$in/tomato315/recipe"
fi
tomato315_files=$(cd "$in/tomato315" && ls *.bam | wc -l | tr -d ' ')
[ "$tomato315_files" = 315 ] || die "expected 315 BAMs in $in/tomato315, found $tomato315_files"
tomato315_reads=$(cd "$in/tomato315" && decoded *.bam)

# ---------------------------------------------------------------------------------------------
# The binary
# ---------------------------------------------------------------------------------------------
# A psp's header names the commit its pvc was built from. Left alone, every commit would move every
# psp's checksum, and a build with uncommitted changes (`<commit>-dirty`) would also move the
# header's length. So every build made here is told the same commit, of a real one's length.
build_commit=0000000000000000000000000000000000000000
if [ -n "${CQ_BIN:-}" ]; then
  bin=$CQ_BIN
else
  echo "=== building pvc (release, target-host) ==="
  POP_VAR_CALLER_SOURCE_COMMIT=$build_commit \
  CARGO_TARGET_DIR="$root/target-host" cargo build --release --bin pvc --quiet \
    --manifest-path "$root/Cargo.toml" || die "the build failed"
  bin=$root/target-host/release/pvc
fi
[ -x "$bin" ] || die "no binary at $bin"
# Called as `pvc` through a link, so argv[0] — which the VCF and psp headers record — is the same
# whichever binary this is.
ln -sf "$bin" "$work/bin/pvc"
export PATH="$work/bin:$PATH"

# ---------------------------------------------------------------------------------------------
# The steps of one pass
# ---------------------------------------------------------------------------------------------
run=$work/run
measure=$work/measure.tsv

if /usr/bin/time -l true >/dev/null 2>&1; then
  time_flag=-l
elif /usr/bin/time -v true >/dev/null 2>&1; then
  time_flag=-v
else
  die "no /usr/bin/time that reports memory (BSD -l or GNU -v)"
fi

# Wall seconds, peak resident MB and instructions retired (0 where the platform does not count
# them), from one /usr/bin/time report.
parse_time() {
  if [ "$time_flag" = -l ]; then
    awk '/ real / && !w { w = $1 }
         /maximum resident set size/ { r = $1 / 1048576 }
         /instructions retired/ { i = $1 }
         END { printf "%.3f\t%.1f\t%.0f\n", w, r, i + 0 }' "$1"
  else
    awk -F': ' '/Elapsed \(wall clock\)/ { n = split($2, p, ":"); w = 0
                                          for (k = 1; k <= n; k++) w = w * 60 + p[k] }
                /Maximum resident set size/ { r = $2 / 1024 }
                END { printf "%.3f\t%.1f\t0\n", w, r }' "$1"
  fi
}

# step NAME COMMAND... — run one pvc process from inside $run, measure it, record the figures.
step() {
  local name=$1; shift
  local log=$run/logs/$name
  if ! /usr/bin/time "$time_flag" -o "$log.time" "$@" > "$log.out" 2>&1; then
    echo "step $name failed; its output, last lines ($log.out):" >&2
    tail -n 15 "$log.out" >&2
    exit 2
  fi
  local figures
  figures=$(parse_time "$log.time")
  printf '%s\t%s\t%s\n' "$rep" "$name" "$figures" >> "$measure"
  printf '  %-34s %s\n' "$name" "$(echo "$figures" | awk -F'\t' '{printf "%7.2f s %8.1f MB", $1, $2}')"
}

T=../in/tomato
H=../in/hg002
tomato_ref="--reference $T/S_lycopersicum_chromosomes.4.00.fa --catalog catalog/S_lycopersicum_chromosomes.4.00.repeats.parquet"
human_ref="--reference $H/GCA_000001405.15_GRCh38_no_alt_plus_hs38d1_analysis_set.fna --catalog catalog/GCA_000001405.15_GRCh38_no_alt_plus_hs38d1_analysis_set.fna.repeats.parquet"

# The 16 and the 63 accessions as --alignment arguments, in file-name order.
tomato16_alignments=""
for cram in $(cd "$in/tomato" && ls *.bench.cram | head -n 16); do
  tomato16_alignments="$tomato16_alignments --alignment $T/$cram"
done
tomato63_alignments=""
for cram in $(cd "$in/tomato" && ls *.bench.cram); do
  tomato63_alignments="$tomato63_alignments --alignment $T/$cram"
done
X=../in/tomato3x
C=../in/tomato315
tomato315_alignments=""
for bam in $(cd "$in/tomato315" && ls *.bam); do
  tomato315_alignments="$tomato315_alignments --alignment $C/$bam"
done

# A psp's header: the 4-byte magic, the TOML body's length as a little-endian u64, the body. The
# body's text, for reading keys out of it.
psp_header() {
  local length
  length=$(od -An -t u8 -j 4 -N 8 "$1" | tr -d ' ')
  head -c $((12 + length)) "$1" | tail -c +13
}

# psps_in_order DIR ALIGNMENT... — the psps in DIR as --psp arguments **in the order their
# alignments were given**, read from the first file each header's `input-alignments` names (a
# sample read from several files names them all), so call-from-psps writes its sample columns in
# call-from-alignments' order and the two VCFs can be compared whole.
psps_in_order() {
  local dir=$1 psp tag
  shift
  tag=$(echo "$dir" | tr / _)
  for psp in "$dir"/*.psp; do
    # The list is on one line for one file, one file a line for several.
    echo "$(psp_header "$psp" | awk '/^input-alignments = / { list = 1 }
             list && match($0, /"[^"]*"/) { print substr($0, RSTART + 1, RLENGTH - 2); exit }') $psp"
  done > "$run/logs/$tag.alignments"
  printf '%s\n' "$@" > "$run/logs/$tag.order"
  awk 'NR == FNR { psp[$1] = $2; next } $1 in psp { printf " --psp %s", psp[$1] }' \
    "$run/logs/$tag.alignments" "$run/logs/$tag.order"
}

# shellcheck disable=SC2086  # the argument strings above are split on purpose
one_pass() {
  mkdir -p "$run/logs" "$run/catalog" "$run/tomato16" "$run/tomato63" "$run/tomato1" "$run/hg002"
  cd "$run"
  step catalog-tomato pvc repeat-catalog --reference $T/S_lycopersicum_chromosomes.4.00.fa \
    --output catalog/S_lycopersicum_chromosomes.4.00.repeats.parquet \
    --threads $threads --force --quiet --log logs/catalog-tomato.pvc.log
  step catalog-grch38 pvc repeat-catalog \
    --reference $H/GCA_000001405.15_GRCh38_no_alt_plus_hs38d1_analysis_set.fna \
    --output catalog/GCA_000001405.15_GRCh38_no_alt_plus_hs38d1_analysis_set.fna.repeats.parquet \
    --threads $threads --force --quiet --log logs/catalog-grch38.pvc.log

  step tomato16-generate-psps pvc generate-psps $tomato_ref $tomato16_alignments \
    --regions $T/regions1.bed --output-dir tomato16/psps --force --quiet
  local psps
  psps=$(psps_in_order tomato16/psps $(cd "$in/tomato" && ls *.bench.cram | head -n 16))
  [ "$(echo $psps | wc -w | tr -d ' ')" = 32 ] || die "expected 16 tomato16 psps, found: $psps"
  # **The two routes are compared without segments**: call-from-alignments has none, so with them
  # the routes differ by design. The fit does not look for duplicated ones, and the calls from psps
  # do not use the inbred ones. A user's own run, with both, is tomato16-estimate-with-segments
  # below, and the two calls after it use its files.
  step tomato16-estimate-parameters pvc estimate-parameters $tomato_ref $psps \
    --no-duplicated-segments --output tomato16/parameters.toml --threads $threads --force --quiet \
    --log logs/tomato16-estimate-parameters.pvc.log
  NG_WINDOW_COVERAGE_FILE=tomato16/from_psps.windows \
  step tomato16-call-from-psps pvc call-from-psps $tomato_ref $psps \
    --parameters tomato16/parameters.toml --no-inbreeding-segments --threads $threads \
    --output tomato16/from_psps.vcf \
    --force --quiet --log logs/tomato16-call-from-psps.pvc.log
  NG_WINDOW_COVERAGE_FILE=tomato16/from_alignments.windows \
  step tomato16-call-from-alignments pvc call-from-alignments $tomato_ref $tomato16_alignments \
    --regions $T/regions1.bed --parameters tomato16/parameters.toml --threads $threads \
    --output tomato16/from_alignments.vcf --force --quiet \
    --log logs/tomato16-call-from-alignments.pvc.log
  step tomato16-estimate-with-segments pvc estimate-parameters $tomato_ref $psps \
    --output tomato16/with_segments.parameters.toml --threads $threads --force --quiet \
    --log logs/tomato16-estimate-with-segments.pvc.log
  step tomato16-call-refined pvc call-from-psps $tomato_ref $psps \
    --parameters tomato16/with_segments.parameters.toml --refine-genotypes --threads $threads \
    --output tomato16/refined.vcf --force --quiet --log logs/tomato16-call-refined.pvc.log
  step tomato16-call-with-segments pvc call-from-psps $tomato_ref $psps \
    --parameters tomato16/with_segments.parameters.toml --threads $threads \
    --output tomato16/with_segments.vcf --force --quiet \
    --log logs/tomato16-call-with-segments.pvc.log

  NG_WINDOW_COVERAGE_FILE=tomato63/from_alignments.windows \
  step tomato63-call-from-alignments pvc call-from-alignments $tomato_ref $tomato63_alignments \
    --regions $T/regions2.bed --defaults --threads $threads \
    --output tomato63/from_alignments.vcf --force --quiet \
    --log logs/tomato63-call-from-alignments.pvc.log
  step tomato1-call-from-alignments pvc call-from-alignments $tomato_ref \
    --alignment $T/SRR7279481.p1.bench.cram --regions $T/regions80.bed --defaults \
    --threads $threads --output tomato1/from_alignments.vcf --force --quiet \
    --log logs/tomato1-call-from-alignments.pvc.log

  step hg002-generate-psps pvc generate-psps $human_ref \
    --alignment $H/HG002_reads_selected_1000_rg.cram --regions $H/regions50.bed \
    --output-dir hg002/psps --force --quiet
  step hg002-estimate-parameters pvc estimate-parameters $human_ref --psp hg002/psps/HG002.psp \
    --output hg002/parameters.toml --threads $threads --force --quiet \
    --log logs/hg002-estimate-parameters.pvc.log
  NG_WINDOW_COVERAGE_FILE=hg002/from_psps.windows \
  step hg002-call-from-psps pvc call-from-psps $human_ref --psp hg002/psps/HG002.psp \
    --parameters hg002/parameters.toml --threads $threads --output hg002/from_psps.vcf \
    --force --quiet --log logs/hg002-call-from-psps.pvc.log
  NG_WINDOW_COVERAGE_FILE=hg002/from_alignments.windows \
  step hg002-call-from-alignments pvc call-from-alignments $human_ref \
    --alignment $H/HG002_reads_selected_1000_rg.cram --regions $H/regions50.bed \
    --parameters hg002/parameters.toml --threads $threads --output hg002/from_alignments.vcf \
    --force --quiet --log logs/hg002-call-from-alignments.pvc.log

  # One sample at about 3×, its CRAM and its BAM copy side by side.
  mkdir -p tomato3x tomato315
  step tomato3x-generate-psps pvc generate-psps $tomato_ref --alignment $X/$x3_cram \
    --regions $X/regions4.bed --output-dir tomato3x/psps_c --force --quiet
  step tomato3x-generate-psps-bam pvc generate-psps $tomato_ref --alignment $X/$x3_bam \
    --regions $X/regions4.bed --output-dir tomato3x/psps_b --force --quiet
  psps=$(psps_in_order tomato3x/psps_c $x3_cram)
  [ "$(echo $psps | wc -w | tr -d ' ')" = 2 ] || die "expected 1 tomato3x psp, found: $psps"
  step tomato3x-estimate-parameters pvc estimate-parameters $tomato_ref $psps \
    --output tomato3x/parameters.toml --threads $threads --force --quiet \
    --log logs/tomato3x-estimate-parameters.pvc.log
  NG_WINDOW_COVERAGE_FILE=tomato3x/from_psps.windows \
  step tomato3x-call-from-psps pvc call-from-psps $tomato_ref $psps \
    --parameters tomato3x/parameters.toml --threads $threads --output tomato3x/from_psps.vcf \
    --force --quiet --log logs/tomato3x-call-from-psps.pvc.log
  NG_WINDOW_COVERAGE_FILE=tomato3x/from_alignments.windows \
  step tomato3x-call-from-alignments pvc call-from-alignments $tomato_ref \
    --alignment $X/$x3_cram --regions $X/regions4.bed --parameters tomato3x/parameters.toml \
    --threads $threads --output tomato3x/from_alignments.vcf --force --quiet \
    --log logs/tomato3x-call-from-alignments.pvc.log
  NG_WINDOW_COVERAGE_FILE=tomato3x/from_bam.windows \
  step tomato3x-call-from-bam pvc call-from-alignments $tomato_ref \
    --alignment $X/$x3_bam --regions $X/regions4.bed --parameters tomato3x/parameters.toml \
    --threads $threads --output tomato3x/from_bam.vcf --force --quiet \
    --log logs/tomato3x-call-from-bam.pvc.log

  # 315 samples at about 3×, with the defaults (a fit over this many would take minutes).
  step tomato315-generate-psps pvc generate-psps $tomato_ref $tomato315_alignments \
    --regions $C/region.bed --output-dir tomato315/psps --force --quiet
  psps=$(psps_in_order tomato315/psps $(cd "$in/tomato315" && ls *.bam))
  [ "$(echo $psps | wc -w | tr -d ' ')" = 630 ] \
    || die "expected 315 tomato315 psps, found $(echo $psps | wc -w | tr -d ' ') words"
  NG_WINDOW_COVERAGE_FILE=tomato315/from_psps.windows \
  step tomato315-call-from-psps pvc call-from-psps $tomato_ref $psps --defaults \
    --threads $threads --output tomato315/from_psps.vcf --force --quiet \
    --log logs/tomato315-call-from-psps.pvc.log
  NG_WINDOW_COVERAGE_FILE=tomato315/from_alignments.windows \
  step tomato315-call-from-alignments pvc call-from-alignments $tomato_ref $tomato315_alignments \
    --regions $C/region.bed --defaults --threads $threads \
    --output tomato315/from_alignments.vcf --force --quiet \
    --log logs/tomato315-call-from-alignments.pvc.log
  step tomato315-call-refined pvc call-from-psps $tomato_ref $psps --defaults \
    --refine-genotypes --threads $threads --output tomato315/refined.vcf --force --quiet \
    --log logs/tomato315-call-refined.pvc.log
  cd "$root"
}

# ---------------------------------------------------------------------------------------------
# Normalising and checksumming the outputs
# ---------------------------------------------------------------------------------------------

# normalise KIND FILE — the bytes that are compared, on stdout.
normalise() {
  case $1 in
    vcf) grep -v '^##commandline=\|^##pvcLog=' "$2" ;;
    psp)
      local length
      length=$(od -An -t u8 -j 4 -N 8 "$2" | tr -d ' ')
      head -c 12 "$2"
      psp_header "$2" | grep -v '^created = \|^command-line = \|^commit = '
      tail -c +$((13 + length)) "$2"
      ;;
    # A psp read from another file of the same reads: as `psp`, without the header's
    # `input-alignments` line too. Used only to compare tomato3x's CRAM and BAM psps.
    psp_any_input)
      local length
      length=$(od -An -t u8 -j 4 -N 8 "$2" | tr -d ' ')
      head -c 12 "$2"
      psp_header "$2" | grep -v '^created = \|^command-line = \|^commit = \|^input-alignments = '
      tail -c +$((13 + length)) "$2"
      ;;
    # A directory of psps: one `name checksum` line each, so a difference names the psp.
    psps)
      local psp
      for psp in "$2"/*.psp; do
        echo "$(basename "$psp") $(normalise psp "$psp" | md5_stdin)"
      done
      ;;
    windows) LC_ALL=C sort "$2" ;;
    file) cat "$2" ;;
  esac
}

# Every compared output of a pass, as `KIND PATH` relative to $run.
artefacts() {
  echo "file catalog/S_lycopersicum_chromosomes.4.00.repeats.parquet"
  echo "file catalog/GCA_000001405.15_GRCh38_no_alt_plus_hs38d1_analysis_set.fna.repeats.parquet"
  local psp
  for psp in $(cd "$run" && ls tomato16/psps/*.psp); do echo "psp $psp"; done
  echo "file tomato16/parameters.toml"
  for side in tomato16/from_psps tomato16/from_alignments tomato63/from_alignments \
              hg002/from_psps hg002/from_alignments; do
    echo "vcf $side.vcf"
    echo "windows $side.windows"
    echo "file $side.windows.histograms"
  done
  echo "vcf tomato16/refined.vcf"
  echo "vcf tomato1/from_alignments.vcf"
  echo "psp hg002/psps/HG002.psp"
  echo "file hg002/parameters.toml"
  for psp in $(cd "$run" && ls tomato3x/psps_c/*.psp tomato3x/psps_b/*.psp); do
    echo "psp $psp"
  done
  echo "file tomato3x/parameters.toml"
  for side in tomato3x/from_psps tomato3x/from_alignments tomato3x/from_bam \
              tomato315/from_psps tomato315/from_alignments; do
    echo "vcf $side.vcf"
    echo "windows $side.windows"
    echo "file $side.windows.histograms"
  done
  echo "psps tomato315/psps"
  echo "vcf tomato315/refined.vcf"
  # The windowed inbreeding's default run (2026-12-13), last so the lines above keep their places.
  echo "vcf tomato16/with_segments.vcf"
  echo "file tomato16/with_segments.parameters.toml"
  echo "file tomato16/with_segments.parameters.toml.segments.tsv"
  # The segments of the one-sample fits.
  echo "file hg002/parameters.toml.segments.tsv"
  echo "file tomato3x/parameters.toml.segments.tsv"
}

# digests OUT [KEEP_DIR] — one `digest NAME MD5` line per output, and the slice the run walked; with
# KEEP_DIR, a copy of each normalised output too.
digests() {
  local out=$1 keep=${2:-} kind path
  : > "$out"
  for bed in tomato/regions1.bed tomato/regions2.bed tomato/regions80.bed hg002/regions50.bed; do
    echo "digest in/$bed $(md5_stdin < "$in/$bed")" >> "$out"
  done
  artefacts | while read -r kind path; do
    [ -s "$run/$path" ] || { echo "digest $path MISSING" >> "$out"; continue; }
    if [ -n "$keep" ]; then
      mkdir -p "$keep/$(dirname "$path")"
      normalise "$kind" "$run/$path" > "$keep/$path"
      echo "digest $path $(md5_stdin < "$keep/$path")" >> "$out"
    else
      echo "digest $path $(normalise "$kind" "$run/$path" | md5_stdin)" >> "$out"
    fi
  done
  # The inputs of the two cases at the ends of the range, after the outputs so that the lines
  # above keep the places they had before these cases were added.
  for bed in tomato3x/regions4.bed tomato315/region.bed; do
    echo "digest in/$bed $(md5_stdin < "$in/$bed")" >> "$out"
  done
  echo "digest in/tomato3x/reads $tomato3x_reads" >> "$out"
  echo "digest in/tomato315/reads $tomato315_reads" >> "$out"
}

# What changed in one output, read against the baseline's copy of it when this worktree has one.
explain_difference() {
  local path=$1 old=$work/outputs/baseline/$1 new=$work/outputs/current/$1
  if [ ! -f "$old" ]; then
    echo "      (no copy of the baseline's output in $work/outputs/baseline to diff against)"
    return
  fi
  case $path in
    *.vcf)
      local old_n new_n
      old_n=$(grep -vc '^#' "$old" || true); new_n=$(grep -vc '^#' "$new" || true)
      echo "      records: $old_n in the baseline, $new_n now;" \
           "$(diff "$old" "$new" | grep -c '^[<>]' || true) lines differ. First differences (< baseline, > now):"
      diff "$old" "$new" | grep '^[<>]' | head -n 6 | cut -c1-200 | sed 's/^/        /'
      ;;
    *.psp)
      if cmp -s <(psp_header "$old") <(psp_header "$new"); then
        echo "      the header is the same; the records after it differ"
      else
        echo "      the header differs:"
        diff <(psp_header "$old") <(psp_header "$new") | grep '^[<>]' | head -n 6 | cut -c1-200 \
          | sed 's/^/        /'
      fi
      ;;
    *.parquet)
      echo "      the catalog differs (sizes $(wc -c < "$old" | tr -d ' ') and $(wc -c < "$new" | tr -d ' ') bytes)"
      ;;
    *)
      diff "$old" "$new" | grep '^[<>]' | head -n 6 | cut -c1-200 | sed 's/^/        /'
      ;;
  esac
}

# ---------------------------------------------------------------------------------------------
# The passes
# ---------------------------------------------------------------------------------------------
: > "$measure"
host=$(hostname -s)
cpu=$(sysctl -n machdep.cpu.brand_string 2>/dev/null || uname -m)
status=0
echo "binary: $bin"
echo "inputs: $data, $genomes"
started=$(date +%s)

for rep in $(seq 1 "$reps"); do
  # Each pass starts empty, so a step that stopped writing an output cannot pass on a stale one.
  rm -rf "$run"
  load=$(sysctl -n vm.loadavg 2>/dev/null | awk '{print $2}' || cut -d' ' -f1 /proc/loadavg)
  echo "=== pass $rep of $reps (1-minute load $load) ==="
  one_pass
  if [ "$rep" = 1 ]; then
    rm -rf "$work/outputs/current"
    digests "$work/digests.txt" "$work/outputs/current"
    # The two calling routes, handed one parameters file, must write the same VCF.
    for cohort in tomato16 hg002 tomato3x tomato315; do
      for what in vcf windows windows.histograms; do
        if ! cmp -s "$work/outputs/current/$cohort/from_psps.$what" \
                    "$work/outputs/current/$cohort/from_alignments.$what"; then
          echo "DIFFERS: $cohort's call-from-psps and call-from-alignments wrote different .$what"
          status=1
        fi
      done
    done
    # One sample's CRAM and its BAM copy must give the same psp and the same calls.
    for what in vcf windows windows.histograms; do
      if ! cmp -s "$work/outputs/current/tomato3x/from_alignments.$what" \
                  "$work/outputs/current/tomato3x/from_bam.$what"; then
        echo "DIFFERS: tomato3x's call-from-alignments wrote different .$what from the CRAM and the BAM"
        status=1
      fi
    done
    for psp in "$run"/tomato3x/psps_c/*.psp; do
      other=$run/tomato3x/psps_b/$(basename "$psp")
      if [ ! -s "$other" ] || ! cmp -s <(normalise psp_any_input "$psp") \
                                       <(normalise psp_any_input "$other"); then
        echo "DIFFERS: tomato3x's generate-psps wrote different $(basename "$psp") from the CRAM and the BAM"
        status=1
      fi
    done
    if [ "$mode" != record ]; then
      [ -r "$baseline" ] || die "no baseline at $baseline; record one with --record"
      changed=0
      while read -r _ path sum; do
        expected=$(awk -v p="$path" '$1 == "digest" && $2 == p { print $3 }' "$baseline")
        if [ -z "$expected" ]; then
          echo "DIFFERS: $path is new (not in the baseline)"; changed=1
        elif [ "$expected" != "$sum" ]; then
          echo "DIFFERS: $path"; explain_difference "$path" || true; changed=1
        fi
      done < "$work/digests.txt"
      while read -r kind path _; do
        [ "$kind" = digest ] || continue
        grep -q "^digest $path " "$work/digests.txt" \
          || { echo "DIFFERS: $path is in the baseline but was not produced"; changed=1; }
      done < "$baseline"
      if [ "$changed" = 0 ]; then
        echo "outputs: all $(wc -l < "$work/digests.txt" | tr -d ' ') checksums match the baseline"
      else
        status=1
      fi
    fi
  else
    digests "$work/digests.again.txt"
    if ! cmp -s "$work/digests.txt" "$work/digests.again.txt"; then
      echo "DIFFERS between passes 1 and $rep of the same build (the output is not deterministic):"
      diff "$work/digests.txt" "$work/digests.again.txt" | grep '^>' | sed 's/^> digest /  /' || true
      status=1
    fi
  fi
done
elapsed=$(( $(date +%s) - started ))

# ---------------------------------------------------------------------------------------------
# Timing and memory
# ---------------------------------------------------------------------------------------------

# Per step (and TOTAL, the per-pass sum of wall time): min, median and max of wall, memory and
# instructions over the passes made.
summarise() {
  awk -F'\t' '
    { order[$2] = order[$2] ? order[$2] : ++steps; name[order[$2]] = $2
      n[$2]++; w[$2, n[$2]] = $3; r[$2, n[$2]] = $4; i[$2, n[$2]] = $5
      total[$1] += $3; reps[$1] = 1 }
    function stats(arr, s, k,   a, m, x, y, t) {
      m = n[s]
      for (x = 1; x <= m; x++) a[x] = arr[s, x]
      for (x = 2; x <= m; x++) { t = a[x]; for (y = x - 1; y >= 1 && a[y] > t; y--) a[y + 1] = a[y]; a[y + 1] = t }
      return sprintf("%s %s %s", a[1], (m % 2 ? a[(m + 1) / 2] : (a[m / 2] + a[m / 2 + 1]) / 2), a[m])
    }
    END {
      for (s = 1; s <= steps; s++) {
        k = name[s]
        printf "perf %s %s %s %s\n", k, stats(w, k), stats(r, k), stats(i, k)
      }
      m = 0; for (p in reps) { m++; tw["TOTAL", m] = total[p] }
      n["TOTAL"] = m
      printf "perf TOTAL %s 0 0 0 0 0 0\n", stats(tw, "TOTAL")
    }' "$measure"
}
summarise > "$work/perf.txt"

if [ "$mode" = record ]; then
  if [ "$status" != 0 ]; then
    echo "not recording: the passes disagreed with each other or the two calling routes differ" >&2
    exit 1
  fi
  {
    echo "# Baseline for scripts/code_quality_oracle.sh. Re-record with --record only when an output is meant"
    echo "# to change (say in the commit which lines moved and why) or the timing moved for a reason outside"
    echo "# the code. Recorded $(date -u +%Y-%m-%dT%H:%MZ) from $(git -C "$root" rev-parse --short HEAD)$(git -C "$root" diff --quiet HEAD -- src Cargo.toml Cargo.lock || echo ' (with uncommitted changes)'), $reps passes."
    echo "#"
    echo "# perf lines: step, then min median max of wall seconds, of peak resident MB, and of instructions"
    echo "# retired. They are compared only on the host and thread count below."
    echo "host $(echo "$host $cpu" | tr ' ' '_')"
    echo "threads $threads"
    cat "$work/digests.txt"
    cat "$work/perf.txt"
  } > "$baseline"
  rm -rf "$work/outputs/baseline"
  cp -R "$work/outputs/current" "$work/outputs/baseline"
  echo
  echo "recorded $baseline ($reps passes, ${elapsed}s); per step, min / median / max:"
  awk '$1 == "perf" { printf "  %-34s wall %s / %s / %s s   memory %s / %s / %s MB\n", $2, $3, $4, $5, $6, $7, $8 }' "$baseline"
  exit 0
fi

if [ "$mode" = identity ]; then
  echo "identity only: ${elapsed}s; timing not compared"
  exit "$status"
fi

base_host=$(awk '$1 == "host" { print $2 }' "$baseline")
base_threads=$(awk '$1 == "threads" { print $2 }' "$baseline")
this_host=$(echo "$host $cpu" | tr ' ' '_')
perf_status=0
echo
if [ "$base_host" != "$this_host" ] || [ "$base_threads" != "$threads" ]; then
  echo "timing NOT compared: the baseline was recorded on $base_host at $base_threads threads," \
       "this is $this_host at $threads"
else
  echo "timing and memory, fastest of $reps passes against the baseline's fastest" \
       "(tolerance: 2% or the baseline's own spread, whichever is larger):"
  printf '  %-30s %20s %22s %26s\n' step "wall s (tol)" "memory MB (tol)" "instructions G (tol)"
  awk -v report="$work/perf.verdict" '
    NR == FNR { if ($1 == "perf") { for (f = 3; f <= 11; f++) base[$2, f] = $f }; next }
    $1 == "perf" {
      flagged = ""
      line = sprintf("  %-30s", $2)
      for (m = 0; m < 3; m++) {
        f = 3 + 3 * m
        b = base[$2, f]; bmax = base[$2, f + 2]; now = $f
        if (b == "" ) { line = line sprintf(" %26s", "(new step)"); continue }
        if (b + 0 == 0) { line = line sprintf(" %26s", "-"); continue }
        tol = (bmax - b) / b; if (tol < 0.02) tol = 0.02
        change = now / b - 1
        mark = change > tol ? "  SLOWER" : (change < -tol ? "  better" : "")
        if (m == 1 && change > tol) mark = "  LARGER"
        if (change > tol) flagged = flagged " " (m == 0 ? "wall" : (m == 1 ? "memory" : "instructions"))
        scale = (m == 2 ? 1e9 : 1)
        line = line sprintf(" %8.2f %+6.1f%% (%4.1f%%)%s", now / scale, 100 * change, 100 * tol, mark)
      }
      print line
      if (flagged != "") print $2 ":" flagged > report
    }' "$baseline" "$work/perf.txt"
  if [ -s "$work/perf.verdict" ]; then perf_status=3; fi
  rm -f "$work/perf.verdict"
fi

echo
if [ "$status" != 0 ]; then
  echo "VERDICT: OUTPUT DIFFERS (exit 1) — ${elapsed}s"
  exit 1
elif [ "$perf_status" != 0 ]; then
  echo "VERDICT: outputs identical, but slower or larger beyond noise (exit 3) — ${elapsed}s"
  exit 3
fi
echo "VERDICT: identical, and within noise — ${elapsed}s"
exit 0
