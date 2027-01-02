#!/bin/bash
# **Run-level invariances on real reads**: the same cohort called in ways that must not change the
# calls, compared byte for byte. Spec doc/devel/ng/spec/run_streaming.md §12 names most of these
# and the unit tests hold them on one-contig fixtures; this runs them where real reads, a real
# catalog and a fitted parameters file give a defect somewhere to show up.
#
#   psps      generate-psps with the alignments reversed: the same psps, but for the header's
#             `created` and `command-line`
#   fit       estimate-parameters at 1 thread and at each of THREAD_COUNTS, and with the psps
#             reversed: the same parameters file and the same segments file, which
#             estimate-parameters writes beside it
#   segments  dev detect-segments at 1 thread, at the last of THREAD_COUNTS and with the psps
#             reversed: the segments file estimate-parameters wrote. Only from five samples, the
#             fewest it takes
#   psp       call-from-psps at 1 thread, at each of THREAD_COUNTS, with the psps reversed, and
#             with a narrow locus-building region: the same VCF
#   direct    call-from-alignments at 1 thread, at each of THREAD_COUNTS, and with the alignments
#             reversed: the same VCF; and with parameters fitted without looking for duplicated
#             segments (--no-duplicated-segments), the VCF of psp mode called without the
#             inbreeding segments (--no-inbreeding-segments): the direct route has neither
#   refined   call-from-psps --refine-genotypes at 1 thread, at each of THREAD_COUNTS and with a
#             narrow locus-building region: the same VCF; and stopped on purpose before refinement
#             and finished by resume-calling: the same VCF. Not with the psps reversed: samples
#             equally alike are taken in the run's order, and each sample's random draws are
#             seeded by its place in it (neighbour_evidence_pass.md §3.3, neighbour_evidence_phasing.md
#             §5), so another order refines some genotypes differently by design
#   regions   call-from-psps with the fitted parameters over every region, and once per BED line
#             with the results joined: the same records. Only with the hidden-dup filter off
#             (--hidden-dup-fdr 0), whose false-discovery rate is a genome-wide quantity and so
#             legitimately depends on what else was called. The segments are on:
#             estimate-parameters found them over everything the psps cover, so a run over
#             one BED line reads the segments a run over every line reads. Not on the direct route: it
#             measures the base-quality recalibration and the fragment bound on the reads it
#             calls, so one BED line is scored with numbers measured on that line alone.
#             BED lines that meet inside a repeat region each call that repeat (by design,
#             `grown_over_str_ground`), so the joined runs then hold it twice: cut the BED
#             outside repeats.
#
# **Several thread counts, not one.** How the ground is cut into building regions depends on the
# thread count (`round_shape_for`), so a defect at a region's edge shows at some counts and not
# others: on HG002 chr20 the output was the same at 1 and 6 threads and different at 2. Each count
# is compared with 1 thread. The thread-count runs also write the window each record read
# (NG_WINDOW_COVERAGE_FILE) and those are compared too, because a window lost at a region's edge
# moves the VCF only where it moves the hidden-duplication filter's fit.
#
# A reversed cohort writes its sample columns reversed, so every VCF is normalised before the
# comparison: its sample columns sorted by name, and the two header lines that record the command
# and the log path dropped. Nothing else is touched.
#
# Every check runs and reports; the script exits 1 at the end if any differed.
#
# Usage:
#
#   scripts/run_invariance_oracle.sh <reference.fa> <catalog.parquet> <regions.bed> \
#       <output-dir> <alignment.cram>...
#
# PVC_BIN picks the binary; without it, the newest of target{,-container}/{soak,release}/pvc.
# The soak build is preferred because it carries debug assertions and overflow checks, so every
# run here doubles as a run under those. THREAD_COUNTS (default "2 3 6") lists the counts compared
# with 1 thread; the last of them is used for the checks that are not about threads.
set -eu

if [ "$#" -lt 5 ]; then
  sed -n '2,${/^#/!q;p;}' "$0"
  exit 2
fi

reference=$1; catalog=$2; regions=$3; out=$4
shift 4
alignments=("$@")
read -r -a thread_counts <<< "${THREAD_COUNTS:-2 3 6}"
threads=${thread_counts[${#thread_counts[@]} - 1]}

root=$(cd "$(dirname "$0")/.." && pwd)
bin=${PVC_BIN:-}
if [ -z "$bin" ]; then
  for candidate in "$root"/target{,-container}/{soak,release}/pvc; do
    if [ -x "$candidate" ] && { [ -z "$bin" ] || [ "$candidate" -nt "$bin" ]; }; then
      bin=$candidate
    fi
  done
fi
if [ -z "$bin" ]; then
  echo "no build of pvc; build one first (cargo build --profile soak --bin pvc)" >&2
  exit 1
fi
echo "binary: $bin"
mkdir -p "$out"

failures=0

# run <where its output goes> <command>...: says why a run failed, which `set -e` alone does not.
run() {
  local into=$1; shift
  if ! "$@" > "$into" 2>&1; then
    echo "FAILED     $*" >&2
    tail -3 "$into" | sed 's/^/    /' >&2
    exit 1
  fi
}

# Sample columns sorted by name, `##commandline` and `##pvcLog` dropped. awk on macOS has no
# asort, hence the insertion sort over the header's names.
normalise_vcf() {
  awk -F'\t' -v OFS='\t' '
    /^##commandline=|^##pvcLog=/ { next }
    /^##/ { print; next }
    /^#CHROM/ {
      n = 0
      for (i = 10; i <= NF; i++) { n++; name[n] = $i; col[n] = i }
      for (i = 2; i <= n; i++) {
        for (j = i; j > 1 && name[j - 1] > name[j]; j--) {
          t = name[j]; name[j] = name[j - 1]; name[j - 1] = t
          t = col[j]; col[j] = col[j - 1]; col[j - 1] = t
        }
      }
    }
    {
      line = $1
      for (i = 2; i <= 9 && i <= NF; i++) line = line OFS $i
      for (k = 1; k <= n; k++) line = line OFS $(col[k])
      print line
    }' "$1"
}

# **PARALOG_LR below -20 is not compared between two orders of the samples.** It is taken from the
# logarithm of one minus a number that rounds to one, so what is written there is the rounding of a
# product taken in the samples' order: on GIAB at 290 reads, -37.3118 in one order and -37.7343 in
# the other (bug_hunt_by_running_2027-01.md). No call rests on it; PARALOG_POST is 0 either way.
without_rounding_noise() {
  awk -F'\t' -v OFS='\t' '
    !/^#/ && match($8, /PARALOG_LR=-[0-9.]+/) && substr($8, RSTART + 12, RLENGTH - 12) + 0 > 20 {
      $8 = substr($8, 1, RSTART - 1) "PARALOG_LR=below-20" substr($8, RSTART + RLENGTH) }
    { print }'
}

# compare <label> <reference-file> <other-file> [vcf|vcf-reordered]
compare() {
  local label=$1 a=$2 b=$3 kind=${4:-}
  if [ "$kind" = vcf ]; then
    normalise_vcf "$a" > "$a.normalised"; a=$a.normalised
    normalise_vcf "$b" > "$b.normalised"; b=$b.normalised
  elif [ "$kind" = vcf-reordered ]; then
    normalise_vcf "$a" | without_rounding_noise > "$a.reordered"; a=$a.reordered
    normalise_vcf "$b" | without_rounding_noise > "$b.reordered"; b=$b.reordered
  fi
  if cmp -s "$a" "$b"; then
    echo "SAME       $label ($(grep -vc '^#' "$a" || true) non-header lines)"
  else
    echo "DIFFERENT  $label"
    diff "$a" "$b" | head -20 | sed 's/^/    /'
    echo "    ($(diff "$a" "$b" | grep -c '^[<>]') differing lines)"
    failures=$((failures + 1))
  fi
}

# The parameters file a run scored with, from between its log's marker lines.
parameters_from_log() {
  sed -n '/^# ---- parameters file begins ----$/,/^# ---- parameters file ends ----$/p' "$1" \
    | sed '1d;$d'
}

reversed=()
for ((i = ${#alignments[@]} - 1; i >= 0; i--)); do reversed+=("${alignments[i]}"); done
as_args() { local flag=$1; shift; for f in "$@"; do printf '%s\n%s\n' "$flag" "$f"; done; }

echo "=== walking the alignments into psps ==="
psps=$out/psps
# A name as long as the other's: the header holds the command, and its length moves every offset.
psps_reversed=$out/pspr
mkdir -p "$psps" "$psps_reversed"
walk() {
  local into=$1; shift
  # shellcheck disable=SC2046
  run "$out/generate.log" "$bin" generate-psps --reference "$reference" --catalog "$catalog" \
    $(as_args --alignment "$@") --regions "$regions" --output-dir "$into" --force
}
walk "$psps" "${alignments[@]}"
psp_files=("$psps"/*.psp)
walk "$psps_reversed" "${reversed[@]}"
without_the_command() { LC_ALL=C sed '/^created = /d; /^command-line = /d' "$1"; }
for psp in "${psp_files[@]}"; do
  name=$(basename "$psp")
  without_the_command "$psp" > "$out/psp.one"
  without_the_command "$psps_reversed/$name" > "$out/psp.other"
  compare "psps: alignments reversed, $name" "$out/psp.one" "$out/psp.other"
done
psp_reversed=()
for ((i = ${#psp_files[@]} - 1; i >= 0; i--)); do psp_reversed+=("${psp_files[i]}"); done

echo "=== fit ==="
segments_suffix=.segments.tsv
fit_extra=""
fit() {
  local name=$1 nthreads=$2; shift 2
  # shellcheck disable=SC2086
  run "$out/$name.fit.stdout" "$bin" estimate-parameters --reference "$reference" --catalog "$catalog" \
    $(as_args --psp "$@") --threads "$nthreads" \
    $fit_extra --output "$out/$name.parameters.toml" --log "$out/$name.fit.log" --force
}
fit fit_t1 1 "${psp_files[@]}"
for n in "${thread_counts[@]}"; do
  fit "fit_t$n" "$n" "${psp_files[@]}"
  compare "fit: 1 thread vs $n" "$out/fit_t1.parameters.toml" "$out/fit_t$n.parameters.toml"
  compare "fit: segments, 1 thread vs $n" \
    "$out/fit_t1.parameters.toml$segments_suffix" "$out/fit_t$n.parameters.toml$segments_suffix"
done
# Calling looks for the segments file beside the parameters file, under its name: copy both.
cp "$out/fit_t$threads.parameters.toml" "$out/fit_tn.parameters.toml"
cp "$out/fit_t$threads.parameters.toml$segments_suffix" "$out/fit_tn.parameters.toml$segments_suffix"
fit fit_reversed "$threads" "${psp_reversed[@]}"
compare "fit: psps reversed" "$out/fit_tn.parameters.toml" "$out/fit_reversed.parameters.toml"
compare "fit: segments, psps reversed" \
  "$out/fit_tn.parameters.toml$segments_suffix" "$out/fit_reversed.parameters.toml$segments_suffix"
parameters=$out/fit_tn.parameters.toml
if [ "${#psp_files[@]}" -ge 5 ]; then
  echo "=== segments ==="
  detect() {
    local name=$1 nthreads=$2; shift 2
    # shellcheck disable=SC2046
    run "$out/$name.stdout" "$bin" dev detect-segments --reference "$reference" \
      $(as_args --psp "$@") --threads "$nthreads" --output "$out/$name.segments.tsv" --force
    compare "segments: $name, and estimate-parameters" \
      "$parameters$segments_suffix" "$out/$name.segments.tsv"
  }
  detect detected_t1 1 "${psp_files[@]}"
  detect detected_tn "$threads" "${psp_files[@]}"
  detect detected_reversed "$threads" "${psp_reversed[@]}"
fi
# For the direct route, which cannot leave a sample out of its duplicated segments.
fit_extra=--no-duplicated-segments fit fit_whole "$threads" "${psp_files[@]}"
parameters_whole=$out/fit_whole.parameters.toml

echo "=== psp mode ==="
call_psps() {
  local name=$1 nthreads=$2 extra=$3; shift 3
  # shellcheck disable=SC2086
  NG_WINDOW_COVERAGE_FILE=$out/$name.windows.tsv \
    run "$out/$name.stdout" "$bin" call-from-psps --reference "$reference" --catalog "$catalog" \
    $(as_args --psp "$@") --parameters "$parameters" --threads "$nthreads" $extra \
    --output "$out/$name.vcf" --log "$out/$name.log" --force
}
call_psps psp_t1 1 "" "${psp_files[@]}"
for n in "${thread_counts[@]}"; do
  call_psps "psp_t$n" "$n" "" "${psp_files[@]}"
  compare "psp: 1 thread vs $n" "$out/psp_t1.vcf" "$out/psp_t$n.vcf" vcf
  compare "psp: windows read, 1 thread vs $n" "$out/psp_t1.windows.tsv" "$out/psp_t$n.windows.tsv"
done
cp "$out/psp_t$threads.vcf" "$out/psp_tn.vcf"
call_psps psp_reversed "$threads" "" "${psp_reversed[@]}"
call_psps psp_narrow "$threads" "--locus-builder-regions-len 7919" "${psp_files[@]}"
compare "psp: psps reversed" "$out/psp_tn.vcf" "$out/psp_reversed.vcf" vcf-reordered
compare "psp: 7,919-base locus-building regions" "$out/psp_tn.vcf" "$out/psp_narrow.vcf" vcf

echo "=== refined ==="
call_psps refined_t1 1 "--refine-genotypes" "${psp_files[@]}"
for n in "${thread_counts[@]}"; do
  call_psps "refined_t$n" "$n" "--refine-genotypes" "${psp_files[@]}"
  compare "refined: 1 thread vs $n" "$out/refined_t1.vcf" "$out/refined_t$n.vcf" vcf
done
call_psps refined_narrow "$threads" "--refine-genotypes --locus-builder-regions-len 7919" \
  "${psp_files[@]}"
compare "refined: 7,919-base locus-building regions" \
  "$out/refined_t1.vcf" "$out/refined_narrow.vcf" vcf
# A window of 1 byte fits nothing: the run stops after calling and keeps what resuming needs. Where
# refinement has nothing to do (one sample) it does not stop, and there is nothing to resume.
kept=$(mktemp -d "$out/kept.XXXXXX")
# shellcheck disable=SC2046
if "$bin" call-from-psps --reference "$reference" --catalog "$catalog" \
  $(as_args --psp "${psp_files[@]}") --parameters "$parameters" --threads "$threads" \
  --refine-genotypes --refine-window-bytes 1 --tmp-dir "$kept" --output "$out/stopped.vcf" \
  --log "$out/stopped.log" --force > "$out/stopped.stdout" 2>&1; then
  echo "           refined: the run to resume did not stop, so resuming is not compared"
else
  run "$out/resumed.stdout" "$bin" resume-calling --scratch-dir "$kept"/pvc_tmp_* \
    --refine-window-bytes 32000000000 --threads "$threads" --output "$out/resumed.vcf" \
    --log "$out/resumed.log" --force
  compare "refined: stopped and resumed vs never stopped" \
    "$out/refined_t1.vcf" "$out/resumed.vcf" vcf
fi

echo "=== direct mode ==="
call_direct() {
  local name=$1 nthreads=$2 extra=$3; shift 3
  # shellcheck disable=SC2086
  NG_WINDOW_COVERAGE_FILE=$out/$name.windows.tsv \
    run "$out/$name.stdout" "$bin" call-from-alignments --reference "$reference" --catalog "$catalog" \
    $(as_args --alignment "$@") --threads "$nthreads" $extra \
    --output "$out/$name.vcf" --log "$out/$name.log" --force
}
call_direct direct_t1 1 "--defaults --regions $regions" "${alignments[@]}"
for n in "${thread_counts[@]}"; do
  call_direct "direct_t$n" "$n" "--defaults --regions $regions" "${alignments[@]}"
  compare "direct: 1 thread vs $n" "$out/direct_t1.vcf" "$out/direct_t$n.vcf" vcf
  compare "direct: windows read, 1 thread vs $n" \
    "$out/direct_t1.windows.tsv" "$out/direct_t$n.windows.tsv"
done
cp "$out/direct_t$threads.vcf" "$out/direct_tn.vcf"
call_direct direct_reversed "$threads" "--defaults --regions $regions" "${reversed[@]}"
call_direct direct_fitted "$threads" "--parameters $parameters_whole --regions $regions" \
  "${alignments[@]}"
compare "direct: alignments reversed" "$out/direct_tn.vcf" "$out/direct_reversed.vcf" vcf-reordered
# Against a psp run without any segments: call-from-alignments has none, and a cohort
# with inbred samples is called differently with them by design (63 tomato accessions: 1,497
# lines apart with them, none without).
parameters=$parameters_whole call_psps psp_no_segments "$threads" "--no-inbreeding-segments" "${psp_files[@]}"
compare "direct vs psp mode, fitted parameters, no inbreeding segments" \
  "$out/psp_no_segments.vcf" "$out/direct_fitted.vcf" vcf

echo "=== regions ==="
# On the psp route, with the fitted parameters: the direct route measures the base-quality
# recalibration and the fragment bound on the reads of the ground it calls, so a run over one BED
# line scores its reads with numbers measured on that line alone, and differs by design. The
# segments are on: they were found once, by estimate-parameters, over everything.
regions_psps() {
  local name=$1 extra=$2
  call_psps "$name" "$threads" "--hidden-dup-fdr 0 $extra" "${psp_files[@]}"
}
regions_psps regions_whole ""
mkdir -p "$out/regions_split"
line=0
while read -r contig start end _; do
  line=$((line + 1))
  printf '%s\t%s\t%s\n' "$contig" "$start" "$end" > "$out/regions_split/$line.bed"
  regions_psps "regions_split/$line" "--regions $out/regions_split/$line.bed"
done < <(grep -v '^#\|^track\|^browser' "$regions")
# The joined file takes the header of the first piece; the records are each piece's, put in the
# order a whole run writes them — contigs as the header's `##contig` lines list them, then by
# position. Not BED order: a BED sorted by name puts chr10 before chr2, and a whole run does not.
{
  grep '^#' "$out/regions_split/1.vcf"
  for ((i = 1; i <= line; i++)); do grep -v '^#' "$out/regions_split/$i.vcf" || true; done |
    awk -F'\t' -v OFS='\t' -v header="$out/regions_split/1.vcf" '
      BEGIN {
        while ((getline row < header) > 0) {
          if (row ~ /^##contig=<ID=/) {
            id = row; sub(/^##contig=<ID=/, "", id); sub(/[,>].*$/, "", id)
            rank[id] = ++contigs
          }
        }
      }
      { print rank[$1], $2, $0 }' |
    sort -s -t$'\t' -k1,1n -k2,2n | cut -f3-
} > "$out/regions_joined.vcf"
compare "regions: whole BED vs one run per line, joined" \
  "$out/regions_whole.vcf" "$out/regions_joined.vcf" vcf

echo
if [ "$failures" -eq 0 ]; then
  echo "every invariance held"
else
  echo "$failures invariance(s) broken"
  exit 1
fi
