#!/usr/bin/env bash
# **The two-alignments catalogue, scored for one pvc binary.**
#
#   benchmarks/two_alignments/run_catalogue.sh <pvc binary> [--only constructed,constructed_bwa,
#       constructed_stutter,stutter,hg002,prev,tomato,issue1]
#
# Runs every case of the catalogue (README.md in this directory) with the given pvc, in direct
# mode (call-from-alignments --defaults) and, where the dataset is small enough, psp mode
# (generate-psps, then call-from-psps --defaults), and scores each call set against the expected
# haplotypes. Prints one line per case that is not right, then totals per category and mode.
# Exit status 0 whatever the score; 2 if an input could not be built. A pvc run that fails (or is
# killed: generate-psps hung once on the 63 tomato CRAMs, see the report) is listed in failed.txt
# and in the summary, and its cases are not scored.
#
# Inputs it builds once into WORK (default <checkout>/tmp/two_alignments), then reuses:
#   constructed/<config>/   make_constructed.py, four configurations (seconds); likewise
#   constructed_bwa/, constructed_stutter/ (bwa mem must be on the PATH for the first)
#   stutter_pcr_50_15/      make_stutter_cohort.sh (about 15 minutes; needs the simulator,
#                           built with `cargo build --release --example ng_str_stutter_benchmark`,
#                           found beside the pvc binary or given as SIMULATOR=)
# and reads, never writes: the GIAB HG002 tandem-repeat BAMs and truth, and the 63 tomato CRAMs,
# from the main checkout's benchmarks/ (DATA=), references from ~/genomes (GENOMES=), and the
# issue-1 reporter's BAMs from <main checkout>/tmp/issue1/download (ISSUE1=).
#
# Settings: THREADS (default 4), WORK, DATA, GENOMES, ISSUE1, SIMULATOR.
set -euo pipefail

pvc=$(cd "$(dirname "${1:?usage: $0 <pvc binary> [--only list]}")" && pwd)/$(basename "$1")
shift
only=constructed,constructed_bwa,constructed_stutter,stutter,hg002,prev,tomato,issue1
if [[ "${1:-}" == "--only" ]]; then only=${2:?--only needs a list}; fi

here=$(cd "$(dirname "$0")" && pwd)
root=$(cd "$here/../.." && pwd)
common=$(git -C "$root" rev-parse --path-format=absolute --git-common-dir)
main_checkout=$(cd "$common/.." && pwd)
threads=${THREADS:-4}
work=${WORK:-$root/tmp/two_alignments}
data=${DATA:-$main_checkout/benchmarks}
genomes=${GENOMES:-$HOME/genomes}
issue1=${ISSUE1:-$main_checkout/tmp/issue1/download}
grch38=$genomes/h_sapiens/gca_grch38/GCA_000001405.15_GRCh38_no_alt_plus_hs38d1_analysis_set.fna
tomato_fa=$genomes/s_lycopersicum/4.00/S_lycopersicum_chromosomes.4.00.fa
py=(uv run --quiet --with pysam python)

stamp=$(date +%Y%m%d_%H%M%S)
results=$work/results/$stamp
mkdir -p "$results" "$work/pvc_tmp" "$work/catalogs"
echo "pvc: $pvc ($("$pvc" --version 2>/dev/null | head -1))" | tee "$results/pvc.txt"
echo "results: $results"

die() { echo "run_catalogue: $*" >&2; exit 2; }
# A pvc run that fails is recorded in failed.txt and its cases are left unscored; the rest go on.
failed() { echo "run_catalogue: $*" >&2; echo "$*" >> "$results/failed.txt"; return 1; }
want() { [[ ",$only," == *",$1,"* ]]; }

# regions_of <cases.tsv> <out.bed>: every window widened by 500 bases, merged, as pvc's --regions.
regions_of() {
  awk -F'\t' -v OFS='\t' 'NR > 1 { s = $4 - 500; if (s < 0) s = 0; print $3, s, $5 + 500 }' "$1" \
    | sort -k1,1 -k2,2n \
    | awk -F'\t' -v OFS='\t' '$1 == c && $2 <= e { if ($3 > e) e = $3; next }
        { if (c != "") print c, s, e; c = $1; s = $2; e = $3 } END { if (c != "") print c, s, e }' > "$2"
}

# call <name> <mode> <reference> <catalog> <regions.bed> <alignment files...>
# Writes $results/<name>.<mode>.vcf. The array `extra` holds further options for the walk
# (HG002 is called with --call-satellites, as the benchmark suite calls it).
extra=()
call() {
  local name=$1 mode=$2 ref=$3 cat=$4 bed=$5
  shift 5
  local args=() f
  for f in "$@"; do args+=(--alignment "$f"); done
  local out=$results/$name.$mode
  if [[ $mode == direct ]]; then
    "$pvc" call-from-alignments --reference "$ref" --catalog "$cat" "${args[@]}" --regions "$bed" \
      --defaults --threads "$threads" --output "$out.vcf" --log "$out.log" --force --quiet \
      --tmp-dir "$work/pvc_tmp" ${extra[@]+"${extra[@]}"} || { failed "$name $mode failed (log $out.log)"; return 1; }
  else
    rm -rf "$out.psps"
    "$pvc" generate-psps --reference "$ref" --catalog "$cat" "${args[@]}" --regions "$bed" \
      --output-dir "$out.psps" --force --quiet ${extra[@]+"${extra[@]}"} > "$out.generate.log" 2>&1 \
      || { failed "$name generate-psps failed (log $out.generate.log)"; return 1; }
    "$pvc" call-from-psps --reference "$ref" --catalog "$cat" --psp "$out.psps" --regions "$bed" \
      --defaults --threads "$threads" --output "$out.vcf" --log "$out.log" --force --quiet \
      --tmp-dir "$work/pvc_tmp" || { failed "$name $mode failed (log $out.log)"; return 1; }
    rm -rf "$out.psps"
  fi
}

# score <name> <mode> <cases.tsv> <expected.tsv> <reference>
score() {
  "${py[@]}" "$here/score.py" --cases "$3" --expected "$4" --ref "$5" \
    --vcf "$results/$1.$2.vcf" --mode "$2" --out "$results/$1.$2.score.tsv" \
    --details "$results/$1.$2.details.tsv"
}

# two_ways <name> <reference> <cases.tsv> <alignment files...>: the read-bases check over every
# case window (widened by 10 bases), so the coverage table can say whether the aligner wrote one
# haplotype more than one way in exactly the reads this run used.
two_ways() {
  local name=$1 ref=$2 cases=$3
  shift 3
  # The window the site was found in (scan_start, scan_end) where the case has one; otherwise
  # the case window widened by 10 bases. A window longer than the reads leaves no spanning read,
  # and the check then sees nothing.
  awk -F'\t' -v OFS='\t' 'NR == 1 { for (i = 1; i <= NF; i++) col[$i] = i; next }
      { if ("scan_start" in col) print $3, $col["scan_start"], $col["scan_end"], $1
        else print $3, $4 - 10, $5 + 10, $1 }' "$cases" > "$results/$name.windows.bed"
  "${py[@]}" "$here/find_sites.py" --ref "$ref" --windows "$results/$name.windows.bed" \
    --alignments "$@" --out "$results/$name.two_ways.tsv" --all 2> /dev/null
}

catalog_for() {  # catalog_for <reference> <name>: built by this pvc, once per run
  local c=$results/catalog.$2.parquet
  [[ -s $c ]] || "$pvc" repeat-catalog --reference "$1" --output "$c" --force > /dev/null 2>&1 \
    || die "repeat-catalog failed for $1"
  echo "$c"
}

# --- constructed -------------------------------------------------------------------------------
# Three sources from one set of shapes: `constructed` (minimap2), `constructed_bwa` (the same
# simulated reads aligned by bwa mem) and `constructed_stutter` (minimap2, plus reads from stutter
# products at the stuttering benchmark's `pcr` rates).
for kind in constructed constructed_bwa constructed_stutter; do
  want $kind || continue
  case $kind in
    constructed) flags=() ;;
    constructed_bwa) flags=(--aligner bwa) ;;
    constructed_stutter) flags=(--stutter pcr) ;;
  esac
  for cfg in s1_d3 s1_d100 s20_d3 s20_d100; do
    d=$work/$kind/$cfg
    n=${cfg#s}; n=${n%%_*}; depth=${cfg##*_d}
    if [[ ! -s $d/expected.tsv ]]; then
      echo "[build] $kind $cfg"
      mkdir -p "$work/$kind"
      "${py[@]}" "$here/make_constructed.py" --out "$d" --samples "$n" --depth "$depth" \
        --threads "$threads" --genomes "$genomes" ${flags[@]+"${flags[@]}"} > "$d.build.log" 2>&1 \
        || die "building $kind $cfg failed"
    fi
    cat=$(catalog_for "$d/reference.fa" "${kind}_$cfg")
    regions_of "$d/cases.tsv" "$results/${kind}_$cfg.bed"
    two_ways "${kind}_$cfg" "$d/reference.fa" "$d/cases.tsv" "$d"/bams/*.bam
    for mode in direct psp; do
      echo "[run]   $kind $cfg $mode"
      call "${kind}_$cfg" $mode "$d/reference.fa" "$cat" "$results/${kind}_$cfg.bed" "$d"/bams/*.bam \
        && score "${kind}_$cfg" $mode "$d/cases.tsv" "$d/expected.tsv" "$d/reference.fa"
    done
  done
done

# --- stuttering benchmark ----------------------------------------------------------------------
if want stutter; then
  s=$work/stutter_pcr_50_15
  if [[ ! -s $s/reference.fa.repeats.parquet ]]; then
    sim=${SIMULATOR:-$(dirname "$pvc")/examples/ng_str_stutter_benchmark}
    [[ -x $sim ]] || die "no simulator at $sim (SIMULATOR=)"
    echo "[build] stuttering cohort (about 15 minutes)"
    THREADS=$threads "$here/make_stutter_cohort.sh" "$s" "$sim" "$pvc" > "$s.build.log" 2>&1 \
      || die "building the stuttering cohort failed"
  fi
  cat=$(catalog_for "$s/reference.fa" stutter)
  regions_of "$here/catalogue/stutter_cases.tsv" "$results/stutter.bed"
  two_ways stutter "$s/reference.fa" "$here/catalogue/stutter_cases.tsv" "$s"/bams/*.bam
  for mode in direct psp; do
    echo "[run]   stutter $mode"
    call stutter $mode "$s/reference.fa" "$cat" "$results/stutter.bed" "$s"/bams/*.bam \
      && score stutter $mode "$here/catalogue/stutter_cases.tsv" "$here/catalogue/stutter_expected.tsv" "$s/reference.fa"
  done
fi

# --- HG002 -------------------------------------------------------------------------------------
if want hg002; then
  [[ -r $grch38 ]] || die "missing $grch38"
  cat=$(catalog_for "$grch38" grch38)
  extra=(--call-satellites)
  for depth in 5x 30x 300x; do
    bam=$data/ssr_hg002/bam/$depth/HG002_TR_v1.0.1_Tier_$depth.bam
    [[ -r $bam ]] || die "missing $bam"
    cases=$results/hg002_$depth.cases.tsv
    awk -F'\t' -v OFS='\t' -v d=$depth 'NR == 1 { print; next } { $1 = $1 "@" d; print }' \
      "$here/catalogue/hg002_cases.tsv" > "$cases"
    awk -F'\t' -v OFS='\t' -v d=$depth 'NR == 1 { print; next } { $1 = $1 "@" d; print }' \
      "$here/catalogue/hg002_expected.tsv" > "$results/hg002_$depth.expected.tsv"
    regions_of "$cases" "$results/hg002_$depth.bed"
    two_ways "hg002_$depth" "$grch38" "$cases" "$bam"
    modes=(direct)
    [[ $depth == 30x ]] && modes+=(psp)
    for mode in "${modes[@]}"; do
      echo "[run]   hg002 $depth $mode"
      call "hg002_$depth" $mode "$grch38" "$cat" "$results/hg002_$depth.bed" "$bam" \
        && score "hg002_$depth" $mode "$cases" "$results/hg002_$depth.expected.tsv" "$grch38"
    done
  done
  extra=()
fi

# --- previous STR-edge sites ------------------------------------------------------------------
# The HG002 sites the earlier STR-edge reviews name (catalogue/prev_sites.tsv), at 5x, 30x and
# 50x; the one outside the tandem-repeat regions (truth v421) from the human_genome_bottle CRAM,
# subsampled to 30x and 50x as the held-out check did (seed 42, mean depth 301.44 there).
if want prev; then
  [[ -r $grch38 ]] || die "missing $grch38"
  cat=$(catalog_for "$grch38" grch38)
  extra=(--call-satellites)
  for depth in 5x 30x 50x; do
    for src in tr v421; do
      [[ $src == v421 && $depth == 5x ]] && continue
      name=prev_${src}_$depth
      cases=$results/$name.cases.tsv
      awk -F'\t' -v OFS='\t' -v d=$depth -v t=$src 'NR == 1 { print; next }
          $6 == t { $1 = $1 "@" d; print }' "$here/catalogue/prev_cases.tsv" > "$cases"
      awk -F'\t' -v OFS='\t' -v d=$depth 'NR == 1 { print; next } { $1 = $1 "@" d; print }' \
        "$here/catalogue/prev_expected.tsv" > "$results/$name.expected.tsv"
      if [[ $src == tr ]]; then
        bam=$data/ssr_hg002/bam/$depth/HG002_TR_v1.0.1_Tier_$depth.bam
      else
        bam=$work/prev_heldout_$depth.bam
        if [[ ! -s $bam ]]; then
          frac=$(awk -v d=${depth%x} 'BEGIN { printf "%.4f", d / 301.44 }')
          regions=$(awk -F'\t' 'NR > 1 { printf "%s:%d-%d ", $3, $4 - 2000, $5 + 2000 }' "$cases")
          samtools view -b -s 42${frac#0} --reference "$grch38" \
            "$data/human_genome_bottle/crams/HG002_reads_selected_1000_rg.cram" $regions \
            | samtools sort -o "$bam" - && samtools index "$bam" || die "subsampling for $name failed"
        fi
      fi
      [[ -r $bam ]] || die "missing $bam"
      regions_of "$cases" "$results/$name.bed"
      echo "[run]   $name direct"
      call "$name" direct "$grch38" "$cat" "$results/$name.bed" "$bam" \
        && score "$name" direct "$cases" "$results/$name.expected.tsv" "$grch38"
    done
  done
  extra=()
fi

# --- tomato ------------------------------------------------------------------------------------
if want tomato; then
  [[ -r $tomato_fa ]] || die "missing $tomato_fa"
  cat=$(catalog_for "$tomato_fa" tomato)
  regions_of "$here/catalogue/tomato_cases.tsv" "$results/tomato63.bed"
  crams=("$data"/tomato1/crams/*.bench.cram)
  [[ ${#crams[@]} == 63 ]] || die "expected 63 tomato CRAMs under $data/tomato1/crams"
  two_ways tomato63 "$tomato_fa" "$here/catalogue/tomato_cases.tsv" "${crams[@]}"
  for mode in direct psp; do
    echo "[run]   tomato63 $mode"
    call tomato63 $mode "$tomato_fa" "$cat" "$results/tomato63.bed" "${crams[@]}" \
      && score tomato63 $mode "$here/catalogue/tomato_cases.tsv" "$here/catalogue/tomato_expected.tsv" "$tomato_fa"
  done
fi

# --- issue 1 (the reporter's simulated data; only their BAMs and FASTA are read) ---------------
if want issue1; then
  for c in case1_split_AC case2_homopolymer case3_written_twice; do
    d=$issue1/$c
    [[ -r $d/reference.fa ]] || die "missing $d"
    cat=$(catalog_for "$d/reference.fa" "issue1_$c")
    cases=$results/issue1_$c.cases.tsv
    awk -F'\t' -v c=$c 'NR == 1 || $7 == c' "$here/catalogue/issue1_cases.tsv" > "$cases"
    regions_of "$cases" "$results/issue1_$c.bed"
    two_ways "issue1_$c" "$d/reference.fa" "$cases" "$d"/bams/*.bam
    for mode in direct psp; do
      echo "[run]   issue1 $c $mode"
      call "issue1_$c" $mode "$d/reference.fa" "$cat" "$results/issue1_$c.bed" "$d"/bams/*.bam \
        && score "issue1_$c" $mode "$cases" "$here/catalogue/issue1_expected.tsv" "$d/reference.fa"
    done
  done
fi

"${py[@]}" "$here/summarise.py" "$results" | tee "$results/summary.txt"
"${py[@]}" "$here/coverage_table.py" "$results" > "$results/coverage_table.tsv"
echo "coverage table: $results/coverage_table.tsv"
