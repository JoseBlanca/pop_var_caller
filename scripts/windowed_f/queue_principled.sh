#!/bin/bash
# The windowed-inbreeding measurements of report §12 repeated on `principled` (branch
# windowed-priors). Every input is walked into psps and fitted with this build, then called:
#   base       no segments: principled's calling
#   az         PVC_AUTOZYGOSITY=estimate-and-call, each sample against the cohort's frequency
#   az_groups  the same, each sample against its own genetic groups' frequency
#              (PVC_AUTOZYGOSITY_FREQUENCIES=groups); skipped where the fit found one group
#   truth      (simulation only) the true segments
# Tomato is also run with each read group's contamination fitted (`<case>_contam`, one
# sequencing batch a cohort). A sample the decision would stop is called not inbred so the rest of
# the cohort can be called (PVC_AUTOZYGOSITY_UNTRUSTWORTHY=not_inbred); its switches and decided
# share stay in the [autozygosity] row.
#
# Inputs, all read-only: tomato1 full depth from benchmarks/tomato1/crams; tomato1 at about 3x from
# the error-model worktree's thinned BAMs (tmp/in/x3, the same 63 accessions §4 used); tomato2
# from benchmarks/tomato2/bams; HG002 chr20 at 10x and 30x from the error-model worktree's
# tmp/in/hg{10,30}.bam; the simulation's BAMs and truth from the windowed-f worktree's tmp/sim.
# Catalogs: the code-quality oracle's, built by this build; the simulation's built here.
#
# usage: queue_principled.sh [step ...]
#   steps: t1x3 t1f score_t1 t2 hg sim   (default: all, in that order)
# One run at a time, $THREADS (default 6) threads.
set -uo pipefail
W=/Users/jose/devel/pop_var_caller-windowed-priors
S=$W/scripts/windowed_f
LS=$W/scripts/local_inbreeding
B=${B:-$W/tmp/bin/pvc_wp_369f69a6}
M=${M:-$W/tmp/measure}
TH=${THREADS:-6}
MAIN=/Users/jose/devel/pop_var_caller
TREF=$MAIN/tmp/code_quality_oracle/in/tomato/S_lycopersicum_chromosomes.4.00.fa
TCAT=$W/tmp/cq_identity/run/catalog/S_lycopersicum_chromosomes.4.00.repeats.parquet
HREF=$HOME/genomes/h_sapiens/gca_grch38/GCA_000001405.15_GRCh38_no_alt_plus_hs38d1_analysis_set.fna
HCAT=$W/tmp/cq_identity/run/catalog/GCA_000001405.15_GRCh38_no_alt_plus_hs38d1_analysis_set.fna.repeats.parquet
EM=/Users/jose/devel/pop_var_caller-error-model/tmp/in
SIM=/Users/jose/devel/pop_var_caller-windowed-f/tmp/sim
export PVC_AUTOZYGOSITY_UNTRUSTWORTHY=not_inbred

say() { echo "$(date +%T) $*"; }

inputs() { # case -> REF CAT PD (psp directory)
  case $1 in
    t1x3|t1x3_contam) REF=$TREF; CAT=$TCAT; PD=$M/psps/t1x3 ;;
    t1f|t1f_contam) REF=$TREF; CAT=$TCAT; PD=$M/psps/t1f ;;
    t2|t2_contam) REF=$TREF; CAT=$TCAT; PD=$M/psps/t2 ;;
    hg10|hg30) REF=$HREF; CAT=$HCAT; PD=$M/psps/$1 ;;
    sim_*) IFS=_ read -r _ cohort depth <<< "$1"; REF=$SIM/reference.fa; CAT=$M/sim_catalog.repeats.parquet
      PD=$M/psps/sim_${cohort}_$depth ;;
    *) echo "unknown case $1"; exit 2 ;;
  esac
}
psps() { # directory dir regions alignment...
  local O=$1 regions=$2; shift 2
  mkdir -p $O
  [ -e $O/.done ] && return
  local a=(); for f in "$@"; do a+=(--alignment $f); done
  local r=(); [ -n "$regions" ] && r=(--regions $regions)
  RAYON_NUM_THREADS=$TH /usr/bin/time -l $B generate-psps --reference $REF --catalog $CAT "${a[@]}" \
    ${r[@]+"${r[@]}"} --output-dir $O --force --quiet 2> $O.time && touch $O/.done
  say "psps -> $O ($(ls $O/*.psp | wc -l | tr -d ' ') files)"
}
fit() { # case outdir [extra estimate-parameters args]
  local c=$1 O=$2; shift 2; inputs $c; mkdir -p $O
  [ -s $O/params.toml ] && return
  local a=(); for p in $PD/*.psp; do a+=(--psp $p); done
  /usr/bin/time -l $B estimate-parameters --reference $REF --catalog $CAT "${a[@]}" --threads $TH "$@" \
    --output $O/params.toml --log $O/params.log --force --quiet 2> $O/params.time
  say "fit $c -> $O"
}
groups_of() { # params.toml -> the number of genetic groups the fit found (1 where none)
  awk '/^\[population_structure\]/ { s = 1; next } /^\[/ { s = 0 } s && /^groups = / { print $3; f = 1 }
       END { if (!f) print 1 }' $1
}
call() { # case casedir arm   (arm: base | az | az_groups | f0 | truth)
  local c=$1 C=$2 arm=$3; inputs $c; local O=$C/$arm; mkdir -p $O
  [ -s $O/calls.vcf.gz ] && return
  awk '/^\[/ { skip = ($0 == "[autozygosity]") } !skip' $C/params.toml > $O/params.toml
  local a=(); for p in $PD/*.psp; do a+=(--psp $p); done
  local mode= frequencies=
  case $arm in
    az) mode=estimate-and-call ;;
    az_groups) mode=estimate-and-call; frequencies=groups ;;
    f0) uv run --no-project python $LS/set_inbreeding.py $C/params.toml $O/params.toml '*=0' ;;
    truth) mode=use
      cp $C/az/params.toml $O/params.toml
      cp $C/truth_segments.tsv $O/params.toml.autozygosity_segments.tsv ;;
  esac
  env ${mode:+PVC_AUTOZYGOSITY=$mode} ${frequencies:+PVC_AUTOZYGOSITY_FREQUENCIES=$frequencies} \
    PVC_AUTOZYGOSITY_KEEP_EMISSIONS=0 /usr/bin/time -l $B call-from-psps \
    --reference $REF --catalog $CAT "${a[@]}" --parameters $O/params.toml --threads $TH --hidden-dup-tag \
    --output $O/calls.vcf.gz --log $O/pvc.log --tmp-dir $O --force --quiet 2> $O/time.txt
  say "call $c $arm -> $O ($(grep -h '^autozygosity: samples by outcome' $O/time.txt 2>/dev/null))"
}
arms() { # case casedir: base, az, and az_groups where the fit split the cohort
  local c=$1 C=$2
  call $c $C base; call $c $C az
  if [ "$(groups_of $C/params.toml)" -gt 1 ]; then call $c $C az_groups
  else say "$c: one genetic group, az_groups skipped"; fi
}
one_study() { for p in $1/*.psp; do printf "%s\tone_study\n" "$(basename $p .psp)"; done; }
with_contamination() { # case: the contamination-fitted fit and its arms
  local c=$1; inputs $c; local C=$M/${c}_contam; mkdir -p $C
  one_study $PD > $C/batches.tsv
  fit ${c}_contam $C --sequencing-batches $C/batches.tsv
  arms ${c}_contam $C
}

step_t1x3() {
  inputs t1x3; psps $PD $MAIN/benchmarks/tomato1/regions.bed $EM/x3/*.p1.bam
  fit t1x3 $M/t1x3; arms t1x3 $M/t1x3
  with_contamination t1x3
}
step_t1f() {
  inputs t1f; psps $PD $MAIN/benchmarks/tomato1/regions.bed $MAIN/benchmarks/tomato1/crams/*.cram
  fit t1f $M/t1f; arms t1f $M/t1f; call t1f $M/t1f f0
  with_contamination t1f
}
step_score_t1() {
  # tomato1 about 3x scored against full depth: truth where the full-depth runs at the fitted
  # coefficients and at 0 agree at GQ >= 20 (report §4.1)
  for c in t1x3 t1x3_contam; do
    for arm in az az_groups; do
      local O=$M/$c
      [ -s $O/$arm/calls.vcf.gz ] || continue
      [ -s $O/score_$arm.tsv ] || uv run $LS/score_all.py $M/t1f/base/calls.vcf.gz \
        $M/t1f/f0/calls.vcf.gz $O/base/calls.vcf.gz $O/$arm/calls.vcf.gz $O/score_$arm.tsv
      say "scored $c $arm"
    done
  done
}
step_t2() {
  inputs t2; psps $PD $MAIN/benchmarks/tomato2/regions_n160_200kb.bed $MAIN/benchmarks/tomato2/bams/*.cram
  fit t2 $M/t2; arms t2 $M/t2
  with_contamination t2
}
step_hg() {
  for c in hg10 hg30; do
    inputs $c; psps $PD $EM/chr20.bed $EM/$c.bam
    fit $c $M/$c; call $c $M/$c base; call $c $M/$c az
  done
}
step_sim() {
  if [ ! -s $M/sim_catalog.repeats.parquet ]; then
    $B repeat-catalog --reference $SIM/reference.fa --output $M/sim_catalog.repeats.parquet \
      --threads $TH --force --quiet --log $M/sim_catalog.log
    say "sim catalog"
  fi
  for d in 3x 10x 30x; do
    REF=$SIM/reference.fa; CAT=$M/sim_catalog.repeats.parquet
    O=$M/psps/sim_all_$d
    psps $O "" $SIM/bam/*.$d.bam
    for cohort in c10 c50; do
      P=$M/psps/sim_${cohort}_$d; mkdir -p $P
      for f in $SIM/runs/$cohort/$d/psps/*.psp; do ln -sf $O/$(basename $f) $P/$(basename $f); done
    done
  done
  for cohort in c10 c50; do for d in 3x 10x 30x; do
    c=sim_${cohort}_$d; C=$M/$c
    fit $c $C; arms $c $C
    if [ ! -s $C/truth_segments.tsv ]; then
      uv run --no-project python $S/true_segments.py $SIM/truth_segments.tsv \
        $C/az/params.toml.autozygosity_segments.tsv > $C/truth_segments.tsv
    fi
    call $c $C truth
    members=$(ls $M/psps/$c | sed 's/\.psp$//' | paste -sd, -)
    for arm in base az az_groups truth; do
      [ -s $C/$arm/calls.vcf.gz ] || continue
      [ -s $C/$arm/score.genotypes.tsv ] && continue
      uv run --no-project python $S/score_sim.py $SIM $C/$arm/calls.vcf.gz $members $C/$arm/score \
        --parameters $C/params.toml \
        $( case $arm in (az|az_groups) echo --segments $C/$arm/params.toml.autozygosity_segments.tsv ;; esac )
    done
  done; done
}

steps=("$@"); [ ${#steps[@]} -eq 0 ] && steps=(t1x3 t1f score_t1 t2 hg sim)
for s in "${steps[@]}"; do say "step $s"; step_$s; done
say "queue_principled done: ${steps[*]}"
