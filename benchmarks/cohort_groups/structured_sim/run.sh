#!/bin/bash
# The population-structure simulation, end to end. See simulate.py for the cohort.
#
#   run.sh <work dir> <pvc binary> <stage> [args]
#
# stages, in order:
#   plan <F_ST>                  the cohort and its truth (reference stretch at <work>/sim/reference.fa)
#   reads                        30x reads per sample, mapped with minimap2
#   ladder                       10x and 3x by thinning
#   catalog                      repeat catalog
#   psps <depth>                 one psp per sample
#   fit <depth> <cohort> <arm>   estimate-parameters on a cohort (all | ten | one:<sample>), every
#                                sample in one sequencing batch. arm: off | on (PVC_POP_STRUCTURE),
#                                and offc | onc the same with PVC_CONTAMINANT_INBREEDING=batch
#   call <depth> <cohort> <arm>  call-from-psps with that arm's parameters
# Every pvc run uses at most 4 threads; generate-psps and the read simulation run JOBS samples at a
# time (default 4), one thread each. Copied from branch `pop-structure` (benchmarks/pop_structure_sim);
# step 4 of `cohort_groups_prior.md` runs it with arms `main` and `groups`, each its own pvc binary.
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
W=$1; PVC=$2; stage=$3
SIM=$W/sim; REF=$SIM/reference.fa; CAT=$W/catalog/reference.repeats.parquet
SEED=${SEED:-7}; COVERAGE=30
# Time and peak memory where the system has a time command that reports them (macOS `-l`, GNU `-v`);
# nothing on a machine without one.
TIMED=(); if [ -x /usr/bin/time ]; then
  if /usr/bin/time -l true 2>/dev/null; then TIMED=(/usr/bin/time -l); else TIMED=(/usr/bin/time -v); fi
fi
SIMPY=${SIMPY:-$here/simulate.py}
py() { uv run --quiet --with numpy python "$SIMPY" "$@"; }
samples() { py samples; }
# The ten-sample cohort: four inbred lines, three outbred, one admixed, two contaminated, from all
# three groups.
TEN=${TEN:-"inbA01 inbA02 inbB01 inbC01 outA01 outB01 outC01 admAB1 conA1 conB2"}
members() {
  case $1 in
    all) samples ;;
    ten) echo $TEN ;;
    one:*) echo ${1#one:} ;;
    sub:*) cat "$W/cohorts/${1#sub:}.txt" ;;
  esac
}

case $stage in
  plan)
    fst=$4; mkdir -p "$SIM"
    [ -s "$REF" ] || { echo "put the reference stretch at $REF first"; exit 1; }
    samtools faidx "$REF"
    py plan "$REF" "$SIM" $SEED $fst
    bgzip -f "$SIM/truth.vcf" && tabix -f -p vcf "$SIM/truth.vcf.gz"
    awk '{print $1"\t0\t"$2}' "$REF.fai" > "$SIM/regions.bed" ;;
  reads)
    mkdir -p "$W/fastq" "$W/bam/30x" "$W/logs"
    one() {
      s=$1
      [ -s "$W/bam/30x/$s.bam.bai" ] && return 0
      py reads "$SIM" "$s" $COVERAGE "$W/fastq/${s}_R1.fq.gz" "$W/fastq/${s}_R2.fq.gz"
      minimap2 -ax sr -t 1 -R "@RG\tID:$s\tSM:$s\tLB:$s\tPL:ILLUMINA" "$REF" \
        "$W/fastq/${s}_R1.fq.gz" "$W/fastq/${s}_R2.fq.gz" 2> "$W/logs/map.$s.log" \
        | samtools sort -@ 1 -o "$W/bam/30x/$s.bam" - 2>> "$W/logs/map.$s.log"
      samtools index "$W/bam/30x/$s.bam"
      rm -f "$W/fastq/${s}_R1.fq.gz" "$W/fastq/${s}_R2.fq.gz"
      echo "reads $s"
    }
    export -f one py; export W SIM COVERAGE REF here SIMPY
    samples | tr ' ' '\n' | xargs -P "${JOBS:-4}" -I{} bash -c 'one {}' ;;
  ladder)
    for d in 10 3; do
      mkdir -p "$W/bam/${d}x"
      for s in $(samples); do
        out=$W/bam/${d}x/$s.bam
        [ -s "$out.bai" ] && continue
        frac=$(awk -v d=$d -v c=$COVERAGE 'BEGIN{printf "%.4f", d/c}' | sed 's/^0//')
        samtools view -b -s 42$frac -o "$out" "$W/bam/30x/$s.bam" && samtools index "$out"
      done
    done ;;
  catalog)
    mkdir -p "$W/catalog"
    "$PVC" repeat-catalog --reference "$REF" --output "$CAT" --log "$W/catalog/catalog.log" --force ;;
  psps)
    depth=$4; D=$W/runs/$depth; mkdir -p "$D/psps" "$D/logs"
    psp_one() {
      s=$1
      [ -s "$D/psps/$s.psp" ] || RAYON_NUM_THREADS=1 "$PVC" generate-psps --reference "$REF" \
        --catalog "$CAT" --alignment "$W/bam/$depth/$s.bam" --regions "$W/sim/regions.bed" \
        --output-dir "$D/psps" --force --quiet 2> "$D/logs/psp.$s.log"
    }
    export -f psp_one; export PVC REF CAT D W depth SIMPY
    samples | tr ' ' '\n' | xargs -P "${JOBS:-4}" -I{} bash -c 'psp_one {}' ;;
  fit)
    depth=$4; cohort=$5; arm=$6; D=$W/runs/$depth/$cohort; mkdir -p "$D"
    # One batch file an arm: arms of one cohort may run at the same time.
    bt=$D/batches_$arm.tsv; args=(); : > "$bt"
    for s in $(members $cohort); do
      args+=(--psp "$W/runs/$depth/psps/$s.psp"); printf '%s\tall\n' $s >> "$bt"
    done
    batch=(); [ $(members $cohort | wc -w) -gt 1 ] && batch=(--sequencing-batches "$bt")
    # The joint fit is the same in every arm; a later arm starts from the off arm's answer, which
    # reaches the same fit (to its stopping rule) in a few passes.
    [ $arm != off ] && [ -s "$D/params_off.toml" ] && batch+=(--start-from "$D/params_off.toml")
    structure=off; [[ $arm == on* ]] && structure=on
    contaminant=none; [[ $arm == *c ]] && contaminant=batch
    PVC_POP_STRUCTURE=$structure PVC_CONTAMINANT_INBREEDING=$contaminant ${TIMED[@]+"${TIMED[@]}"} "$PVC" estimate-parameters --reference "$REF" \
      --catalog "$CAT" "${args[@]}" ${batch[@]+"${batch[@]}"} --threads 4 --output "$D/params_$arm.toml" \
      --log "$D/fit_$arm.log" --force --quiet 2> "$D/fit_$arm.time" ;;
  call)
    depth=$4; cohort=$5; arm=$6; D=$W/runs/$depth/$cohort; args=()
    for s in $(members $cohort); do args+=(--psp "$W/runs/$depth/psps/$s.psp"); done
    ${TIMED[@]+"${TIMED[@]}"} "$PVC" call-from-psps --reference "$REF" --catalog "$CAT" "${args[@]}" \
      --parameters "$D/params_$arm.toml" --threads 4 --output "$D/calls_$arm.vcf.gz" \
      --log "$D/call_$arm.log" --force --quiet 2> "$D/call_$arm.time" ;;
  *) echo "unknown stage $stage"; exit 1 ;;
esac
