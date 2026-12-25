#!/bin/bash
# run_arm.sh <part: A|B|C> <build: main|principled> <depth: full|10x|3x>
# One build's default sequence on one depth level and one part of the chromosome: generate-psps
# (one command an accession, all its runs), estimate-parameters, call-from-psps with the fitted
# parameters. The psp files are the build's own. Each step's exit status and seconds go to
# $W/steps.tsv.
set -u
. "$(dirname "$0")/config.sh"
part=$1; build=$2; depth=$3
export B=$W/bin/pvc_$build
export D=$W/runs/$part/$build.$depth; mkdir -p $D/psps
export BED=$IN/regions.$part.bed LEVEL=$IN/$depth TREF TCAT
step() { # step <name> <command...>
  local name=$1; shift
  wait_for_load
  local t0=$(date +%s)
  "$@"; local rc=$?
  printf '%s\t%s\t%s\t%s\t%ss\t%s\n' "$part" "$build.$depth" "$name" "$rc" "$(( $(date +%s) - t0 ))" "$(date +%FT%T)" >> $W/steps.tsv
  return $rc
}
gen_one() {
  s=$1
  [ -f $D/psps/$s.psp ] && [ -f $D/psps/$s.ok ] && return 0
  a=""; for f in $LEVEL/$s/*.cram; do a="$a --alignment $f"; done
  $B generate-psps --reference $TREF --catalog $TCAT $a --regions $BED --output-dir $D/psps --force > $D/psps/$s.log 2>&1 && touch $D/psps/$s.ok
}
export -f gen_one
gen() {
  # one generate-psps uses about 1.3 cores on CRAM input, so 6 at a time keep to 8 threads
  xargs -P $GEN_JOBS -I{} bash -c 'gen_one {} || echo FAILED {}' < $IN/samples.txt > $D/gen.failed
  [ ! -s $D/gen.failed ] && [ "$(ls $D/psps/*.ok | wc -l)" = 63 ]
}
if [ ! -f $D/calls.vcf.gz ]; then
  step generate-psps gen || exit 1
  [ -f $D/fit.toml ] || step estimate-parameters $B estimate-parameters --reference $TREF --catalog $TCAT --psp $D/psps --threads $THREADS --output $D/fit.toml --log $D/fit.log --force > $D/fit.stdout 2> $D/fit.stderr || exit 1
  step call-from-psps $B call-from-psps --reference $TREF --catalog $TCAT --psp $D/psps --parameters $D/fit.toml --threads $THREADS --output $D/calls.partial.vcf.gz --log $D/call.log --force > $D/call.stdout 2> $D/call.stderr || exit 1
  mv $D/calls.partial.vcf.gz $D/calls.vcf.gz
fi
echo "$part $build.$depth done: $(zcat $D/calls.vcf.gz | grep -vc '^#') records"
