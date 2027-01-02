#!/bin/bash
# full_depth_hets.sh <build>: does a build keep each tomato accession's heterozygotes at full depth?
# Runs $W/bin/pvc_<build> on part A (63 accessions, chromosome 1, 0-30 Mb) with its default
# sequence, then prints, for each accession, the confident (GQ >= 30) heterozygous and homozygous
# SNP genotypes of the first 6 Mb beside main's stored ones, and the largest fitted misplaced
# share. An accession is marked LOST when main has 50 heterozygotes or more and the build has
# under half of them. Written to $W/runs/A/<build>.full/hets.tsv; exits with 1 if any is LOST.
# On 2026-12-25 this would have marked the accessions whose heterozygotes were read as misplaced
# reads (doc/devel/reports/misplaced_reads_and_heterozygotes_2026-12-25.md).
set -eu -o pipefail
S=$(cd "$(dirname "$0")" && pwd)
. "$S/config.sh"
build=$1; D=$W/runs/A/$build.full
"$S/run_arm.sh" A "$build" full
"$S/alleles.sh" A
for f in "$D"/psps/*.psp; do [ -f "$f" ] && rm "$f"; done   # about 30 GB, made by run_arm.sh
cd "$W"
paste <(python3 "$S/persample.py" main.full) <(python3 "$S/persample.py" "$build.full") \
  | awk -F'\t' 'BEGIN{OFS="\t"; print "accession","het_main","het_build","hom_main","hom_build","verdict"}
      $1!=$5{print "accessions do not match" > "/dev/stderr"; exit 2}
      {v=($2>=50 && $6*2<$2)?"LOST":"ok"; if(v=="LOST")n++; print $1,$2,$6,$3,$7,v}
      END{if(n)exit 1}' > "$D/hets.tsv" && rc=0 || rc=$?
grep -c LOST "$D/hets.tsv" | sed 's/^/accessions LOST: /' || true
grep -oE "^floor = [0-9.e-]+| floor = [0-9.e-]+" "$D/fit.toml" \
  | awk '{n++; if($NF>m)m=$NF} END{print "read-group rows with a misplaced share:",n+0,"largest:",m+0}'
exit $rc
