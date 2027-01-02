#!/bin/bash
# Reads for every simulated sample at 30x, mapped with minimap2, downsampled to 10x and 3x.
# usage: sim_reads.sh <sim dir>
set -euo pipefail
D=$(cd "$1" && pwd)
SIM=$(cd "$(dirname "$0")" && pwd)/autozygosity_sim.py
mkdir -p $D/bam $D/fq $D/logs
one() {
  s=$1
  [ -s $D/bam/$s.3x.bam.bai ] && return 0
  uv run --with numpy python $SIM reads $D $s 30 $D/fq/${s}_1.fq.gz $D/fq/${s}_2.fq.gz
  minimap2 -ax sr -t 2 -R "@RG\tID:$s\tSM:$s\tLB:$s\tPL:ILLUMINA" $D/reference.fa \
    $D/fq/${s}_1.fq.gz $D/fq/${s}_2.fq.gz 2>/dev/null | samtools sort -@ 1 -o $D/bam/$s.30x.bam - 2>/dev/null
  samtools index $D/bam/$s.30x.bam
  rm -f $D/fq/${s}_1.fq.gz $D/fq/${s}_2.fq.gz
  samtools view -b -s 7.3333 $D/bam/$s.30x.bam -o $D/bam/$s.10x.bam && samtools index $D/bam/$s.10x.bam
  samtools view -b -s 7.1 $D/bam/$s.30x.bam -o $D/bam/$s.3x.bam && samtools index $D/bam/$s.3x.bam
  echo "$s done"
}
export -f one; export D SIM
uv run --no-project python -c "import json;print('\n'.join(json.load(open('$D/plan.json'))['samples']))" \
  | xargs -P 2 -I{} bash -c 'one {}' > $D/logs/reads.log 2>&1
echo all done >> $D/logs/reads.log
