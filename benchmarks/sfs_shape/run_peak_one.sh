#!/bin/bash
# One cohort through peak.py, one thread, with a memory guard: the job is stopped if its resident
# memory passes LIMIT_GB. Records the peak resident memory in <out>.mem.
# usage: run_peak_one.sh <cohort> <window_bp>
set -u
c=$1; bp=$2; LIMIT_GB=${LIMIT_GB:-2}
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
W=/Users/jose/devel/pop_var_caller-windowed-f-en2/tmp/m
O=../../tmp/counts
uv run --no-project --with numpy --with scipy python peak.py $O/$c.npz $O/$c.eval.json $W/$c/params.toml $bp $O/$c.peak4.json > $O/$c.peak4.log 2>&1 &
launcher=$!
peak=0
while kill -0 $launcher 2>/dev/null; do
  pid=$(pgrep -f "peak.py $O/$c.npz" | while read p; do ps -o pid=,rss= -p $p; done | sort -k2 -n | tail -1 | awk '{print $1}')
  if [ -n "$pid" ]; then
    rss=$(ps -o rss= -p $pid 2>/dev/null | tr -d ' ')
    [ -n "$rss" ] && [ "$rss" -gt "$peak" ] && peak=$rss
    if [ -n "$rss" ] && [ "$rss" -gt $((LIMIT_GB * 1024 * 1024)) ]; then
      kill $pid; echo "$c stopped: resident ${rss} kB over ${LIMIT_GB} GB"; fi
  fi
  sleep 0.5
done
wait $launcher; rc=$?
echo "peak resident kB: $peak" > $O/$c.peak4.mem
echo "$c exit=$rc peak_resident_GB=$(echo "scale=2; $peak/1048576" | bc)"
