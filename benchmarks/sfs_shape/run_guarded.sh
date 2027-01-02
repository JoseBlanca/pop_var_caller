#!/bin/bash
# Run one command with one thread and a memory guard: the command is stopped if the resident memory
# of its process tree passes LIMIT_GB (default 2). Prints the peak.
# usage: run_guarded.sh <label> <command...>
set -u
label=$1; shift; LIMIT_GB=${LIMIT_GB:-2}
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
"$@" &
top=$!
peak=0
tree_rss() {  # resident kB of $1 and all its descendants
  local p=$1 sum kids
  sum=$(ps -o rss= -p "$p" 2>/dev/null | tr -d ' '); sum=${sum:-0}
  for kids in $(pgrep -P "$p"); do sum=$((sum + $(tree_rss "$kids"))); done
  echo "$sum"
}
while kill -0 $top 2>/dev/null; do
  rss=$(tree_rss $top)
  [ "$rss" -gt "$peak" ] && peak=$rss
  if [ "$rss" -gt $((LIMIT_GB * 1024 * 1024)) ]; then
    pkill -P $top; kill $top; echo "$label stopped: resident ${rss} kB over ${LIMIT_GB} GB"; fi
  sleep 0.5
done
wait $top; rc=$?
echo "$label exit=$rc peak_resident_GB=$(awk -v k="$peak" 'BEGIN{printf "%.2f", k/1048576}')"
