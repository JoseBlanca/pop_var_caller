#!/bin/bash
# Run the lines of a queue file one after another, each under the memory guard (LIMIT_GB, default 2)
# and one thread; a line whose label has a .done marker is skipped. Stops at the first failure.
# Queue line: <label> <command...>   (run from this directory)
# usage: run_queue.sh <queue file> <marker dir>
set -u
Q=$(cd "$(dirname "$1")" && pwd)/$(basename "$1"); M=$(cd "$2" && pwd)
cd "$(dirname "$0")"
while read -r label cmd; do
  [ -z "$label" ] && continue
  [ -e "$M/$label.done" ] && continue
  eval "./run_guarded.sh $label $cmd" > "$M/$label.log" 2>&1
  tail -1 "$M/$label.log"
  grep -q "exit=0" "$M/$label.log" && touch "$M/$label.done" || { echo "failed: $label"; exit 1; }
done < "$Q"
echo all done
