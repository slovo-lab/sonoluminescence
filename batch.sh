#!/bin/bash
# usage: batch.sh "[VAR=val ...] name T N flags" ... ; all in parallel for one budget slice (BUDGET s)
cd "$(dirname "$0")"
for spec in "$@"; do
  ( envs=(); args=()
    for w in $spec; do if [[ $w == *=* ]]; then envs+=("$w"); else args+=("$w"); fi; done
    env "${envs[@]}" python3 job.py "${args[@]}" ${BUDGET:-150} 2>/dev/null | tail -1 | cut -c1-70 ) &
done
wait
