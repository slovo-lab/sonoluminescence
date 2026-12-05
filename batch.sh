#!/bin/bash
# usage: batch.sh "name T N flags" ... ; runs all in parallel for one budget slice
cd "$(dirname "$0")"
for spec in "$@"; do
  set -- $spec
  python3 job.py $1 $2 $3 $4 ${BUDGET:-160} 2>/dev/null | tail -1 &
done
wait
