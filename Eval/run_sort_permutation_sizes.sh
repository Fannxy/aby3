#!/usr/bin/env bash
set +e
ROOT=/root/plantest/include/external-lib/aby3
cd "$ROOT" || exit 2
LOGDIR="$ROOT/Eval/sort_permutation_results"
mkdir -p "$LOGDIR"
OVERALL=0
for N in 1000 10000 100000 1000000; do
  LOG="$ROOT/Eval/sort_permutation_results/sort_$N.log"
  rm -f debug.txt
  {
    echo "START_UTC=$(date -u +%Y-%m-%dT%H:%M:%SZ)"
    echo "SIZE=$N INPUT=random_permutation_of_[0,N)"
  } > "$LOG"
  ./Eval/dis_exec.sh " -SortTime -size $N" >> "$LOG" 2>&1
  RC=$?
  if [ -f debug.txt ]; then
    cat debug.txt >> "$LOG"
    rm -f debug.txt
  fi
  echo "DIS_EXEC_EXIT=$RC" >> "$LOG"
  echo "END_UTC=$(date -u +%Y-%m-%dT%H:%M:%SZ)" >> "$LOG"
  if [ "$RC" -ne 0 ] || ! grep -q "Sort Time Test (size = $N)" "$LOG"; then
    echo "RESULT=FAILED" >> "$LOG"
    OVERALL=1
  else
    echo "RESULT=OK" >> "$LOG"
  fi
done
exit "$OVERALL"