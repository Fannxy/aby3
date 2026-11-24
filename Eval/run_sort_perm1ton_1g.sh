#!/usr/bin/env bash
set -euo pipefail

root=/root/plantest/include/external-lib/aby3
binary="$root/out/build/linux/frontend/frontend"
logdir="$root/Eval/sort_perm1ton_1g_20261012"
mkdir -p "$logdir"

date -Is >"$logdir/environment.txt"
sha256sum "$binary" >>"$logdir/environment.txt"
for host in h1 h2 h3; do
  echo "=== $host ===" >>"$logdir/environment.txt"
  ssh -o BatchMode=yes "$host" "tc class show dev ${host}-eth0; tc qdisc show dev ${host}-eth0" >>"$logdir/environment.txt"
done

if (( $# == 0 )); then
  set -- 1000 10000 100000 1000000
fi

for n in "$@"; do
  [[ "$n" =~ ^[1-9][0-9]*$ ]] || { echo "Invalid size: $n" >&2; exit 2; }
  : >"$root/debug.txt"
  echo "Starting n=$n $(date -Is)"
  pids=()
  for rank in 0 1 2; do
    host="h$((rank+1))"
    ssh -o BatchMode=yes -o ServerAliveInterval=15 -o ServerAliveCountMax=8 \
      "$host" "cd $root; timeout 3600 $binary -prog -1 -role $rank -SortTime -size $n -m 1 -perm1ton" \
      >"$logdir/sort_${n}_${host}.log" 2>&1 &
    pids+=("$!")
  done
  failed=0
  for rank in 0 1 2; do
    status=0
    wait "${pids[$rank]}" || status=$?
    host="h$((rank+1))"
    echo "$host exit=$status"
    (( status == 0 )) || failed=1
  done
  cp "$root/debug.txt" "$logdir/sort_${n}_summary.log"
  if (( failed )) || ! grep -q 'Sort Time Test SUCCESS' "$logdir/sort_${n}_summary.log" || \
     ! grep -q 'input = shuffled 1..n' "$logdir/sort_${n}_summary.log" || \
     ! grep -q 'total sort time:' "$logdir/sort_${n}_summary.log"; then
    echo "Sort failed or did not use the requested input; inspect $logdir/sort_${n}_*.log" >&2
    tail -n 30 "$logdir/sort_${n}_summary.log" >&2
    exit 1
  fi
  grep -E 'Sort Time Test \(size|genPerm time:|applyPerm time:|total sort time:' "$logdir/sort_${n}_summary.log"
done
