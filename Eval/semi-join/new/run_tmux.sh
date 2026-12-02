#!/usr/bin/env bash
set -euo pipefail
work=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
session=${1:-feddb-semi-join-augment-20261202}
prepared=$(realpath "${2:-$work/prepared_augment_20261202}")
out="$work/results"
log="$out.launcher.log"
python_bin=$(python3 -c 'import sys; print(sys.executable)')
if [[ -e "$out" || -e "$log" ]]; then
    echo 'Results or launcher log already exist; refusing to repeat measurements.' >&2
    exit 2
fi
if tmux has-session -t "=$session" 2>/dev/null; then
    echo 'Requested tmux session already exists.' >&2
    exit 2
fi
"$python_bin" "$prepared/snapshot/run.py" run --prepared "$prepared"
printf -v command '%q ' "$python_bin" -u "$prepared/snapshot/run.py" run --prepared "$prepared" --outdir "$out" --execute
printf -v logfile '%q' "$log"
command="exec $command > $logfile 2>&1"
tmux new-session -d -s "$session" bash -c "$command"
echo "Started $session; log: $log; table: $out/results.md"
