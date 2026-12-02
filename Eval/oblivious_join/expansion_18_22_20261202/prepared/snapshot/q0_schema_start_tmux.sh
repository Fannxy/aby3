#!/usr/bin/env bash
# Run only after the prepared plan has been reviewed. This file is not auto-run.
set -euo pipefail
if [[ $# -ne 3 ]]; then
    echo "Usage: $0 SESSION PREPARED_DIR NEW_RUN_DIR" >&2
    exit 2
fi
session=$1
prepared=$(realpath "$2")
run_dir=$(realpath -m "$3")
runner="$prepared/snapshot/q0_schema_run.py"
python_bin=$(python3 -c 'import sys; print(sys.executable)')
if [[ -e "$run_dir" || -e "$run_dir.launcher.log" ]]; then
    echo "Choose a fresh run directory and launcher log path" >&2
    exit 2
fi
"$python_bin" "$runner" run --prepared "$prepared"
if tmux has-session -t "=$session" 2>/dev/null; then
    echo "tmux session already exists: $session" >&2
    exit 2
fi
mkdir -p "$(dirname "$run_dir")"
printf -v command '%q ' "$python_bin" "$runner" run --prepared "$prepared" --outdir "$run_dir" --execute
printf -v log_path '%q' "$run_dir.launcher.log"
command="exec $command > $log_path 2>&1"
tmux new-session -d -s "$session" bash -c "$command"
echo "Started $session; log: $run_dir.launcher.log"
