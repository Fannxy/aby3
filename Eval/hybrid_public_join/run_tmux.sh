#!/usr/bin/env bash
set -euo pipefail

WORK="/root/pii_feddb/third_party/aby3/Eval/hybrid_public_join"
SESSION="${1:-hpj_eval_20261203}"
PREPARED="${2:-$WORK/prepared_20261203}"
OUTDIR="${3:-$WORK/results_20261203}"
PYTHON="/usr/bin/python3.12"

if tmux has-session -t "$SESSION" 2>/dev/null; then
  echo "tmux session '$SESSION' already exists. Attach with: tmux attach -t $SESSION" >&2
  exit 1
fi

LOG="$OUTDIR.tmux.log"
CMD=$(cat <<EOF
set -o pipefail
cd "$WORK"
echo "[tmux] started at \$(date -Iseconds)" | tee -a "$LOG"
"$PYTHON" "$PREPARED/snapshot/run.py" run \
  --prepared "$PREPARED" \
  --outdir "$OUTDIR" \
  --execute \
  --resume 2>&1 | tee -a "$LOG"
RC=\${PIPESTATUS[0]}
echo "[tmux] benchmark exit code: \$RC at \$(date -Iseconds)" | tee -a "$LOG"
if [ "\$RC" -eq 0 ]; then
  echo "[tmux] running fit_cost_models.py..." | tee -a "$LOG"
  "$PYTHON" "$WORK/fit_cost_models.py" --results "$OUTDIR" 2>&1 | tee -a "$LOG"
  FIT_RC=\${PIPESTATUS[0]}
  echo "[tmux] fit_cost_models exit code: \$FIT_RC at \$(date -Iseconds)" | tee -a "$LOG"
fi
EOF
)

tmux new-session -d -s "$SESSION" "bash -lc $(printf '%q' "$CMD")"
echo "Started tmux session '$SESSION'"
echo "  prepared: $PREPARED"
echo "  outdir:   $OUTDIR"
echo "  log:      $LOG"
echo "  attach:   tmux attach -t $SESSION"
