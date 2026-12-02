#!/usr/bin/env bash
set -euo pipefail
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ABY3_ROOT="$(cd "${SCRIPT_DIR}/../.." && pwd)"
PYTHON="${PYTHON:-/usr/bin/python3.12}"
BUILD_DIR="${BUILD_DIR:-${ABY3_ROOT}/out/build/linux}"
OUTDIR="${OUTDIR:-${SCRIPT_DIR}/oblivious_join_results}"
CASES="${CASES:-${SCRIPT_DIR}/oblivious_join_cases.csv}"
if [[ "${SKIP_BUILD:-0}" != 1 ]]; then
    cmake -S "${ABY3_ROOT}" -B "${BUILD_DIR}"
    cmake --build "${BUILD_DIR}" --target oblivious_join_bench -j "${BUILD_JOBS:-4}"
fi
"${PYTHON}" "${SCRIPT_DIR}/oblivious_join_run.py" \
    --binary "${SCRIPT_DIR}/bin/oblivious_join_bench" --cases "${CASES}" \
    --outdir "${OUTDIR}" --repeat "${REPEAT:-5}" --warmup "${WARMUP:-1}" \
    --memory-gib "${MEMORY_GIB:-0}" --timeout "${TIMEOUT:-7200}"
if [[ "${FIT:-1}" == 1 ]]; then
    "${PYTHON}" "${SCRIPT_DIR}/oblivious_join_cost_model.py" --csv "${OUTDIR}/timing.csv" --plot
fi
