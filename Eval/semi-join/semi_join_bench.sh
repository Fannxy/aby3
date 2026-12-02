#!/bin/bash
set -uo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ABY3_ROOT="$(cd "${SCRIPT_DIR}/../.." && pwd)"
SYSTEM_MONITOR="${SCRIPT_DIR}/../system_monitor.py"
BUILD_DIR="${BUILD_DIR:-${ABY3_ROOT}/out/build/linux}"
CMAKE="${CMAKE:-cmake}"
cd "${ABY3_ROOT}" || exit 1

# 结果目录和 CSV 路径
OUTDIR="${OUTDIR:-${SCRIPT_DIR}/semi_join_results}"
mkdir -p "${OUTDIR}" || exit 1
OUTDIR="$(cd "${OUTDIR}" && pwd)"
CSV="${OUTDIR}/timing.csv"
LOG="${OUTDIR}/driver.log"
if [[ -e "${CSV}" || -e "${LOG}" ]]; then
    echo "Choose a fresh OUTDIR; historical results already exist in ${OUTDIR}" >&2
    exit 1
fi

# 重复次数（每个规模点的计时迭代数）
REPEAT=${REPEAT:-5}
# key/payload 列数（代表 JOB 典型场景：单整数 key，1 个 payload 列）
KEY_COLS=${KEY_COLS:-1}
OTHER_COLS=${OTHER_COLS:-1}

# 测试规模对，覆盖 JOB RPT 阶段密文 semi-join 的输入范围
SIZE_PAIRS=(
    "100   100"
    "100   1000"
    "500   500"
    "1000  100"
    "1000  1000"
    "1000  5000"
    "2000  2000"
    "5000  1000"
    "5000  5000"
    "5000  10000"
    "10000 1000"
    "10000 5000"
    "10000 10000"
    "20000 5000"
    "20000 20000"
    "50000 10000"
    "50000 50000"
    "100000 10000"
    "100000 50000"
    "100000 100000"
)

# 测量 build 时间
BUILD_START=$(date +%s%N)
if [[ "${SKIP_BUILD:-0}" != 1 ]]; then
    "${CMAKE}" -S "${ABY3_ROOT}" -B "${BUILD_DIR}" || exit 1
    "${CMAKE}" --build "${BUILD_DIR}" --target semi_join_bench -j "${BUILD_JOBS:-2}" || exit 1
fi
BUILD_END=$(date +%s%N)
BUILD_DURATION=$(awk "BEGIN {printf \"%.3f\", ($BUILD_END - $BUILD_START) / 1000000000}")

echo "Build Time: ${BUILD_DURATION} s" | tee -a "${LOG}"
echo "CSV: ${CSV}"
echo "Repeat/point: ${REPEAT}"
echo ""

# ── monitor 监测配置（暂时注释掉，需要时取消注释）─────────────────────────
# MONITOR_INTERVAL=0.1  # 采样间隔（秒）
# # Mininet 中每个 host 的接口名称：h1-eth0, h2-eth0, h3-eth0
# NETWORK_INTERFACE_H1=h1-eth0
# NETWORK_INTERFACE_H2=h2-eth0
# NETWORK_INTERFACE_H3=h3-eth0
# MONITOR_DIR=./Monitor
#
# mkdir -p ${MONITOR_DIR}
#
# # 在每个 host 上启动监测脚本（后台运行）
# echo "启动监测脚本..."
# ssh h1 "cd ${ABY3_ROOT}/; mkdir -p ${MONITOR_DIR}; nohup python3 Eval/monitor_frontend.py ${MONITOR_DIR}/monitor_h1_role0.json ${NETWORK_INTERFACE_H1} ${MONITOR_INTERVAL} > ${MONITOR_DIR}/monitor_h1.log 2>&1 & echo \$! > ${MONITOR_DIR}/monitor_h1.pid"
# ssh h2 "cd ${ABY3_ROOT}/; mkdir -p ${MONITOR_DIR}; nohup python3 Eval/monitor_frontend.py ${MONITOR_DIR}/monitor_h2_role1.json ${NETWORK_INTERFACE_H2} ${MONITOR_INTERVAL} > ${MONITOR_DIR}/monitor_h2.log 2>&1 & echo \$! > ${MONITOR_DIR}/monitor_h2.pid"
# ssh h3 "cd ${ABY3_ROOT}/; mkdir -p ${MONITOR_DIR}; nohup python3 Eval/monitor_frontend.py ${MONITOR_DIR}/monitor_h3_role2.json ${NETWORK_INTERFACE_H3} ${MONITOR_INTERVAL} > ${MONITOR_DIR}/monitor_h3.log 2>&1 & echo \$! > ${MONITOR_DIR}/monitor_h3.pid"
#
# sleep 2  # 等待监测脚本完全启动
# ─────────────────────────────────────────────────────────────────────────────

# ── monitor 停止函数（暂时注释掉）────────────────────────────────────────────
# stop_monitor() {
#     echo "停止监测脚本..."
#     ssh h1 "cd ${ABY3_ROOT}/; if [ -f ${MONITOR_DIR}/monitor_h1.pid ]; then kill -TERM \$(cat ${MONITOR_DIR}/monitor_h1.pid) 2>/dev/null; rm -f ${MONITOR_DIR}/monitor_h1.pid; fi || pkill -f 'monitor_frontend.py.*monitor_h1_role0'" 2>/dev/null
#     ssh h2 "cd ${ABY3_ROOT}/; if [ -f ${MONITOR_DIR}/monitor_h2.pid ]; then kill -TERM \$(cat ${MONITOR_DIR}/monitor_h2.pid) 2>/dev/null; rm -f ${MONITOR_DIR}/monitor_h2.pid; fi || pkill -f 'monitor_frontend.py.*monitor_h2_role1'" 2>/dev/null
#     ssh h3 "cd ${ABY3_ROOT}/; if [ -f ${MONITOR_DIR}/monitor_h3.pid ]; then kill -TERM \$(cat ${MONITOR_DIR}/monitor_h3.pid) 2>/dev/null; rm -f ${MONITOR_DIR}/monitor_h3.pid; fi || pkill -f 'monitor_frontend.py.*monitor_h3_role2'" 2>/dev/null
#     sleep 3
# }
#
# summarize_traffic() {
#   local collect_dir="${ABY3_ROOT}/${MONITOR_DIR}/.traffic_collect"
#   local summary_txt="${ABY3_ROOT}/${MONITOR_DIR}/traffic_summary.txt"
#   local remote_base="${ABY3_ROOT}/${MONITOR_DIR}"
#
#   rm -rf "${collect_dir}"
#   mkdir -p "${collect_dir}"
#
#   declare -A host_files=(
#     [h1]="monitor_h1_role0.json"
#     [h2]="monitor_h2_role1.json"
#     [h3]="monitor_h3_role2.json"
#   )
#
#   for host in h1 h2 h3; do
#     local remote_json="${remote_base}/${host_files[$host]}"
#     local local_json="${collect_dir}/${host_files[$host]}"
#     if ! ssh "${host}" "test -f '${remote_json}'"; then
#       echo "WARNING: missing monitor JSON on ${host}: ${remote_json}" >&2
#       continue
#     fi
#     ssh "${host}" "cat '${remote_json}'" > "${local_json}"
#   done
#
#   echo "Summarizing network traffic ..."
#   mapfile -t collected_json < <(compgen -G "${collect_dir}/monitor_*.json" || true)
#   if ((${#collected_json[@]} == 0)); then
#     echo "WARNING: no monitor JSON collected; skip traffic summary." >&2
#     return 0
#   fi
#
#   python3 "${SYSTEM_MONITOR}" \
#     --aggregate-summary "${summary_txt}" \
#     --title "ABY3 semi_join bench traffic summary" \
#     "${collected_json[@]}"
#
#   echo "Traffic summary: ${summary_txt}"
#   cat "${summary_txt}"
# }
# ─────────────────────────────────────────────────────────────────────────────


if [ ! -f "${CSV}" ]; then
    echo "op,n1,n2,key_cols,other_cols,repeat,elapsed_ms" > "${CSV}"
fi

# ── benchmark sweep ──────────────────────────────────────────────────────────
echo "=== Starting benchmark sweep ===" | tee -a "${LOG}"
echo "Timestamp: $(date -Iseconds)" | tee -a "${LOG}"

BINARY="${SCRIPT_DIR}/bin/semi_join_bench"
failures=0

for bench in semi_join; do
    for pair in "${SIZE_PAIRS[@]}"; do
        read -r n1 n2 <<< "${pair}"

        args_list="-bench ${bench} -n1 ${n1} -n2 ${n2} \
                   -key_cols ${KEY_COLS} -other_cols ${OTHER_COLS} \
                   -repeat ${REPEAT} -outfile ${CSV}"

        echo "--- ${bench} n1=${n1} n2=${n2} ---" | tee -a "${LOG}"

        # 清理上一轮 timing 快照，避免 role0 过早汇总读到陈旧数据
        rm -f ./aby3-Feddb-tmpfile/run_time_*.txt \
              ./aby3-Feddb-tmpfile/io_timing_*.txt 2>/dev/null || true

        # 测量运行时间
        RUN_START=$(date +%s%N)

        echo "启动 semi_join_bench 程序..."
        ssh h1 "cd ${ABY3_ROOT}/; ${BINARY} -role 0 ${args_list}" >> "${LOG}" 2>&1 &
        frontend_h1_pid=$!

        ssh h2 "cd ${ABY3_ROOT}/; ${BINARY} -role 1 ${args_list}" >> "${LOG}" 2>&1 &
        frontend_h2_pid=$!

        ssh h3 "cd ${ABY3_ROOT}/; ${BINARY} -role 2 ${args_list}" >> "${LOG}" 2>&1 &
        frontend_h3_pid=$!

        # 检查所有参与方的退出码。
        rc=0
        for pid in "${frontend_h1_pid}" "${frontend_h2_pid}" "${frontend_h3_pid}"; do
            wait "${pid}" || rc=$?
        done

        RUN_END=$(date +%s%N)
        RUN_DURATION=$(awk "BEGIN {printf \"%.3f\", ($RUN_END - $RUN_START) / 1000000000}")

        if [ ${rc} -ne 0 ]; then
            failures=$((failures + 1))
            echo "  FAILED (rc=${rc}) wall=${RUN_DURATION}s" | tee -a "${LOG}"
        else
            echo "  OK wall=${RUN_DURATION}s" | tee -a "${LOG}"
        fi
    done
done

# ── monitor 汇总（暂时注释掉）───────────────────────────────────────────────
# stop_monitor
# summarize_traffic
# echo "监测完成，数据保存在 ${MONITOR_DIR}/ 目录下"
# echo "Traffic summary: ${ABY3_ROOT}/${MONITOR_DIR}/traffic_summary.txt"
# ─────────────────────────────────────────────────────────────────────────────

# 计算总 dispatch 时间
DISPATCH_END=$(date +%s%N)
DISPATCH_DURATION=$(awk "BEGIN {printf \"%.3f\", ($DISPATCH_END - $BUILD_START) / 1000000000}")

echo "" | tee -a "${LOG}"
echo "=== Sweep complete ===" | tee -a "${LOG}"
echo "Build Time: ${BUILD_DURATION} s" | tee -a "${LOG}"
echo "Total Dispatch Time: ${DISPATCH_DURATION} s" | tee -a "${LOG}"
echo "CSV: ${CSV}"
echo ""
echo "Next step: fit cost models with"
echo "  python3 ${SCRIPT_DIR}/semi_join_cost_model.py --csv ${CSV}"
if (( failures > 0 )); then exit 1; fi
