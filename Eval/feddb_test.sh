#!/bin/bash

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ABY3_ROOT="$(cd "${SCRIPT_DIR}/.." && pwd)"
SYSTEM_MONITOR="${SCRIPT_DIR}/system_monitor.py"

# 清理可能存在的旧 frontend 进程，避免端口冲突
pkill -f "frontend.*-role" || true
sleep 1  # 等待进程完全退出

# 测量 build 时间
BUILD_START=$(date +%s%N)
cp ./frontend/main.test ./frontend/main.cpp
python build.py 
BUILD_END=$(date +%s%N)
BUILD_DURATION=$(awk "BEGIN {printf \"%.3f\", ($BUILD_END - $BUILD_START) / 1000000000}")  # 转换为秒，保留3位小数


# ./out/build/linux/frontend/frontend  -role 0 &
# ./out/build/linux/frontend/frontend  -role 1 &
# ./out/build/linux/frontend/frontend  -role 2 &
# wait
# 设置监测参数
MONITOR_INTERVAL=0.1  # 采样间隔（秒）
# Mininet 中每个 host 的接口名称不同：h1-eth0, h2-eth0, h3-eth0
NETWORK_INTERFACE_H1=h1-eth0  # h1 的网络接口名称
NETWORK_INTERFACE_H2=h2-eth0  # h2 的网络接口名称
NETWORK_INTERFACE_H3=h3-eth0  # h3 的网络接口名称
MONITOR_DIR=./Monitor  # 监测数据保存目录

# 创建监测目录
mkdir -p ${MONITOR_DIR}

# 在每个 host 上启动监测脚本（后台运行）
echo "启动监测脚本..."
ssh h1 "cd /root/plantest/include/external-lib/aby3/; mkdir -p ${MONITOR_DIR}; nohup python3 Eval/monitor_frontend.py ${MONITOR_DIR}/monitor_h1_role0.json ${NETWORK_INTERFACE_H1} ${MONITOR_INTERVAL} > ${MONITOR_DIR}/monitor_h1.log 2>&1 & echo \$! > ${MONITOR_DIR}/monitor_h1.pid"
ssh h2 "cd /root/plantest/include/external-lib/aby3/; mkdir -p ${MONITOR_DIR}; nohup python3 Eval/monitor_frontend.py ${MONITOR_DIR}/monitor_h2_role1.json ${NETWORK_INTERFACE_H2} ${MONITOR_INTERVAL} > ${MONITOR_DIR}/monitor_h2.log 2>&1 & echo \$! > ${MONITOR_DIR}/monitor_h2.pid"
ssh h3 "cd /root/plantest/include/external-lib/aby3/; mkdir -p ${MONITOR_DIR}; nohup python3 Eval/monitor_frontend.py ${MONITOR_DIR}/monitor_h3_role2.json ${NETWORK_INTERFACE_H3} ${MONITOR_INTERVAL} > ${MONITOR_DIR}/monitor_h3.log 2>&1 & echo \$! > ${MONITOR_DIR}/monitor_h3.pid"

# 等待一下确保监测脚本启动
sleep 2

# 测量运行时间
RUN_START=$(date +%s%N)
# 清理上一轮 timing 快照，避免 role0 过早汇总读到陈旧数据
rm -f ./aby3-Feddb-tmpfile/run_time_*.txt ./aby3-Feddb-tmpfile/io_timing_*.txt
# 运行 frontend 程序
echo "启动 frontend 程序..."
TIMEFILE_ARG=""
if [ ! -z "$FEDDB_ABY3_TIME_FILE" ]; then
    TIMEFILE_ARG="-timefile $FEDDB_ABY3_TIME_FILE"
fi

ssh h1 "cd /root/plantest/include/external-lib/aby3/; ./out/build/linux/frontend/frontend -prog -1 -role 0 ${TIMEFILE_ARG} ${args_list}" &
frontend_h1_pid=$!

ssh h2 "cd /root/plantest/include/external-lib/aby3/; ./out/build/linux/frontend/frontend -prog -1 -role 1 ${args_list}" &
frontend_h2_pid=$!

ssh h3 "cd /root/plantest/include/external-lib/aby3/; ./out/build/linux/frontend/frontend -prog -1 -role 2 ${args_list}" &
frontend_h3_pid=$!

# 等待所有 frontend 程序完成
wait;

RUN_END=$(date +%s%N)
RUN_DURATION=$(awk "BEGIN {printf \"%.3f\", ($RUN_END - $RUN_START) / 1000000000}")  # 转换为秒，保留3位小数

# 停止监测脚本
echo "停止监测脚本..."
ssh h1 "cd /root/plantest/include/external-lib/aby3/; if [ -f ${MONITOR_DIR}/monitor_h1.pid ]; then kill -TERM \$(cat ${MONITOR_DIR}/monitor_h1.pid) 2>/dev/null; rm -f ${MONITOR_DIR}/monitor_h1.pid; fi || pkill -f 'monitor_frontend.py.*monitor_h1_role0'" 2>/dev/null
ssh h2 "cd /root/plantest/include/external-lib/aby3/; if [ -f ${MONITOR_DIR}/monitor_h2.pid ]; then kill -TERM \$(cat ${MONITOR_DIR}/monitor_h2.pid) 2>/dev/null; rm -f ${MONITOR_DIR}/monitor_h2.pid; fi || pkill -f 'monitor_frontend.py.*monitor_h2_role1'" 2>/dev/null
ssh h3 "cd /root/plantest/include/external-lib/aby3/; if [ -f ${MONITOR_DIR}/monitor_h3.pid ]; then kill -TERM \$(cat ${MONITOR_DIR}/monitor_h3.pid) 2>/dev/null; rm -f ${MONITOR_DIR}/monitor_h3.pid; fi || pkill -f 'monitor_frontend.py.*monitor_h3_role2'" 2>/dev/null

# 等待监测脚本完成数据保存
sleep 3

summarize_traffic() {
  local collect_dir="${ABY3_ROOT}/${MONITOR_DIR}/.traffic_collect"
  local summary_txt="${ABY3_ROOT}/${MONITOR_DIR}/traffic_summary.txt"
  local remote_base="${ABY3_ROOT}/${MONITOR_DIR}"

  rm -rf "${collect_dir}"
  mkdir -p "${collect_dir}"

  declare -A host_files=(
    [h1]="monitor_h1_role0.json"
    [h2]="monitor_h2_role1.json"
    [h3]="monitor_h3_role2.json"
  )

  for host in h1 h2 h3; do
    local remote_json="${remote_base}/${host_files[$host]}"
    local local_json="${collect_dir}/${host_files[$host]}"
    if ! ssh "${host}" "test -f '${remote_json}'"; then
      echo "WARNING: missing monitor JSON on ${host}: ${remote_json}" >&2
      continue
    fi
    ssh "${host}" "cat '${remote_json}'" > "${local_json}"
  done

  echo "Summarizing network traffic ..."
  mapfile -t collected_json < <(compgen -G "${collect_dir}/monitor_*.json" || true)
  if ((${#collected_json[@]} == 0)); then
    echo "WARNING: no monitor JSON collected; skip traffic summary." >&2
    return 0
  fi

  python3 "${SYSTEM_MONITOR}" \
    --aggregate-summary "${summary_txt}" \
    --title "ABY3 FedDB traffic summary" \
    "${collected_json[@]}"

  echo "Traffic summary: ${summary_txt}"
  echo "Traffic summary (json): ${summary_txt%.txt}.json"
  cat "${summary_txt}"

  if [ ! -z "$FEDDB_ABY3_TIME_FILE" ]; then
    {
      echo "========== Network traffic $(date -Iseconds) =========="
      cat "${summary_txt}"
    } >> "$FEDDB_ABY3_TIME_FILE"
  fi
}

summarize_traffic

echo "监测完成，数据保存在 ${MONITOR_DIR}/ 目录下"
echo "Traffic summary: ${ABY3_ROOT}/${MONITOR_DIR}/traffic_summary.txt"




# 清理 frontend 进程
pkill -f "frontend.*-role" || true

# 计算总 dispatch 时间
DISPATCH_END=$(date +%s%N)
DISPATCH_DURATION=$(awk "BEGIN {printf \"%.3f\", ($DISPATCH_END - $BUILD_START) / 1000000000}")

# 追加 build time 和 total dispatch time 到文件（Run Time 已由 frontend 写入）
if [ ! -z "$FEDDB_ABY3_TIME_FILE" ]; then
    echo "Build Time: $BUILD_DURATION s" >> "$FEDDB_ABY3_TIME_FILE"
    echo "Total Dispatch Time: $DISPATCH_DURATION s" >> "$FEDDB_ABY3_TIME_FILE"
fi
