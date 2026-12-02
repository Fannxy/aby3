# 原生 semi-join 测试与 cost model

整理日期：2026-12-02（北京时间）。本目录只保留原生 `semi_join()` 的测试代码、第二轮测量与对应模型。第一轮双算子资料单独归档到 [Eval/semi_join_old](../semi_join_old/README.md)。

本次没有重新运行 MPC 测试；当前模型使用已有的 **19 个规模点、每点正式测量 5 次的均值**重新拟合，原始计时 CSV 保持原样。

## 文件索引

| 文件 | 内容 |
| --- | --- |
| [semi_join_bench.sh](semi_join_bench.sh) | 原生 semi-join 的 20 点扫描脚本 |
| [semi_join_bench.cpp](semi_join_bench.cpp)、[semi_join_bench.h](semi_join_bench.h) | 合成输入生成、预热、计时 |
| [semi_join_main.cpp](semi_join_main.cpp)、[CMakeLists.txt](CMakeLists.txt) | 仅接受 `-bench semi_join` 的独立构建入口，输出 `bin/semi_join_bench` |
| [semi_join_cost_model.py](semi_join_cost_model.py) | 仅拟合原生 semi-join 数据 |
| [test_points.csv](test_points.csv) | 20 个计划输入及完成状态 |
| [timing.csv](semi_join_results/timing.csv) | 原第二轮 19 行均值，未改写 |
| [driver.log](semi_join_results/driver.log) | 从原完整日志截取的第二轮记录 |
| [cost_model.json](semi_join_results/cost_model.json) | 本次用这 19 点拟合的模型 |
| [model_provenance.json](semi_join_results/model_provenance.json) | 拟合时间、输入及脚本哈希、测量汇总方式 |
| [timing_cost_model.png](semi_join_results/timing_cost_model.png)、[fit.log](semi_join_results/fit.log) | 本次拟合图及日志 |
| [migration.json](migration.json)、[validation/](validation/) | 原路径、最终位置、文件校验、构建和检查记录 |

生产算子仍位于 [feddb.cpp](../../aby3-Feddb-Core/feddb.cpp)，通用监控脚本保留在 `Eval/`。

## 完成情况和全部输入规模

第二轮启动于 **2026-11-14 00:28:56（北京时间）**。计划 20 点，19 点有计时记录。各点预热一次、正式测量五次，CSV 保存 role 0 的均值，共对应 95 次有记录的正式调用。

`(100,100)` 未取得有效测量：日志首先出现 `Address already in use`，随后出现接收缓冲区大小不匹配及连接结束错误，驱动记录 `FAILED (rc=255)`。该点保留失败状态，没有用第一轮数据补齐，也不能据此判定为算子输出内容错误。

| 点 | n1 | n2 | 五次均值（ms） | 状态 |
| ---: | ---: | ---: | ---: | --- |
| 1 | 100 | 100 | — | 通信失败 |
| 2 | 100 | 1000 | 2520.907 | 有测量 |
| 3 | 500 | 500 | 2446.767 | 有测量 |
| 4 | 1000 | 100 | 2592.753 | 有测量 |
| 5 | 1000 | 1000 | 2681.808 | 有测量 |
| 6 | 1000 | 5000 | 3542.665 | 有测量 |
| 7 | 2000 | 2000 | 3094.402 | 有测量 |
| 8 | 5000 | 1000 | 3558.928 | 有测量 |
| 9 | 5000 | 5000 | 4288.174 | 有测量 |
| 10 | 5000 | 10000 | 4728.018 | 有测量 |
| 11 | 10000 | 1000 | 4274.827 | 有测量 |
| 12 | 10000 | 5000 | 4776.718 | 有测量 |
| 13 | 10000 | 10000 | 5975.162 | 有测量 |
| 14 | 20000 | 5000 | 6062.046 | 有测量 |
| 15 | 20000 | 20000 | 8330.701 | 有测量 |
| 16 | 50000 | 10000 | 10228.978 | 有测量 |
| 17 | 50000 | 50000 | 14935.426 | 有测量 |
| 18 | 100000 | 10000 | 15336.139 | 有测量 |
| 19 | 100000 | 50000 | 18746.046 | 有测量 |
| 20 | 100000 | 100000 | 22809.418 | 有测量 |

## 输入生成与计时方法

输入来自 C++ `build_tables()`，不是 TPC-H/q0 schema：

- 通过 SSH 在 `h1/h2/h3` 启动 role 0/1/2，通信由 `basic_setup()` 配置。
- role 0 生成明文后逐列秘密分享。
- 随机数引擎为 `std::mt19937_64`，seed 固定为 `0x5E3D2A1B`。
- 令 `D=max(2,floor(max(n1,n2)/2))`；键为 `rng()%D`，取值 `[0,D-1]`，允许重复。
- 非键字段为 `rng()%1000`，取值 `[0,999]`。
- 所有测量均为每张表一列键、一列非键字段，即 `key_cols=1`、`other_cols=1`。
- 匹配率随规模和随机输入变化；历史 CSV 没有记录匹配行数。

建连、数据生成、秘密分享和一次预热在计时之外。正式循环使用 `std::chrono::high_resolution_clock` 包围 `semi_join()` 调用；计时包含该函数内部全部工作。role 0 打印五次均值与最小值，只有均值写入 CSV。

`elapsed_ms` 是 **role 0 的调用均值**，没有取三方最大值，未保存逐次耗时、标准差或流量。驱动日志中的 `wall` 还包含启动和预热等开销，不用于拟合。

原生算子保持左表行数，将未匹配行置零；模型不使用输出基数 `M`。性能循环没有 reveal 输出或对照明文 oracle，因此进程正常退出不能替代完整结果正确性证明。原双算子对比代码随第一轮资料归档，本次没有执行它。

## 当前 cost model

令 `N=n1+n2`，时间单位为毫秒：

```text
T(n1,n2) = a * N * log2(max(N,2)) + b * N + c

a = 6.593576178242768e-23
b = 0.1054928073110093
c = 3102.1512231063766
R² = 0.9874054254591549
```

使用 `scipy.optimize.curve_fit`，约束 `a,b,c >= 0`；19 个 CSV 行等权，每行已经是五次测量均值。`a` 接近零，在已测范围内近似为：

```text
T_ms ≈ 0.1054928073110093 * (n1+n2) + 3102.1512231063766
```

![19 点拟合结果](semi_join_results/timing_cost_model.png)

模型覆盖历史环境、单键单非键列，单表规模 100–100000，有效总行数范围为 1000–200000。它只依赖总行数，不能表达左右方向、列数、键分布或机器和网络变化。R² 是训练集指标，没有独立留出验证。历史结果未保存完整硬件、带宽和算子源码版本，不能据当前环境补写这些历史参数。

读取示例（aby3 仓库根目录）：

```python
import json
import math
from pathlib import Path

coeff = json.loads(Path("Eval/semi-join/semi_join_results/cost_model.json").read_text())["semi_join"]

def estimate_ms(n1, n2):
    n = n1 + n2
    return coeff["a"] * n * math.log2(max(n, 2)) + coeff["b"] * n + coeff["c"]

print(estimate_ms(5000, 10000))  # 约 4684.543 ms
```

## 构建和复现

以下命令在 `/root/plantest/include/external-lib/aby3` 执行。测试程序独立构建，无需替换应用 `frontend/main.cpp`。

```bash
cmake -S . -B out/build/linux
cmake --build out/build/linux --target semi_join_bench -j2
```

以后重新测量时指定新目录，确保 `h1/h2/h3` SSH 和通信地址可用：

```bash
OUTDIR="$PWD/Eval/semi-join/runs/new_run" REPEAT=5 bash Eval/semi-join/semi_join_bench.sh
```

脚本在输出目录已有 `timing.csv` 或 `driver.log` 时拒绝运行，保护历史数据；检查三方退出码，不自动拟合。支持 `CMAKE`、`BUILD_DIR`、`BUILD_JOBS`、`SKIP_BUILD`、`KEY_COLS`、`OTHER_COLS` 配置。

拟合新的测量结果：

```bash
/usr/bin/python3.12 Eval/semi-join/semi_join_cost_model.py --csv Eval/semi-join/runs/new_run/timing.csv --plot
```

依赖 NumPy、SciPy，绘图另需 Matplotlib。当前 `/usr/bin/python3.12` 具有这些依赖，默认 `/usr/local/bin/python3` 缺少拟合依赖。

复核当前模型、另存系数：

```bash
/usr/bin/python3.12 Eval/semi-join/semi_join_cost_model.py --csv Eval/semi-join/semi_join_results/timing.csv --out Eval/semi-join/validation/reproduced_cost_model.json
```

## 归档与检查

第一轮两个算子各 20 点、每点测一次的 CSV、旧模型、旧图、旧代码及日志位于 [Eval/semi_join_old](../semi_join_old/README.md)。旧文件按 SHA256 保留，旧模型与本目录新模型分开存放。

本次完成独立目标编译、Shell/Python 语法检查、文件完整性与 20 点覆盖核对，以及离线模型拟合。原生数据生成和计时循环保持原样；共享生产算子及应用 frontend 源码未修改，没有启动新的性能扫描。
