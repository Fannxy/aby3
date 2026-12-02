# Oblivious join cost model：统一 (1,2) 列宽

使用当前同一二进制、完整结果校验通过的 59 点：第一批 41 点、原 q0 13 点、膨胀补测 5 点。仅离线拟合，没有重新运行测试。

## 模型与单位

```text
T_ms = a*M**b + c + d*(L**e + R**e) + g*log2(1+M)
参数：{"a": 10.218642678334799, "b": 1.0198480823552247, "c": 1720.201024848347, "d": 1.374952238365352, "e": 0.7893610306879595, "g": 366.1111094638965}
```

L/R/M 为行数，T_ms 为毫秒；除以 1000 得到秒。模型只适用于一个连接键、左侧一个非键列、右侧两个非键列。
g=0 表示使用原参考式；b=1 表示输出项固定线性。log 项是为适配小输出量曲率增加的经验项，不是因果或复杂度证明。

## 数据纳入规则

- 使用 0 次预热、1 次正式调用的三方最大耗时；生成、分享、揭示、完整校验在计时之外。
- 逐点检查三方成功退出、验证报告与三个完整输出文件的 SHA256。未删除任何满足规则的离群点。
- `(1,1)` 的 41 点仅保留对照；4 个内容校验失败点、4 个未运行的非幂频次输入、1 个缺 schema 输入不参加拟合。
- 旧版本的 41 点均值和截图中的 12 个历史数值不混入新模型。
- 原状态、输入和输出文件保持原样；[timing.csv](timing.csv) 是实际拟合清单，[全部当前记录](all_current_points.csv) 和 [排除清单](excluded_current_points.csv) 可追溯纳入理由。

## 模型比较与验证

候选模型事先固定为原五参数幂函数、增加 log2(1+M) 的六参数式，以及 b=1 的五参数 log 式。用同一套五折按来源分层、按 (L,R,M) 分组的折分比较；每点只被其未参与训练的模型预测一次。
按汇总交叉验证 MAPE 选择模型，再用全部 59 点重拟合最终系数。交叉验证同时用于模型选择，没有额外独立最终测试集。

| 候选式 | 参数数 | 全量 MAPE (%) | 交叉验证 MAPE (%) | 交叉验证 R² |
| --- | ---: | ---: | ---: | ---: |
| reference_power | 5 | 5.6837 | 6.5136 | 0.991542 |
| power_log | 6 | 2.5509 | 3.7031 | 0.999229 |
| linear_log | 5 | 2.8602 | 3.8739 | 0.999431 |

选中：**power_log**。
全量拟合：R²=0.999386，MAPE=2.5509%，最大误差=14.3197%。
交叉验证：R²=0.999229，MAPE=3.7031%，P95=10.1274%，最大误差=52.8018%。

![校验预测及膨胀曲线](cost_model.png)

### 按来源的留出预测误差

| 来源 | 点数 | MAPE (%) | 最大误差 (%) |
| --- | ---: | ---: | ---: |
| baseline | 41 | 3.0547 | 16.4576 |
| q0 | 13 | 6.6634 | 52.8018 |
| expansion | 5 | 1.3235 | 2.9884 |

### 膨胀点拟合结果

| 点 | L | R | M | 实测 (s) | 最终模型 (s) | 留出预测 (s) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| reference_18_explosion_pow2 | 32 | 32 | 1024 | 17.398000 | 17.431436 | 17.453307 |
| reference_19_explosion_pow2 | 1024 | 1024 | 16384 | 211.454282 | 210.483485 | 209.820409 |
| reference_20_explosion_pow2 | 1024 | 1024 | 65536 | 831.162264 | 842.817799 | 845.096398 |
| reference_21_explosion_pow2 | 2048 | 2048 | 32768 | 422.397494 | 419.933361 | 418.756398 |
| reference_22_explosion_pow2 | 2048 | 2048 | 131072 | 1656.823621 | 1701.368611 | 1706.335830 |

## 范围与限制

有效数据范围：{"L": [2, 100000], "R": [2, 131072], "M": [1, 131072]}。范围包围盒不表示内部所有 L/R/M 组合都已测试。
匹配键在左表的频次需为 2 的幂；空表、零输出及任意偏斜未校准。每点仅测一次，无法估计重复方差或可靠预测区间。
4 个内容校验失败点保留在主结果表；[failed_point_diagnostics.csv](failed_point_diagnostics.csv) 给出诊断预测，未用于训练或验证评分。该文件中的超范围预测不表示正确执行已被验证。

## 调用和复现

在 aby3 仓库根目录执行：

```python
import sys
sys.path.insert(0, "Eval/oblivious_join")
from join_combined_cost_model import estimate_oblivious_join_ms
seconds = estimate_oblivious_join_ms(1024, 1024, 65536) / 1000
print(seconds)
```

```bash
/usr/bin/python3.12 Eval/oblivious_join/join_combined_cost_model.py
python3 Eval/oblivious_join/join_batches_markdown.py --outdir Eval/oblivious_join/join_batches_results_20261202
```

拟合依赖 NumPy、SciPy、Matplotlib；预测 helper 仅依赖 Python 标准库。JSON 记录二进制、原状态、输入清单、拟合脚本哈希及环境。
候选式和每折参数见 [candidate_models.json](candidate_models.json)，逐点预测见 [predictions.csv](predictions.csv)。
