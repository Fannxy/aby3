# Semi-join 与 augment_table 拟合报告

生成时间：2026-12-02T19:27:05+08:00（北京时间）。

数据为修复后的完整 104 次单次测量，各项分别取三方最大值。没有启动 MPC 或改写原始 CSV、status、metrics、validation。

## 方法与选择

每个模型独立最小化 Σ((预测−实测)/实测)²，系数约束为非负。使用 [SciPy nnls](https://docs.scipy.org/doc/scipy/reference/generated/scipy.optimize.nnls.html)；特征缩放只使用当前训练折。

固定种子 20261202；以无序 (L,R) 分成 41 组，整组进入五折。候选选择以各规模组平均相对误差为准：距最优不超过 0.1 个百分点时选参数最少者。所有候选记录保存在 candidate_models.json。

这是一组数据上的选模交叉验证；没有新的独立外部验证集。N·log₂N 系数为零只是当前样本内的拟合结果，不能据此断言算法的渐近复杂度为线性。

| 模型 | 候选 | 参数数 | 训练 MAPE | CV MAPE | CV 各规模组平均 APE | 是否选择 |
| --- | --- | --- | --- | --- | --- | --- |
| semi_join | linear | 2 | 8.350% | 9.348% | 11.654% |  |
| semi_join | sort_linear | 3 | 8.350% | 9.348% | 11.654% |  |
| semi_join | log_linear | 3 | 3.503% | 4.016% | 5.160% | 是 |
| semi_join | log_sort_linear | 4 | 3.503% | 4.016% | 5.160% |  |
| semi_join | log_linear_width | 4 | 3.477% | 4.060% | 5.176% |  |
| semi_join | log_sort_width | 5 | 3.477% | 4.060% | 5.176% |  |
| semi_join | log_sort_width_rounds | 6 | 3.391% | 4.034% | 5.128% |  |
| semi_join | log_sort_width_direction | 7 | 3.394% | 4.050% | 5.151% |  |
| augment_table | linear | 2 | 8.416% | 9.420% | 11.727% |  |
| augment_table | sort_linear | 3 | 8.416% | 9.420% | 11.727% |  |
| augment_table | log_linear | 3 | 3.510% | 4.020% | 5.158% | 是 |
| augment_table | log_sort_linear | 4 | 3.510% | 4.020% | 5.158% |  |
| augment_table | log_linear_width | 4 | 3.488% | 4.060% | 5.171% |  |
| augment_table | log_sort_width | 5 | 3.488% | 4.060% | 5.171% |  |
| augment_table | log_sort_width_rounds | 6 | 3.399% | 4.033% | 5.123% |  |
| augment_table | log_sort_width_direction | 7 | 3.399% | 4.044% | 5.139% |  |

## 最终模型

N=L+R，时间为毫秒；最终参数使用所有 104 点重新拟合。

`T_semi_join_ms = 948.0754354 + 147.9284774*log2(N) + 0.1163038849*N`

训练 R²=0.991985；CV MAPE=4.016%；CV 最大相对误差=28.101%。

`T_augment_table_ms = 931.5173601 + 147.6789364*log2(N) + 0.1158073735*N`

训练 R²=0.991777；CV MAPE=4.020%；CV 最大相对误差=28.177%。

## 变量与适用范围

模型只需 L 和 R，N=L+R；当前 semi-join 保留 L 个物理输出槽位，augment 在 L+R 行上处理，不按 inner join 的输出 M 展开。这里没有采用 join_M 或 semi_M 作为成本变量，也未实测完整 join on sample count。

适用于本轮实现、一个键、左 other=1、右 other=1/2。右 other=1 时 L/R 各为 100–100000，N=200–200000；右 other=2 时 L/R 各为 2–524288，N=4–1048576。范围是实测边界，不代表边界内任意输入组合都已测过。

环境为本轮 h1/h2/h3、HTB 10 Gbit/s、每个配置接口的 netem delay 400 µs。每配置仅一次计时，无法据此估计重复测量的方差。augment 为同一次 semi-join 内部调用，包含既有内部日志 I/O，两个预测不能相加。

## 正确性与敏感性

主模型包括 reference_09_symmetric（1 行 key 错误）和 reference_11_symmetric（2 行 key 错误）：三方正常退出，物理输出形状正确、计时完整。模型描述当前实现的运行成本，不构成输出正确性保证。

| 模型 | 仅通过点数量 | 剔除失败点后预测平均变化 | 最大变化 |
| --- | --- | --- | --- |
| semi_join | 102 | 0.0727% | 0.2518% |
| augment_table | 102 | 0.0715% | 0.2472% |

## 最大规模留出检查

额外从训练中拿掉最大 N=1048576 的点，用固定的所选模型形式训练；检查从最大训练 N=524288 向更大输入预测的表现。这只是单点压力检查，不是外推保证。

| 模型 | 实测 (s) | 留出预测 (s) | 相对误差 |
| --- | --- | --- | --- |
| semi_join | 137.489373 | 125.249527 | 8.902% |
| augment_table | 137.141230 | 124.700615 | 9.071% |

## 逐列宽验证

| 模型 | other 左/右 | 点数 | CV MAPE | CV 最大相对误差 |
| --- | --- | --- | --- | --- |
| semi_join | 1/1 | 41 | 3.985% | 22.189% |
| semi_join | 1/2 | 63 | 4.036% | 28.101% |
| augment_table | 1/1 | 41 | 3.982% | 22.150% |
| augment_table | 1/2 | 63 | 4.045% | 28.177% |

## 验证误差最大的点

| 模型 | 测试点 | 实测 (s) | CV 预测 (s) | 相对误差 |
| --- | --- | --- | --- | --- |
| semi_join | reference_01_symmetric | 1.368411 | 0.983869 | 28.101% |
| semi_join | b1_input_100000_100000_other11 | 22.411588 | 27.384502 | 22.189% |
| semi_join | b1_input_100000_100000_other12 | 23.080267 | 27.384502 | 18.649% |
| semi_join | reference_08_symmetric | 12.668160 | 10.902887 | 13.935% |
| semi_join | reference_07_symmetric | 8.065074 | 7.022551 | 12.926% |
| augment_table | reference_01_symmetric | 1.349171 | 0.969013 | 28.177% |
| augment_table | b1_input_100000_100000_other11 | 22.308099 | 27.249325 | 22.150% |
| augment_table | b1_input_100000_100000_other12 | 22.973354 | 27.249325 | 18.613% |
| augment_table | reference_08_symmetric | 12.596503 | 10.851594 | 13.852% |
| augment_table | reference_07_symmetric | 8.022727 | 6.984203 | 12.945% |

## 使用与复现

标准库估计接口（在 new 目录）：

```python
from estimate_cost import estimate_semi_join_ms, estimate_augment_table_ms
semi_ms = estimate_semi_join_ms(10000, 10000, right_other_cols=2)
augment_ms = estimate_augment_table_ms(10000, 10000, right_other_cols=2)
```

默认拒绝超出对应列宽实测 L/R/N 范围的输入；需要外推时显式传 `allow_extrapolation=True`。空表、多键、不同列宽和其他网络环境均未校准。

重新拟合（只读测量数据）：`/usr/bin/python3.12 fit_cost_models.py`。

文件：[完整模型](cost_model.json)、[semi_join 模型](semi_join_model.json)、[augment_table 模型](augment_table_model.json)、[候选比较](candidate_models.json)、[逐点预测](predictions.csv)、[数据与 fold](training_data.csv)、[来源记录](provenance.json)。

![分组交叉验证](cost_model.png)
