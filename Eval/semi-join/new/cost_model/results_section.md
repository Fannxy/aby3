## Semi-join 与 augment_table 的 cost model

104 个配置的两项计时均已完成（102 个通过、2 个少量 key 错误）。按约定保留这 2 个完整执行的计时参与主拟合；仅通过点的敏感性检查另列。

令 `N=L+R`。以下公式的时间单位为 **毫秒（ms）**；结果表中的秒数乘 1000 与之对应。

`T_semi_join_ms = 948.0754354 + 147.9284774*log2(N) + 0.1163038849*N`

`T_augment_table_ms = 931.5173601 + 147.6789364*log2(N) + 0.1158073735*N`

| 模型 | 训练 R² | 训练 MAPE | 分组 CV MAPE | 分组 CV P95 相对误差 | 分组 CV 最大相对误差 |
| --- | --- | --- | --- | --- | --- |
| semi_join | 0.991985 | 3.50% | 4.02% | 11.62% | 28.10% |
| augment_table | 0.991777 | 3.51% | 4.02% | 11.66% | 28.18% |

- 两个模型分别拟合；augment 已包含在 semi-join 中，不能把两个估计相加。
- 使用 41 个 `(min(L,R), max(L,R))` 规模组做五折验证；同规模的两种列宽、不同匹配率/输出大小及左右互换点不跨训练/验证组。CV 也用于选模，不是额外独立测试集。
- 比较了 N、N·log₂N、log₂N、列宽和左右方向项。所选模型没有显式 M 项；这里的算子不按 inner join 的 M 展开结果。列宽项未带来足够的分组验证改善，故在测过的两种列宽内采用简化公式。
- 适用范围：一个键、左 other=1、右 other=1/2；N=4–1048576，其中 `(1,1)` 仅实测 N=200–200000。环境为本轮 h1/h2/h3，HTB 10 Gbit/s、netem delay 400 µs。每点只有一次计时，外推未验证。
- augment 模型仅估计已测 augment 阶段，不能直接当作完整 join on sample count 的实测成本。

模型和调用接口：[cost_model.json](../cost_model/cost_model.json)、[estimate_cost.py](../estimate_cost.py)。
完整选模、误差、敏感性及逐点预测：[拟合报告](../cost_model/report.md)。
