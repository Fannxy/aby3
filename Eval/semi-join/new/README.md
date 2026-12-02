# 使用 oblivious join 输入重新测量原生 semi-join

本轮使用已修复 payload 取列偏移的 semi-join 重新测量，每个配置 **0 次预热、1 次正式调用**。同一次执行分别记录 semi-join 总耗时和其内部 `augment_table()` 调用耗时，不取五次均值。重测已完成：104 个配置的两项时间均齐全，102 个通过、2 个少量 key 错误；随后按用户要求分别建立了两个 cost model。

原 104 次测量已完成：41 个 `(1,1)` 配置通过，63 个 `(1,2)` 配置校验失败。随后已按用户要求修复生产源码中 semi-join 的左 payload 取列偏移；原 `prepared/` 和 `results_before_augment/` 保存修复前版本及结果；新快照为 `prepared_augment_20261202/`，新结果仍发布到 `results/results.md`。修复后的单独回归见 [payload_offset_fix/results.md](payload_offset_fix/results.md)，差异分析见 [diagnosis.json](payload_offset_fix/diagnosis.json)。

输入逐字节复制自已经完成的 oblivious join 测试，保留输入行顺序、键和 payload：

- 第一批 41 点，保留 `(1,1)` 和 `(1,2)` 两种 other 列宽，共 82 次。
- 第二批 17 个原 q0 点，以及已经测过的 18–22 五个 `*_pow2` 膨胀补测点，共 22 次。
- 合计 63 个规模/分布配置、104 次算子调用。原缺 schema 和非 2 的幂而跳过的旧输入不作为额外测试重复加入。

输入来源为 `../../oblivious_join/join_batches_prepared_20261202/` 和 `../../oblivious_join/expansion_18_22_20261202/prepared/`。
`prepared_augment_20261202/manifest.json` 保存来源、原 join 计时/状态、CSV 哈希、新基数、源码快照和二进制哈希。新输入逐项核对原 semi-join manifest，L/R、join_M、semi_M、列宽及所有输入文件哈希保持一致。

## 基数、计时和校验

`join_M` 是输入的明文 inner join 行数；`semi_M` 是左表中右表存在匹配键的行数，保留左表重复行，不随右表重复次数放大。
原生 `semi_join()` 物理输出始终为 L 行：匹配行保留，未匹配行全列置零。汇总中的 `semi_M` 为明文基准，CSV 另存物理输出行数和观察到的非零行数。

role 0 读取、分享左表；role 1 读取、分享右表；role 2 不读取明文表。同步后用 `steady_clock` 包围一次 `semi_join()`，并在算子内部围绕唯一一次 `augment_table()` 调用另设同种时钟。两项时间均保存全部三方值，各自取最大值。输入准备、分享、输出揭示和校验不计入算子时间。

augment 子时间包含该函数已有的内部日志 I/O，属于 semi-join 总时间的一部分，不能相加。没有额外 augment 调用或内部同步屏障；原不带计时参数的 semi_join 接口保留，测试通过计时重载读取结果。两项最大值可能来自不同 role，不将二者差值当作其余阶段的精确计时。

这些数据用于后续相同输入规模、键分布、列宽和环境下的 join on sample count 的 augment 阶段估计；不等同于完整 join on sample count 的运行时间。

调用返回后立刻保存计时，即使后续输出校验失败也保留。校验逐方对比完整行多重集，包括重复行和零占位行，忽略结果行顺序。三方输出哈希相同时复用对比结论。失败状态附简短原因，`validation.json` 保存差异计数与前 20 个缺失/多余元组样例，完整输出保存在 `actual.i64`。

原测量使用修复前的冻结算子：`semi_join()` 从 augment 后的 other 区域第 0 列取左 payload，在 `(1,2)` 时取到了填充零列。当前生产源码已增加 `max_other_num - other_1_num` 的读取偏移；`bool2arith` 保持原实现。原测量的失败状态和耗时照实保留，修复后的回归结果单独保存。

`reference_12_symmetric` 的“329384 行不符”是完整行差异计数：329384 个匹配行的 payload 被置零；将明文预期中的 payload 也置零后，只剩 1 处 key 的多重集差异 `319085 → 319086`。`reference_09_symmetric` 同理，39829 行 payload 置零，另 1 处 key `20658 → 20659`。key 的 `+1` 与既有 `bool2arith` 进位问题一致，但旧运行没有中间状态证据，不能断言具体产生位置。

三方进程逐点启动、完成后清理；使用与 oblivious join 相同的 `/tmp/feddb-q0-schema-mpc.lock` 和端口占用检查，避免并发测试干扰。单点上限 4 小时，不额外添加地址空间限制。执行失败和校验失败均继续后续点；无法确认进程清理时停止，避免污染后续计时。

## 文件和运行

| 文件 | 用途 |
| --- | --- |
| `semi_join_bench.cpp`、`CMakeLists.txt` | CSV 输入、单次计时、输出保存；独立目标 `semi_join_csv_bench` |
| `prepare.py`、`common.py` | 构建记录、复制并核对原输入、计算两种 M、冻结快照 |
| `run.py`、`report.py` | 三方启动、完整输出校验、状态及 CSV/Markdown 汇总 |
| `run_tmux.sh` | 启动后台任务，拒绝覆盖结果或重复测量 |
| `build.json`、`build.log` | 编译选项、源码/二进制哈希及构建日志 |
| `prepared_augment_20261202/` | 本轮输入、元数据、含子计时的运行代码和二进制快照 |
| `prepared/`、`results_before_augment/` | 修复前冻结输入/代码与完整历史测量 |
| [results/results.md](results/results.md) | 自动更新的全点 semi_join / augment_table 两项时间表 |
| [results/results.csv](results/results.csv) | 三方完整算子/augment 时间、基数、正确性状态和备注 |
| `results/first/runs/`、`results/second/runs/` | 三方日志、逐方 metrics、完整输出和校验记录 |
| `results.launcher.log` | 本轮后台逐点进度；原 `launcher.log` 保留为历史记录 |
| `fit_cost_models.py` | 独立拟合两项成本，比较候选式并按输入规模分组验证 |
| `estimate_cost.py` | 仅依赖 Python 标准库的两个毫秒预测接口 |
| [cost_model/report.md](cost_model/report.md) | 公式、误差、适用范围、失败点敏感性和逐点预测链接 |
| [cost_model/cost_model.json](cost_model/cost_model.json) | 两个模型的参数、单位、范围与验证指标 |

本轮准备和启动，在本目录执行（先将已结束的旧 `results/` 归档为 `results_before_augment/`，脚本拒绝覆盖结果）：

```bash
python3 prepare.py build
python3 prepare.py prepare --outdir prepared_augment_20261202
bash run_tmux.sh feddb-semi-join-augment-20261202 prepared_augment_20261202
```

查看后台进度：

```bash
tail -n 12 results.launcher.log
tmux attach -t feddb-semi-join-augment-20261202
```

这些命令不会拟合模型。已有目标 prepared 目录或 `results/` 时不覆盖，避免把重跑混入本轮单次结果。父目录的 `CMakeLists.txt` 仅增加本目录构建入口，历史 semi-join 代码、数据和模型保持原样。

## 成本估计与复现

模型使用本轮全部 104 个配置，保留两个校验失败点的完整耗时，并另做仅通过点的敏感性检查。以无序 `(L,R)` 分为 41 组做五折验证，同组的两种列宽、不同 M 和左右互换输入不会同时进入训练与验证。最终均采用 `a + b*log2(L+R) + c*(L+R)`；列宽项没有明显改善验证误差。公式和验证指标也已补进 [results/results.md](results/results.md)。

在本目录使用：

```python
from estimate_cost import estimate_semi_join_ms, estimate_augment_table_ms
semi_ms = estimate_semi_join_ms(10000, 10000, right_other_cols=2)
augment_ms = estimate_augment_table_ms(10000, 10000, right_other_cols=2)
```

接口返回 **毫秒**，augment 已包含在 semi-join 内，两个估计不能相加。默认按对应列宽的实测 L/R/N 范围检查输入；`allow_extrapolation=True` 可显式允许未经验证的规模外推。只校准一个键、左 other=1、右 other=1/2 和本轮实现及网络环境。

重新拟合及生成报告（不启动 MPC）：

```bash
/usr/bin/python3.12 fit_cost_models.py
```

拟合依赖 NumPy、SciPy 和 Matplotlib；当前系统 Python 3.12 已安装。`cost_model/provenance.json` 记录数据、冻结二进制与拟合代码哈希、依赖版本和测量环境；原始计时和校验记录保持原样。`report.py` 重新生成测量表时，仅在数据 CSV 哈希一致时保留已有模型摘要，避免新测量沿用旧模型。
