# 使用 oblivious join 输入重新测量原生 semi-join

本轮每个配置 **0 次预热、1 次正式调用**，不取五次均值，不拟合模型。

输入逐字节复制自已经完成的 oblivious join 测试，保留输入行顺序、键和 payload：

- 第一批 41 点，保留 `(1,1)` 和 `(1,2)` 两种 other 列宽，共 82 次。
- 第二批 17 个原 q0 点，以及已经测过的 18–22 五个 `*_pow2` 膨胀补测点，共 22 次。
- 合计 63 个规模/分布配置、104 次算子调用。原缺 schema 和非 2 的幂而跳过的旧输入不作为额外测试重复加入。

输入来源为 `../../oblivious_join/join_batches_prepared_20261202/` 和 `../../oblivious_join/expansion_18_22_20261202/prepared/`。
`prepared/manifest.json` 保存来源、原 join 计时/状态、CSV 哈希、新基数、源码快照和二进制哈希。

## 基数、计时和校验

`join_M` 是输入的明文 inner join 行数；`semi_M` 是左表中右表存在匹配键的行数，保留左表重复行，不随右表重复次数放大。
原生 `semi_join()` 物理输出始终为 L 行：匹配行保留，未匹配行全列置零。汇总中的 `semi_M` 为明文基准，CSV 另存物理输出行数和观察到的非零行数。

role 0 读取、分享左表；role 1 读取、分享右表；role 2 不读取明文表。同步后用 `steady_clock` 只包围一次 `semi_join()`，保存全部三方时间，并取最大值。输入准备、分享、输出揭示和校验不计入算子时间。

调用返回后立刻保存计时，即使后续输出校验失败也保留。校验逐方对比完整行多重集，包括重复行和零占位行，忽略结果行顺序。三方输出哈希相同时复用对比结论。失败状态附简短原因，`validation.json` 保存差异计数与前 20 个缺失/多余元组样例，完整输出保存在 `actual.i64`。

保持现有生产算子源码，不修复 `bool2arith` 或改变 semi-join 的 payload 选择。当前 `semi_join()` 从 augment 后的 other 区域第 0 列取左 payload，在 `(1,2)` 时可能取到填充零列；这类输出照实校验、保留耗时并加备注。此说明是实现检查发现的问题，不替代逐点实测结果。

三方进程逐点启动、完成后清理；使用与 oblivious join 相同的 `/tmp/feddb-q0-schema-mpc.lock` 和端口占用检查，避免并发测试干扰。单点上限 4 小时，不额外添加地址空间限制。执行失败和校验失败均继续后续点；无法确认进程清理时停止，避免污染后续计时。

## 文件和运行

| 文件 | 用途 |
| --- | --- |
| `semi_join_bench.cpp`、`CMakeLists.txt` | CSV 输入、单次计时、输出保存；独立目标 `semi_join_csv_bench` |
| `prepare.py`、`common.py` | 构建记录、复制并核对原输入、计算两种 M、冻结快照 |
| `run.py`、`report.py` | 三方启动、完整输出校验、状态及 CSV/Markdown 汇总 |
| `run_tmux.sh` | 启动后台任务，拒绝覆盖结果或重复测量 |
| `build.json`、`build.log` | 编译选项、源码/二进制哈希及构建日志 |
| `prepared/` | 独立保存输入、元数据、运行代码和二进制快照 |
| [results/results.md](results/results.md) | 自动更新的全点结果表 |
| [results/results.csv](results/results.csv) | 三方时间、基数、正确性状态和备注 |
| `results/first/runs/`、`results/second/runs/` | 三方日志、逐方 metrics、完整输出和校验记录 |
| `launcher.log` | 后台逐点进度 |

首次准备和启动，在本目录执行：

```bash
python3 prepare.py build
python3 prepare.py prepare
bash run_tmux.sh
```

查看后台进度：

```bash
tail -n 12 launcher.log
tmux attach -t feddb-semi-join-new-20261202
```

这些命令不会拟合模型。已有 `prepared/` 或 `results/` 时不覆盖，避免把重跑混入本轮单次结果。父目录的 `CMakeLists.txt` 仅增加本目录构建入口，历史 semi-join 代码、数据和模型保持原样。
