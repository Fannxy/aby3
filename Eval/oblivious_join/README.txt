当前综合模型：59 个 (1,2) 有效点

整合结果：join_batches_results_20261202/join_results.md，已合入18–22构造补测。
最新模型：cost_model/cost_model.json；模型报告：cost_model/report.md；逐点预测：cost_model/predictions.csv。
仅用当前同一二进制的59个(1,2)通过点：第一批41、原q0 13、膨胀5。
校验失败、(1,1)对照、旧版本41点和截图不混入拟合。
调用入口：join_combined_cost_model.py::estimate_oblivious_join_ms(L,R,M)，返回毫秒。
拟合平均相对误差2.551%，五折交叉验证3.703%；最小点(2,2,1)留出误差52.802%。
case_id中的holdout是历史命名，本次59点均参与最终拟合，另以五折留出预测评估误差。
原oblivious_join_cost_model.py及oblivious_join_results/cost_model.json仍为旧(1,1)历史模型。

以下保留原测量阶段的说明；其中“不拟合模型”指当时后台测量任务，现已完成离线拟合。

Oblivious join 两批复测与列宽对比

当前任务已获用户授权在 tmux 后台执行；不拟合模型。
会话：feddb-join-batches-20261202
总日志：join_batches_results_20261202.launcher.log
实时状态：join_batches_results_20261202/status.json
全点汇总：join_batches_results_20261202/all_points.html（运行时每 30 秒刷新）
          join_batches_results_20261202/all_points.csv
          join_batches_results_20261202/all_points.txt

测试范围
- 新第一批：41 个原始点，保留 L/R/M、原键顺序、原 payload。
  每点用同一当前二进制测 (left_other,right_other)=(1,1) 与 (1,2)，共 82 次。
  新增右侧列为 1..5，使用独立 mt19937_64(seed XOR 0x9e3779b97f4a7c15)。
  两个原始 shuffle 完成后才生成新增列；原有列不变。
  这仅统一 q0 的列宽，不把原第一批分布改成 q0 随机键分布。
  每点交替先测哪种列宽，降低顺序偏差；0 次预热、1 次正式测量。
  单次差值含噪声；旧历史均值为 1 次预热 + 5 次正式测量，单独列出。
- 新第二批：原 q0 schema 22 项，其中 17 可测、4 因非 pow2 跳过 MPC、1 缺 schema。
  使用上次已确认、原 generate_data.py seed=42 生成的 CSV，逐字节校验后迁入新输入目录。
  不修改键来凑 M；不恢复已排除的 11 个 public-only 点。
  缺 schema 的 reference_18 保留 L=32/R=32 和历史 M=338；实际 M、时间留空。
  不用其他当前 schema 替代它。

运行与校验
- 两批串行执行，同一点三方 h1/h2/h3 同时运行；共 99 次正式 join。
- 第一批与第二批共用 q0_schema_bench 的同一二进制，生产算子没有在本轮修改。
- 只计 join() 调用，取三方最大耗时；读取/分享/barrier/揭示/校验均在计时外。
- 完整检查输出所有列的多重集和重复次数。失败时间保留在原始记录中，
  全点表保留完整调用耗时，包括校验失败点，正确性状态单独保留。
  配对差值仍仅在两组正确性均通过时填写。Markdown/CSV/HTML 由报告进程同步更新。
- 不新增内存限制，记录网络、ulimit/cgroup、每方资源、三方耗时和校验差异。
- 超时默认 14400 秒；只终止本驱动启动的进程组；普通单点失败后继续。
- first/results.csv、second/results.csv 与相应 runs/ 保存两批各自结果。
- 不包含拟合入口；旧第一批既有 cost_model 留作历史，不生成新模型。

保留的目录与文件
oblivious_join_results/       旧第一批完整结果、日志和原有模型；本轮未改动原文件。
  source_evidence/           从旧快照中保留下来的、与旧第一批哈希一致的三个核心源码。
                            当时的 benchmark 源文件/二进制精确版本未找到，不声称已完整恢复。
oblivious_join_bench.cpp/.sh  旧第一批合成测试入口（保留已有版本，供追溯）。
oblivious_join_run.py         旧第一批驱动。
oblivious_join_cases.csv      旧第一批配置。
oblivious_join_cost_model.py  旧第一批已有拟合代码，本次不调用。
join_batches_prepared_20261202/  新两批输入、清单、冻结源码和二进制。
  cleanup.json               用户要求的旧测试清理记录及旧第一批文件哈希。
  offline_checks.log         本轮 8 项离线检查结果；timeout 是清理逻辑的预期测试分支。
join_batches_results_20261202/   新两批结果与自动汇总表。

当前代码
baseline_export.cpp / bin/baseline_export     复现第一批原 C++ 随机生成与打乱。
q0_schema_bench.cpp / bin/q0_schema_bench     2/2 或 2/3 列 CSV 计时入口。
q0_schema_prepare.py                          编译和 schema 输入生成工具。
join_batches_prepare.py                       合并已确认的两批输入，生成新冻结清单。
q0_schema_run.py                              逐点三方执行和完整校验。
join_batches_report.py                        每点结束后更新 63 行比较汇总表。
q0_schema_start_tmux.sh                       tmux 后台入口。
CMakeLists.txt、paths.py、input_policy.py     构建和保留的驱动依赖。

清理结果
旧第二批合成测试的代码、清单、日志、模型合并结果已删除。
旧 verify、smoke、correctness、initial_probe、padding regression 和旧方案副本已删除。
上次 q0 准备输入已在哈希检查后迁入新的两批输入目录；旧准备目录已删除。
原 /root/join_time_models.py 与原 q0 schema/生成器属于用户原始数据和代码，未删除。
运行中必要的输出正确性校验保留；没有将“删除 verify”解释为取消正确性检查。

查看进度
python3 -c 'import json; print(json.load(open("join_batches_results_20261202/status.json"))["coverage"])'
tail -f join_batches_results_20261202.launcher.log

重新运行须使用全新的结果目录，不复用或追加到已有计时记录：
bash q0_schema_start_tmux.sh SESSION join_batches_prepared_20261202 NEW_RUN_DIR


18–22 输出膨胀补测（2026-12-02）
用户授权构造替代输入，衡量 M 相对输入行数的膨胀成本。
入口：join_expansion.py；当前目录：expansion_18_22_20261202/。
tmux：feddb-join-expansion-18-22-20261202；总日志：expansion_18_22_20261202/launcher.log。
实时结果：expansion_18_22_20261202/expansion_results.txt（另有 CSV）。
18: L=R=32, 每键32次, M=1024；19: L=R=1024, 每键16次, M=16384；
20: L=R=1024, 每键64次, M=65536；21: L=R=2048, 每键16次, M=32768；
22: L=R=2048, 每键64次, M=131072。两侧频次均为2的幂。
19–22 只重构原 q0 键列并保留 payload；18 是新建输入。原历史状态不改写。
每点0预热、正式1次，三方完整结果校验，串行执行；不拟合模型。
