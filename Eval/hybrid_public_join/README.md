# Public / Hybrid Join & Semi-Join 独立算子评测与 Cost Model

本目录用于在 `h1` / `h2` / `h3`（HTB 10 Gbit/s，netem 400 µs）三方环境下，严格按照 `/root/pii_feddb/src/physical/ExpandComposite.cpp` 的物理展开逻辑，独立测量并拟合以下 4 种跨方算子的代价模型：

- `public_join` (`PublicJoin`)
- `public_semijoin` (`PublicSemiJoin`)
- `hybrid_join` (`HybridJoin`)
- `hybrid_semijoin` (`HybridSemiJoin`)

## 代码流程与计时口径

1. **核心基准程序**：
   - `hybrid_public_bench.cpp`：复用 `pii_feddb/src/backend/aby3/runtime/feddb_runtime.h` 与 `aby3-Feddb-Core`（`shuffle`、`oblivious_idx_select`）。
   - `plain_match.h` / `plain_match.cpp`：独立编译单元，直接 `#include "plainLib.cpp"` 执行 role 0 本地明文 `index + join/semi_join + project`。
2. **输入与排除项**：
   - 复用 `/root/pii_feddb/third_party/aby3/Eval/semi-join/new/prepared_augment_20261202/` 中全部 63 个 `(1,2)` 列宽测试点（`left_cols=2, right_cols=3`）。
   - 读 CSV、三方建网（`basic_setup`）、输入秘密分享（`share_table`）、最终全表 `revealAll` 与写盘 `actual.i64` 均在计时窗口之外。
3. **算子内部三阶段打点**（每次 repetition 前经 `barrier(rt)` 同步，无额外人工 barrier）：
   - **Phase 1 (MPC)**：`Hybrid*` 执行 `shuffle(left, 2)` + `shuffle(right, 3)`（`HybridSemiJoin` 严格遵循 `ExpandComposite.cpp:99` 洗完整 3 列右表并单记 `shuffle_right_ms`）；随后 4 种算子均执行 `open_mixed(target=0)` 打开左右连接键（单记 `open_keys_ms`）。
   - **Phase 2 (Local Match, role 0)**：role 0 将打开的键送入 `plainLib.cpp` 执行本地哈希连接/半连接（单记 `local_match_ms`、`local_convert_ms`），并广播匹配行数 `M`（role 1/2 等待记 `wait_local_ms`）。
   - **Phase 3 (MPC)**：
     - `Public*`：`mixed_public_gather` 恢复左表（及右表 payload）。
     - `Hybrid*`：`close_mixed` 秘密分享匹配下标 -> `oblivious_idx_select` 恢复左表（及右表）-> 输出 `shuffle`。
4. **重复次数与聚合**：
   - `public_join` / `public_semijoin`：`warmup=0, repeats=5`，每轮取三方最大 `total_op_ms`，再取 5 轮中位数。
   - `hybrid_join` / `hybrid_semijoin`：`warmup=0, repeats=1`，取三方最大 `total_op_ms`。
5. **正确性校验**：每项实测在 3 个参与方均导出 `actual.i64`，由 `run.py` 与明文全量精确 multiset 比对（Join 校验 4 列、SemiJoin 校验紧凑 `semi_M` 行 2 列）。

## 完整复现步骤

```bash
cd /root/pii_feddb/third_party/aby3/Eval/hybrid_public_join

# 1. 编译二进制并冻结 63 个 (1,2) 列宽测试输入（若已编译可加 --no-build）
/usr/bin/python3.12 prepare.py --outdir prepared_20261203

# 2. 校验冻结快照与输入完整性（不启动 MPC）
/usr/bin/python3.12 prepared_20261203/snapshot/run.py run --prepared prepared_20261203

# 3. 在 tmux 后台执行全量 63 点 × 4 算子实测，并在完成后自动拟合 cost model
bash run_tmux.sh hpj_eval_20261203 "$PWD/prepared_20261203" "$PWD/results_20261203"

# 4. 仅重新执行离线拟合与绘图（可选）
/usr/bin/python3.12 fit_cost_models.py --results results_20261203

# 5. 使用零依赖脚本预测单点耗时（示例）
/usr/bin/python3.12 estimate_cost.py --op hybrid_join --L 10000 --R 10000 --M 1000
```
