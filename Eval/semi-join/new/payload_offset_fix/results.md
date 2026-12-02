# Semi-join payload 列偏移修复回归

仅验证修复：各点单次调用，三方完整行多重集校验。原 104 次计时和冻结二进制不改写。

| 测试点 | other 左/右 | L | R | semi_M | 状态 |
| --- | --- | --- | --- | --- | --- |
| b1_input_100_100_other11 | 1/1 | 100 | 100 | 100 | passed |
| b1_input_100_100_other12 | 1/2 | 100 | 100 | 100 | passed |
| reference_01_symmetric | 1/2 | 2 | 2 | 1 | passed |
| reference_18_explosion_pow2 | 1/2 | 32 | 32 | 32 | passed |

覆盖等宽对照、右表多一列、未匹配行归零、重复左键和 key=0。

源码改动：[change.patch](change.patch)；逐点证据：[results.json](results.json) 和 `runs/`。
