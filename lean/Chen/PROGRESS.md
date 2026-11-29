# Chen 形式化进度 · 2026-11-29

**已完成本轮脚手架。** `Chen.chen_all_even_of_bounds` 将有限 Goldbach 输入和三个分段下界组合成目标。文件末尾的类型检查确认，给足四项输入后所得项的类型恰为 `Chen.ChenUnderGRH`。只假设 GRH 的全偶数定理仍待完成。[Assembly.lean](Assembly.lean)

## 已由 Lean 检查

- `P2` 明确要求两个素因子不同。`DirichletGRH` 量化所有正模数的本原特征，使用解析延拓的 L 函数及开临界带。`DirichletGRH.riemannHypothesis` 用模 1 特征推出 Mathlib 自带的 RH 表述。
- `represented_of_count_pos`、`represented_of_weight_pos` 从实际计数或实际二次权重的正性提取合格加数。`sieveVolume_pos`、`sieveVolume_antitone` 和 `WeightBound.of_cut_le` 处理各面板的归一化。
- `finite_overlap` 利用 log 2、log 5 的有理下界严格证明 4283/100 < log(4·10¹⁸)。N = 4·10¹⁸ 走解析分支。`log_range_cover` 给出 [42.83,120]、[120,475]、[475,∞) 的完整覆盖。
- `round3Bound_of_p9_and_tail` 核对 P9 的四个闭面板、各面板的原始有理余量及 [60,120] 的接点，可作为构造低段输入的另一条路径。

## 尚需消去的假设

| 输入 | 当前证据 | 解除条件 |
|---|---|---|
| `FiniteGoldbach` | 外部论文的有限计算，本轮按要求引用。[论文](https://doi.org/10.1090/S0025-5718-2013-02787-1) | 给出覆盖所用严格子区间的 Lean 可检查证明。 |
| `Round3Bound` | 低段草稿与本地复核报告，102 个面板；也可用 P9 负责前四个低段面板。[Round 3](../../../targets_mini/chen_all_even/CODEX_ROUND3.md) · [P9](../../../targets_mini/chen_all_even/CODEX_P9.md) | 证明普通筛、切换筛及面板误差，导出 W(N) 的统一下界。 |
| `Round4Bound` | 工作期间新增的草稿报告 110 个面板连接 120 与 475，最小余量在 [142,144]。[Round 4](../../../targets_mini/chen_all_even/CODEX_ROUND4.md) | 形式化分组 Buchstab 递推和 Selberg 平方，核验各面板的上下界与接点。 |
| `P8Bound` | P8 草稿的 475 单段端点，选 j = 6。[P8](../../../targets_mini/chen_all_even/CODEX_P8.md) | 证明归一化计数界、L K₆(L) 的单调性、475 处余量及 U_N 的下界。 |

三个解析输入的数值来自各自草稿。本轮核对了它们在 Lean 签名中的单位和用法，草稿所述程序与外部有限计算均未在本轮重放。各输入的精确式子、Mathlib 调查和工期估算见 [PLAN.md](PLAN.md)。

## 下一次可独立完成的步骤

1. 从共有的普通筛开始。在 `LeanProofs/Chen` 内定义对有限支撑 t < N 的加权和 S(P,d)，约束 d ∣ (N−t) 且集合 P 内的素数均不整除 N−t。
2. 对 q 为素数、q ∉ P、q 与 d 互素的情形，将原和按 q ∣ (N−t) 分为两部分，证明 S(P∪{q},d) = S(P,d) − S(P,dq)。再证当 q ∣ N 且只保留与 N 互素的 t 时，子项 S(P,dq) 为零。这是 Round 3、Round 4 共有的递推和删素分支。
3. 以该引理的单文件检查和公理输出作为下一次检查点。随后才能在递推上加入有符号上下误差和越界子状态。

## 本轮单文件检查

在项目根目录执行以下命令，退出码为 0，无警告。

```sh
PATH=<local-path> lake env lean LeanProofs/Chen/Assembly.lean
```

文件最后的 `#print axioms Chen.chen_all_even_of_bounds` 输出如下。GRH 和四项输入是定理的显式参数，公理输出列出证明项用到的基础公理。

```text
'Chen.chen_all_even_of_bounds' depends on axioms: [propext, Classical.choice, Quot.sound]
```
