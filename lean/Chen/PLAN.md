# Chen 1+2 形式化计划

目标是对每个偶数 N ≥ 4 证明 N = p + m，其中 p 是素数，m 是素数或两个**不同**素数的乘积。允许 4 = 2 + 2。最终保留的数学假设是所有正模数的本原 Dirichlet 特征满足 GRH。目标在 Lean 中名为 `Chen.ChenUnderGRH`。本轮证明了从下列四项输入推出目标的定理。[Lean 文件](Assembly.lean) · [原始目标](../../../targets_mini/chen_all_even/STATEMENT.md)

## 主定理的四项输入

记 L = log N。C(N) 数出所有合格的素数加数 p < N，每个 p 计一次。W(N) 对这些 p 求和，权重为 (log p)(p/N)(1 − p/N)。V_N(t) 取所有不整除 N 且 3 ≤ q ≤ t 的素数 q，将因子 1 − 1/(q−1) 相乘。三项解析输入各自以同一个 `DirichletGRH` 为前提，只量化 N ≥ 4 的偶数。

| Lean 输入 | 范围 | 需要证明的引理及来源 |
|---|---|---|
| `FiniteGoldbach` | 4 ≤ N < 4·10¹⁸ | 给出两个素数及其和为 N 的等式。原论文报告的计算包含上端点，主定理只取严格子区间。[Oliveira e Silva、Herzog、Pardi，Math. Comp. 83 (2014), 2033–2060](https://doi.org/10.1090/S0025-5718-2013-02787-1) |
| `Round3Bound` | 42.83 ≤ L ≤ 120 | W(N) > (115238443/10¹²)(N/6)V_N(N)。Round 3 报告 102 个闭区间，最小余量出现在 [119,120]。[Round 3](../../../targets_mini/chen_all_even/CODEX_ROUND3.md) · [复核与修正](../../../targets_mini/chen_all_even/REVIEW_of_CODEX_ROUND3.md) |
| `Round4Bound` | 120 ≤ L ≤ 475 | W(N) > (497144637/10¹²)(N/6)V_N(N)。Round 4 草稿报告 110 个闭区间，最小余量出现在 [142,144]。这份草稿给出了先前 (120,312.8) 缺口的推导。[Round 4](../../../targets_mini/chen_all_even/CODEX_ROUND4.md) |
| `P8Bound` | 475 ≤ L | C(N) > cN/L³，其中 c = 475·(14486/10⁷)·(7413/10000)/2。采用 P8 的单段 j = 6 版本。[P8 §§2、6 及单段端点表](../../../targets_mini/chen_all_even/CODEX_P8.md) |

**低、中段的归一化。** 每个原始面板以 (N/6)V_N(z) 为单位。证明该面板的 ⌊z⌋ ≤ N 后，已证的 `WeightBound.of_cut_le` 即给出表中统一的形式，无需计算 V_N(N)。将普通序列的有符号下界用于 W(N) 之前，必须扣除素数幂、单位补数、平方和多余三因子。把其余合格素数放回总和时，每项权重非负。

**高段的归一化。** P8 给出 C(N)/Θ ≥ K₆(L)，其中 Θ = U_N N/(2L²)，U_N > 7413/10000。475 处的下界为 K₆(475) > 14486/10⁷。单调传播的是 L K₆(L)，由此得到 K₆(L) > 475·(14486/10⁷)/L。表中的分母因此是 L³。

**P9 和 P6 的位置。** `round3Bound_of_p9_and_tail` 可由 P9 四个原始面板的下界及 [60,120] 的 Round 3 下界构造 `Round3Bound`。其切点为 42.83、47、51.25、55.5、60。P6 自 827.473721 起，使用不同的 Θ 和平均 Rosser 权比较。所选 P8 的 475 交点使用确定性整数模数递推，也省去了 468.438103 起点需要的第二种小导子估计。[P9](../../../targets_mini/chen_all_even/CODEX_P9.md) · [P6](../../../targets_mini/chen_all_even/CODEX_P6.md) · [P8](../../../targets_mini/chen_all_even/CODEX_P8.md)

## 已安装 Mathlib 的边界

项目锁定 Lean 和 Mathlib **v4.36.0**，Mathlib 提交为 `fc4f59e577feb1a4956671bc04ac18aaaf8cd842`。Context7 对本原特征及延拓接口的版本查询未返回文档。下表以项目内该提交的源码为准，右栏列出此次检索未找到可直接调用的完整引理。

| 主题 | 可复用的声明 | 本路线待补 |
|---|---|---|
| Dirichlet 特征 | `IsPrimitive`、`conductor`、`primitiveCharacter`、`changeLevel_primitiveCharacter`，以及正交性 `sum_char_inv_mul_char_eq`。[Basic](../../.lake/packages/mathlib/Mathlib/NumberTheory/DirichletCharacter/Basic.lean) · [Orthogonality](../../.lake/packages/mathlib/Mathlib/NumberTheory/DirichletCharacter/Orthogonality.lean) | 按本原导子归并的有符号系数、删素前后的投影与带权二阶矩。 |
| 解析延拓与零点 | `DirichletCharacter.LFunction`、`LFunction_modOne_eq`、`IsPrimitive.completedLFunction_one_sub`、`LFunction_ne_zero_of_one_le_re`、`LFunction_eq_zero_iff_of_re_nonpos`。本轮另证 `DirichletGRH.riemannHypothesis`。[延拓](../../.lake/packages/mathlib/Mathlib/NumberTheory/LSeries/DirichletContinuation.lean) · [非消失](../../.lake/packages/mathlib/Mathlib/NumberTheory/LSeries/Nonvanishing.lean) | 带显式常数的零点计数、对数导数估计、移线留数和两类 Mellin 核的误差。 |
| 筛法 | `BoundingSieve`、`SelbergSieve`、`BoundingSieve.siftedSum_le_mainSum_errSum_of_upperMoebius`、`BoundingSieve.upperMoebius_lambdaSquared`，以及有限容斥。[Selberg 筛](../../.lake/packages/mathlib/Mathlib/NumberTheory/SelbergSieve.lean) · [容斥](../../.lake/packages/mathlib/Mathlib/Combinatorics/Enumerative/InclusionExclusion.lean) | Round 3/4 有符号下界、分组 Buchstab 递推、切换序列的 Selberg 权一阶矩、P8 的线性筛比较和乘法大筛。 |
| 素数计数 | `Nat.primeCounting` 计算 π(n)。`Nat.isEquivalent_primeCounting` 和等差数列版本给出渐近式。另有 Abel 分部求和。[计数](../../.lake/packages/mathlib/Mathlib/NumberTheory/PrimeCounting.lean) · [弱 PNT](../../.lake/packages/mathlib/Mathlib/NumberTheory/LSeries/WeakPNT.lean) · [Abel 求和](../../.lake/packages/mathlib/Mathlib/NumberTheory/AbelSummation.lean) | 在指定阈值生效的 Schoenfeld 误差、Lee–Nosal 的素数倒数和乘积误差、含模数依赖的等差数列显式估计。 |
| 显式 Chebyshev 界 | `Chebyshev.theta_le_log4_mul_x` 给出 θ(x) ≤ x log 4，`psi_sub_theta_le` 在 x ≥ 1 时给出 ψ(x) − θ(x) ≤ 2√x log x。另有 `psi_le`、`primeCounting_eq_theta_div_log_add_integral`。[Chebyshev](../../.lake/packages/mathlib/Mathlib/NumberTheory/Chebyshev.lean) | 面板需要 RH 下相对 x 的双侧误差、指定阈值以及端点的取整控制。 |

## 证明顺序与规模

以下按有经验的 Lean 数论开发者的净人周粗估。每项以 Lean 内核可检查的引理为验收标准；草稿中的计算报告提供参数和候选证书。

| 工作包 | 可验收的引理 | 人周 |
|---|---|---:|
| 1. 点态筛与平方自由条件 | 对每个不合格补数证明净权重非正。分别处理单位、重复素因子、单中素数三元组及全大素数三元组，推出有序求和的 1/4、1/6 系数。 | 4–10 |
| 2. GRH 显式公式 | 从延拓与函数方程推得有常数的零点和、截尾、移线及删除非本原素数幂链的费用。分别建立二次平滑核与 P8 三角权之差的等差数列界。 | 24–60 |
| 3. 显式素数输入 | 从模 1 的 RH 推出所需的 θ、π、倒数和及 Mertens 乘积界，证明小素数段和解析尾界在相同端点拼接。 | 16–40 |
| 4. 普通筛 | Round 3 的逐素数递推与 q 整除 N 的分支。Round 4 的整箱递推、深度 6 截断和越界子状态。P8 的有限头部、整数模数上限、线性筛函数与光滑模数计数。 | 14–36 |
| 5. 切换筛 | Round 3 的素数卷积与本原投影。Round 4 的 Selberg 平方、分母下界与第一绝对矩。P8 的乘法大筛、矩形分块、j = 6 的导子估计及边界导数修正。 | 18–45 |
| 6. 数值证书 | 用有理上下界验证对数、指数、积分余项与定向舍入，证明有限素数表完备。逐一推出 102 和 110 个闭面板的不等式。P8 另有 16 个头部子集、65 个头部区间及 10⁸ 以下的素数计算。 | 12–30 |
| 7. 实例化与复核 | 由面板的符号化误差和端点控制得出统一余量，核对归一化与 P8 的半线单调性，实例化三项解析输入。 | 4–12 |

合计 **92–233 人周**，约 2–4.5 个全职人年。估计假定草稿推导经复核可用，且三段能共享解析引理。如果复核发现数学缺口，补证工期尚无法估计。消去 `FiniteGoldbach` 的工作另计。其范围有近 2·10¹⁸ 个偶数，应先取得可重建分块覆盖与素性证明的数据，再估算压缩证书大小、核查吞吐与机器时间。引用论文仍会在 Lean 签名中留下该参数。
