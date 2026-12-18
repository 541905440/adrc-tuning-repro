# Stage 14 预注册（2026-12-17，运行前写死）

## 动机

第七轮三位审稿人各自指出同一证据缺口：

- R1-M1：Fit 的两个水平是“错配指标 vs 准则本身”，η²(Fit)≈0.977 接近操作检验；需要两个都合理的跟踪目标交叉。
- R2-M2：fitness design 只有两个 scoring 水平，第二个 fitness 是病态移植指数； generality 未检验。
- R2-M3：held-out 与非 IAE 检验只对 240 个终解重新打分，未以该准则重新优化，只能测 ranking robustness。

不改主张、不降级。补一组重优化实验正面进攻。

## 设计（运行前固定）

- 对象 plant A，控制器与盒约束与 §6 factorial 完全相同；`fal_mode="std"`，`pop=20`，`iters=20`，每 run 400 次评价，5 算法 × 12 seed = 60 runs。
- 新增第三个 scoring 水平 H。H 的目标是在**留出场景**（`neutral_criterion` 的 N0，两段阶梯、t=4 负扰动、12 s）上最小化同一个归一化 IAE，并以与 A1 相同的四个时间域可行性代理（稳态误差 ≤0.02、超调 ≤0.20、TV(u) ≤0.125、饱和 ≤0.05）作 Deb 型可行性支配。场景参数在优化前固定，不做事后挑选。
- 与既有 F0（移植加权指数）和 A1（标称场景约束 IAE）合并为 5 × 3 × 12 平衡 factorial。三水平共享同一评价口径 `log10(J_ext)`（标称场景 A1 归一化 IAE），因此与 Table 9 的 120-run factorial 可直接对照；H 的优化目标不是该评价量，H 单元不存在 A1 单元那种定义性循环。
- 每个 H 终解另存 theta，并在三个留出变体 N0、N+、N-（`neutral_criterion.evaluate_all`）上重新评价，用于检查 H 单元内部排名稳健性。

## 预注册判据

- H1：在 5 × 3 × 12 上 η²(Fit) > η²(Alg)，且 η²(Fit) 不小于 0.5。
- H2：H 单元内 η²(Alg) > 0.10（算法仍是强条件效应），即 pooled 小值仍是 cell 抵消而非算法无作用。
- H3：H 单元在 N0 / N+ / N- 三个留出变体上的 η²(Alg) 与在 J_ext 上的 η²(Alg) 同号且量级接近（比值在 0.5–2 之间），说明重优化后的结构不是单一评价量产物。

任一条不成立照实报告，不修改判据、不挑变体。

## 输出

`results/stage14_rows.jsonl`、`results/stage14_neutral_refit.json`、`results/stage14_analysis.json`。
