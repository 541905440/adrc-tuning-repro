# -*- coding: utf-8 -*-
"""中立（留出）评价准则。

为什么需要它
------------
主实验的外部准则是「A1 归一化下的 IAE 加四条可行性标志」，而 A1 这一格的适应度
就是「同一组约束下最小化 IAE」。对 A1 格的 60 次运行，等于用它正在被优化的量给它
打分，主效应 η²(B) 里因此含一块定义性成分（模拟审稿 R1-M2 / R2-M3）。

这里定义的评价准则满足两条：
  1. **不是任何一格的优化目标**。场景换了：参考是两段阶梯（第二段 0.014，未见），
     扰动换到 t=4 且取负号（调参时是 t=5 正号），时长 12 s（调参时 10 s）。
  2. **对所有运行同一口径**。不做逐格归一化，不加可行性门，不发可行性标志，
     算完只有一列数。
  3. 附带模型失配。gain 把对象增益乘一个系数而不改控制器里的 b0，
     因此 gain≠1 就是失配，衡量的是"这个解在多大程度上依赖标称模型"。

三个变体在主分析前就定死，不做事后挑选：
  N0  标称对象（只换激励）
  N+  对象增益 +20%
  N-  对象增益 -20%
"""
import math

import adrc_model as m

T_END = 12.0                  # 调参用 10 s
REF_TAB = [(1.0, 0.01), (6.0, 0.014)]
DIST_TAB = [(4.0, -0.004)]
REF_SCALE = 0.014             # 归一化用的参考幅值（两段里较大的那段）
FAL_MODE = "std"              # 主实验只跑了 std 一个水平（见 D2）

VARIANTS = (("N0", 1.00), ("N+", 1.20), ("N-", 0.80))

# 发散时给的值。只用于分位数层面的稳健统计，不参与 log 分解（分解里按缺失处理）。
DIVERGE_J = 1.0e3


def evaluate(theta, gain):
    """返回 dict(j=归一化 IAE, ise=归一化 ISE, diverged=bool)。"""
    d = m.simulate(theta, ref_tab=REF_TAB, dist_tab=DIST_TAB, t_end=T_END,
                   gain=gain, fal_mode=FAL_MODE)
    if d.get("diverge") or d.get("unstable") or not math.isfinite(float(d.get("iae", float("nan")))):
        return dict(j=DIVERGE_J, ise=DIVERGE_J, diverged=True)
    return dict(j=float(d["iae"]) / (REF_SCALE * T_END),
                ise=math.sqrt(float(d["ise"]) / T_END) / REF_SCALE,
                diverged=False)


def evaluate_all(theta):
    return {name: evaluate(theta, g) for name, g in VARIANTS}


def scenario_card():
    """写进稿件/日志的场景说明，避免两处口径漂移。"""
    return dict(t_end=T_END, ref_tab=REF_TAB, dist_tab=DIST_TAB,
                fal_mode=FAL_MODE, variants=dict(VARIANTS))
