# -*- coding: utf-8 -*-
"""A1 式约束型适应度：主指标（IAE/ITAE）+ 可行性硬约束。

A1 = 10.3934/jimo.2024166（2024, JIMO）：把目标写成
    「minimum IAE and ITAE, satisfying the constraints of desired stability margin
      and maximum sensitivity function value」

为什么必须换成约束式（Stage 0 的教训）：
    加权式 J = 0.6·RMS(acc) + 0.3·RMS(err) + 0.1·RMS(u) 在跟踪任务上让 u≡0 成为全局最优
    （0.0031，比最好的控制器好 50 倍），因为"不控制"躲开了 acc 与 u 两项。
    约束式则把"不控制"直接判为不可行：稳态误差 83% >> 2%。

与 A1 的差异（必须声明）：
    A1 的约束是频域量（稳定裕度、Ms）。本文实测这条路在本系统上不可行：
      · 解析线性化的离散谱半径在所有点上都是 1.0005 左右，
        一个稳定点（MID）与一个发差点（R01）只差 0.02%，无法区分（见 lin_check_discrete.py）；
      · 根源是 z3→u→y'' 的扰动补偿回路增益恰为 -1，离散化差一步时滞后
        产生刚度 Ts·β3·κ2 = 513 的高频模态，线性化把这个模态放大成"不稳定极点"。
      · 数值扫频每次评估额外 3–4 s（主仿真的 3 倍），不可用于优化。
    故改用**时间域可行性代理**：稳态误差、超调、控制量总变差、饱和率。
    其中 TV(u) 承担 Ms 的角色——两者度量的是同一件事：闭环对高频/模型误差的敏感程度。

约束（全部为"越小越好"的违反量）：
    g1 稳态精度   |yend − r|/r  ≤  eps_ss   （默认 0.02）
    g2 超调       ymax/r − 1    ≤  eps_os   （默认 0.20）
    g3 抖振       tvu_rate      ≤  eps_tv   （默认 0.125，由 60 点 LHS 的 p90 标定）
    g4 饱和       sat           ≤  eps_sat  （默认 0.05）
"""
import math

import adrc_model as m

REF = m.DEF["ref_amp"]
T_END = m.DEF["t_end"]
CLIP = m.DEF["clip"]

# 阈值：eps_tv 需由数据核定（见 calibrate_tv），其余为工程常用值
EPS = dict(ss=0.02, os=0.20, tv=0.125, sat=0.05)   # tv 由 60 点 LHS 的 p90 标定（std 模式 0.1442，paper 0.0923，取两者之间偏宽）

# 罚因子：仅当 feasibility_mode="penalty" 时使用
BIG_M = 1.0e3


def _raw(theta, **kw):
    d = m.simulate(theta, **kw)
    if d.get("diverge") or d.get("unstable"):
        return None, d
    e_iae = d["iae"] / (REF * T_END)      # 平均绝对误差 / 参考（无量纲）
    e_itae = d["itae"] / (REF * T_END ** 2 / 2.0)
    e_ise = math.sqrt(d["ise"] / T_END) / REF
    return dict(iae=e_iae, itae=e_itae, ise=e_ise), d


def evaluate(theta, metric="iae", eps=None, mode="paper", **kw):
    """返回主指标、各约束违反量、是否可行。"""
    e = dict(EPS)
    if eps:
        e.update(eps)
    M, d = _raw(theta, fal_mode=mode, **kw)
    if M is None:
        return dict(J=math.inf, feasible=False, diverge=True,
                    viol=[math.inf] * 4, cv=math.inf, raw=None,
                    metrics=None, detail=None)

    y_end = d.get("yend", float("nan"))
    y_max = d.get("ymax", float("nan"))
    tv = d.get("tvu_rate", float("nan"))

    g1 = abs(y_end - REF) / REF if math.isfinite(y_end) else math.inf
    g2 = max(0.0, y_max / REF - 1.0) if math.isfinite(y_max) else math.inf
    g3 = tv if math.isfinite(tv) else math.inf
    g4 = d["sat"]

    viol = [max(0.0, g1 - e["ss"]),
            max(0.0, g2 - e["os"]),
            max(0.0, g3 - e["tv"]),
            max(0.0, g4 - e["sat"])]
    cv = sum(v / max(t, 1e-12) for v, t in zip(viol, [e["ss"], e["os"], e["tv"], e["sat"]]))
    return dict(J=M[metric], feasible=(cv <= 0.0), viol=viol, cv=cv,
                metrics=M, raw=d,
                detail=dict(g1_ss=g1, g2_os=g2, g3_tv=g3, g4_sat=g4))


def score(theta, metric="iae", mode="paper", feasibility_mode="dominance", **kw):
    """给优化器用的标量。dominance 模式下用「可行性优先」的可加形式：

        不可行：J + BIG_M·(1 + cv)   —— 保证任何不可行解都劣于可行解，
                                       且不可行解之间按违反程度排序
        可行  ：J
    """
    r = evaluate(theta, metric=metric, mode=mode, **kw)
    if feasibility_mode == "penalty":
        return r["J"] + BIG_M * r["cv"]
    if r["feasible"]:
        return r["J"]
    return r["J"] + BIG_M * (1.0 + r["cv"]) + 1.0


def dominates(a, b):
    """约束支配（Deb 规则）：可行优先；都可行比目标；都不可行比违反量。"""
    if a["feasible"] and not b["feasible"]:
        return True
    if not a["feasible"] and b["feasible"]:
        return False
    if not a["feasible"] and not b["feasible"]:
        return a["cv"] < b["cv"]
    return a["J"] < b["J"]


def calibrate_tv(sample_theta, mode="paper", **kw):
    """在样本上统计 tvu_rate 分布，用于核定 eps_tv。"""
    vals = []
    for th in sample_theta:
        M, d = _raw(th, fal_mode=mode, **kw)
        if M is None:
            continue
        v = d.get("tvu_rate")
        if v and math.isfinite(v):
            vals.append(v)
    vals.sort()
    if not vals:
        return None
    n = len(vals)

    def q(p):
        return vals[min(n - 1, int(p * n))]
    return dict(n=n, p10=q(.10), p50=q(.50), p90=q(.90), p99=q(.99), max=vals[-1])


if __name__ == "__main__":
    import numpy as np
    import adrc_pipeline as ap

    print("=" * 78)
    print("约束式适应度自检：u≡0 必须被判为不可行")
    print("=" * 78)
    cases = [("u≡0", None), ("LB", ap.LB), ("UB", ap.UB),
             ("MID", ap.decode(np.full(m.DIM, 0.5)))]
    rng = np.random.default_rng(0)
    cases += [("R%02d" % i, ap.decode(rng.random(m.DIM))) for i in range(4)]

    print("%-5s %10s %10s %8s %8s %8s %8s  %s"
          % ("点", "IAE", "cv", "ss%", "超调%", "tvu", "sat%", "可行"))
    for tag, th in cases:
        if th is None:
            d = m.simulate(ap.LB, zero_control=True)
            g1 = abs(d["yend"] - REF) / REF
            print("%-5s %10s %10s %7.1f%% %7.1f%% %8.4f %7.1f%%  %s"
                  % (tag, "—", "—", 100 * g1, 0.0, d.get("tvu_rate", 0.0),
                     100 * d["sat"], "NO（无控制）"))
            continue
        r = evaluate(th)
        dd = r["detail"]
        if dd is None:
            print("%-5s %10s %10s %8s %8s %8s %8s  %s"
                  % (tag, "inf", "inf", "—", "—", "—", "—", "NO（失稳/发散）"))
            continue
        print("%-5s %10.4e %10.4f %7.1f%% %7.1f%% %8.4f %7.1f%%  %s"
              % (tag, r["J"], r["cv"], 100 * dd["g1_ss"], 100 * dd["g2_os"],
                 dd["g3_tv"], 100 * dd["g4_sat"],
                 "YES" if r["feasible"] else "NO(viol=%s)"
                 % ",".join(str(i + 1) for i, v in enumerate(r["viol"]) if v > 0)))
