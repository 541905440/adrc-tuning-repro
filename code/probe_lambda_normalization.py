# -*- coding: utf-8 -*-
"""判决实验：fitness 中 u 项权重是否必须按 plant 输入增益 b 归一化。

命题
----
主结果用的 fitness 是

    J = IAE/(REF·T) + λ·U/CLIP        λ=0.05, REF=0.01, T=10, CLIP=2000

CLIP 是固定常数，与 plant 无关。但 U 的**物理价格**正比于 plant 输入增益 b：
b 大的对象，1 单位 u 换到的加速度更多，因此这 1 单位 u 更值钱。
两个 plant 用同一个 λ，等于用同一把尺子量不同单位的量 —— 被最小化的
不是同一个目标函数，最优解的排序在原则上就不可比。

可检验的推论
------------
若"λ 必须按 b 对齐"成立，则把 B 侧的 λ 从 0.05 调到物理等价的
λ'_B = λ_A·(b_B/b_A) = 0.05×3 = 0.15 之后，两 plant 上整定地形的排序
一致性应上升；朝反方向调（0.05/3≈0.0167）应下降。

判据（跑前写死）
----------------
方向性：
    ρ(λ_B=0.15) − ρ(λ_B=0.05) ≥ +0.10  且  ρ(λ_B=0.0167) < ρ(λ_B=0.05)
网格：
    扫 λ_B ∈ [0.005, 0.6]，若 ρ 的峰位对应 λ_B/λ_A ≈ b_B/b_A = 3，机制确认。
    峰位偏离 3 超过 2 倍，则"λ 未按 b 归一"不是不可比的主要来源。

做法
----
同一批 200 个 LHS 点（seed=2026，与 stage3 完全一致），在两 plant 上各算一次
仿真，取回 iae 与 U。之后任意 λ 只是这两项的线性组合，无需重跑仿真。
A 侧 λ 固定 0.05（基准不动），只调 B 侧。

用法：python probe_lambda_normalization.py
"""
import json
import math
import os
import sys
import time

import numpy as np

sys.path.insert(0, ".")
import adrc_model as m
import adrc_pipeline as ap

HERE = os.path.dirname(os.path.abspath(__file__))
REF = m.DEF["ref_amp"]
T_END = m.DEF["t_end"]
CLIP = m.DEF["clip"]
LAM_A = 0.05

PLANT_A = dict(a1p=2.0, a2p=3.0, b=1.0 / 15.0)
PLANT_B = dict(a1p=5.6569, a2p=8.0, b=0.2)
B_RATIO = PLANT_B["b"] / PLANT_A["b"]        # 3.0

N, SEED = 200, 2026
LAM_B_GRID = [0.005, 0.008, 0.012, 0.0167, 0.025, 0.035,
              0.05, 0.07, 0.10, 0.15, 0.22, 0.32, 0.45, 0.60]


def lhs(n, dim, rng):
    cut = (np.arange(n)[:, None] + rng.random((n, dim))) / n
    for j in range(dim):
        rng.shuffle(cut[:, j])
    return cut


def spear(x, y):
    """Spearman 秩相关（处理并列值）。"""
    def rk(a):
        a = np.asarray(a, float)
        o = np.argsort(np.argsort(a)).astype(float)
        _, inv, cnt = np.unique(a, return_inverse=True, return_counts=True)
        for k in np.where(cnt > 1)[0]:
            idx = np.where(inv == k)[0]
            o[idx] = o[idx].mean()
        return o
    rx, ry = rk(x), rk(y)
    rx -= rx.mean()
    ry -= ry.mean()
    den = math.sqrt(float((rx * rx).sum()) * float((ry * ry).sum()))
    return float((rx * ry).sum() / den) if den > 0 else float("nan")


def collect():
    """同一批 theta 在两 plant 上各跑一次，拿 iae 与 U。"""
    rng = np.random.default_rng(SEED)
    X = lhs(N, m.DIM, rng)
    rows, n_div = [], 0
    t0 = time.time()
    for i, x in enumerate(X):
        th = ap.decode(x)
        da = m.simulate(th, fal_mode="std", **PLANT_A)
        db = m.simulate(th, fal_mode="std", **PLANT_B)
        bad = any(d.get("diverge") or d.get("unstable") for d in (da, db))
        if bad or not all(math.isfinite(d.get(k, math.nan))
                          for d in (da, db) for k in ("iae", "u")):
            n_div += 1
            continue
        rows.append(dict(theta=list(map(float, th)),
                         iaeA=float(da["iae"]), uA=float(da["u"]),
                         iaeB=float(db["iae"]), uB=float(db["u"])))
        if (i + 1) % 25 == 0:
            el = time.time() - t0
            print("  %3d/%d  kept=%d  %.1fs  (%.2f s/pt)"
                  % (i + 1, N, len(rows), el, el / (i + 1)), flush=True)
    return rows, n_div


def main():
    print("=" * 70)
    print("lambda normalization probe   b_A=%.5f  b_B=%.3f  ratio=%.2f"
          % (PLANT_A["b"], PLANT_B["b"], B_RATIO))
    print("=" * 70)
    rows, n_div = collect()
    n = len(rows)
    print("[data] kept=%d  diverged/invalid=%d  of %d" % (n, n_div, N))
    if n < 50:
        print("[abort] 有效点太少，不下结论")
        return

    iaeA = np.array([r["iaeA"] for r in rows])
    uA = np.array([r["uA"] for r in rows])
    iaeB = np.array([r["iaeB"] for r in rows])
    uB = np.array([r["uB"] for r in rows])

    k_iae = 1.0 / (REF * T_END)
    k_u = 1.0 / CLIP

    JA = k_iae * iaeA + LAM_A * k_u * uA          # A 侧固定，基准不动
    rankA = np.argsort(np.argsort(JA))

    # ---- 网格：只调 B 侧 lambda ----
    curve = []
    for lam in LAM_B_GRID:
        JB = k_iae * iaeB + lam * k_u * uB
        rho = spear(JA, JB)
        iB = int(np.argmin(JB))
        topA = set(np.argsort(JA)[:10].tolist())
        topB = set(np.argsort(JB)[:10].tolist())
        curve.append(dict(lam=lam, rho=rho,
                          same_argmin=(iB == int(np.argmin(JA))),
                          top10=len(topA & topB),
                          rank_of_A_argmin=int(rankA[iB])))
    curve.sort(key=lambda c: c["lam"])

    print("\n[grid] A 侧 lambda 固定 %.4f；只扫 B 侧" % LAM_A)
    print("  %-8s %-8s %-7s %-6s %s" % ("lam_B", "ratio", "rho", "top10", "argmin同"))
    for c in curve:
        print("  %-8.4f %-8.2f %-7.4f %-6d %s"
              % (c["lam"], c["lam"] / LAM_A, c["rho"], c["top10"],
                 "是" if c["same_argmin"] else "否"))

    best = max(curve, key=lambda c: c["rho"])
    rho_orig = next(c["rho"] for c in curve if abs(c["lam"] - 0.05) < 1e-9)
    rho_phys = spear(JA, k_iae * iaeB + 0.05 * B_RATIO * k_u * uB)
    rho_anti = spear(JA, k_iae * iaeB + 0.05 / B_RATIO * k_u * uB)

    print("\n[verdict]")
    print("  rho(lam_B=0.05)          = %+.4f   (现状)" % rho_orig)
    print("  rho(lam_B=0.15)  = x3    = %+.4f   (物理对齐, 预测升)" % rho_phys)
    print("  rho(lam_B=0.0167) = /3   = %+.4f   (反向, 预测降)" % rho_anti)
    print("  delta_phys = %+.4f   delta_anti = %+.4f"
          % (rho_phys - rho_orig, rho_anti - rho_orig))
    print("  rho 峰位 lam_B = %.4f  ->  lam_B/lam_A = %.2f   (b 比 = %.2f)"
          % (best["lam"], best["lam"] / LAM_A, B_RATIO))

    up = (rho_phys - rho_orig) >= 0.10
    down = rho_anti < rho_orig
    peak_ratio = best["lam"] / LAM_A
    peak_ok = 1.0 / 2.0 <= peak_ratio / B_RATIO <= 2.0
    print("  方向性判据: 升 %s / 降 %s  -> %s"
          % ("✓" if up else "✗", "✓" if down else "✗",
             "通过" if (up and down) else "未通过"))
    print("  峰位判据: %.2f 倍 (目标 %.2f, 容差 2x) -> %s"
          % (peak_ratio, B_RATIO, "通过" if peak_ok else "未通过"))
    if up and down and peak_ok:
        concl = "机制确认：u 项权重未按 b 归一化是跨 plant 不可比的可测来源"
    elif up and down:
        concl = "方向确认但峰位偏离：b 不是唯一的价格因子，需再查"
    else:
        concl = "机制否：lambda 不按 b 归一并不能解释排序不可比"
    print("  结论: %s" % concl)

    out = dict(plantA=PLANT_A, plantB=PLANT_B, b_ratio=B_RATIO,
               n=n, n_diverged=n_div, lam_A=LAM_A, grid=curve,
               rho_orig=rho_orig, rho_phys=rho_phys, rho_anti=rho_anti,
               peak_lam=best["lam"], peak_ratio=peak_ratio,
               verdict=dict(up=bool(up), down=bool(down), peak_ok=bool(peak_ok),
                            conclusion=concl),
               rows=rows)
    p = os.path.join(HERE, "results", "probe_lambda_normalization.json")
    os.makedirs(os.path.dirname(p), exist_ok=True)
    with open(p, "w", encoding="utf-8") as f:
        json.dump(out, f, ensure_ascii=False, indent=1)
    print("\n[saved] %s" % p)


if __name__ == "__main__":
    main()
