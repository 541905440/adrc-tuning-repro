# -*- coding: utf-8 -*-
"""
probe_rho.py — 残余自由度是否就是 ρ = 3(a1−1) − 2(a2−1)
=========================================================
代数（不依赖拟合）
------------------
a 在两处进入闭环：
  控制律  u0 = b11·fal(e1,a1,δ) + b12·fal(e2,a2,δ)，小误差区等效增益 b·κ，κ=δ^(a−1)
  观测器  z2 通道增益 b2·κ1 = 3w0²·κ1，z3 通道增益 b3·κ2 = w0³·κ2

控制律：两个 a 对应两个自由系数 b11,b12 → 可精确吸收（probe_channel 已验证 ΔJ≡0）。
观测器：要用单一 w0' 同时替代两个 κ，需
        3w0'^2 = 3w0²κ1  ⇒ w0' = w0·κ1^(1/2)
        w0'^3  = w0³κ2   ⇒ w0' = w0·κ2^(1/3)
  相容当且仅当 3(a1−1) = 2(a2−1)。偏离这个面就留下一个不可吸收方向。

记 u = a1−1, v = a2−1，取正交基（(3,−2)·(2,3)=0）
        ρ  = (3u − 2v)/√13     不可吸收方向（偏离即残留）
        p2 = (2u + 3v)/√13     可吸收方向（与 w0 冗余）
用 (ρ, p2) 取代 (a1, a2) 作为回归量，预测：

  P1  ρ 在 g 坐标下显著，p2 不显著（被 ln w0 吸收）
  P2  在 b 坐标下两者都显著（κ 未剥离，a 的整体效应还在）
  P3  加入 ln w0 会改变 a 的 |t|，此前 §5.3 的模型遗漏了 w0

用法
    python probe_rho.py
输出
    results/probe_rho.json
"""
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

SQ = 13.0 ** 0.5


def ols(X, y):
    X = np.column_stack([np.ones(len(y))] + [np.asarray(c, float) for c in X])
    beta, *_ = np.linalg.lstsq(X, y, rcond=None)
    r = y - X @ beta
    dof = len(y) - X.shape[1]
    s2 = (r @ r) / dof
    se = np.sqrt(np.diag(s2 * np.linalg.inv(X.T @ X)))
    t = beta / se
    r2 = 1.0 - (r @ r) / ((y - y.mean()) @ (y - y.mean()))
    return beta, t, r2


def main():
    d = json.load(open(os.path.join(HERE, "results", "stage3_fal.json"),
                       encoding="utf-8"))["std"]
    pts = [p for p in d["points"] if p.get("J") and np.isfinite(p["J"])]
    th = np.array([p["theta"] for p in pts], float)
    y = np.log(np.array([p["J"] for p in pts], float))
    w0, b11, b12 = th[:, 2], th[:, 3], th[:, 4]
    a1, a2, sd = th[:, 6], th[:, 7], th[:, 8]

    k1, k2 = sd ** (a1 - 1.0), sd ** (a2 - 1.0)
    g11, g12 = b11 * k1, b12 * k2
    u, v = a1 - 1.0, a2 - 1.0
    rho = (3.0 * u - 2.0 * v) / SQ
    p2 = (2.0 * u + 3.0 * v) / SQ
    ln = np.log

    out = dict(n=len(y), rho_span=[float(rho.min()), float(rho.max())],
               rho_sd=float(rho.std()), p2_sd=float(p2.std()))

    print("n=%d   ρ∈[%.3f, %.3f] σ=%.3f | p2 σ=%.3f | ln w0 σ=%.3f\n"
          % (len(y), rho.min(), rho.max(), rho.std(), p2.std(), ln(w0).std()))

    for tag, (u1, u2) in (("coefficient", (ln(b11), ln(b12))),
                          ("gain", (ln(g11), ln(g12)))):
        print("[%s 坐标]" % tag)
        r = {}
        # M0: 与 §5.3 同（无 w0）
        _, t0, r20 = ols([u1, u2, a1, a2, ln(sd)], y)
        # M1: + ln w0
        _, t1, r21 = ols([u1, u2, ln(w0), a1, a2, ln(sd)], y)
        # M2: + ln w0，(a1,a2) → (ρ, p2)
        _, t2, r22 = ols([u1, u2, ln(w0), rho, p2, ln(sd)], y)
        r.update(m0=dict(a1=float(t0[4]), a2=float(t0[5]), r2=float(r20)),
                 m1=dict(w0=float(t1[4]), a1=float(t1[5]), a2=float(t1[6]),
                         r2=float(r21)),
                 m2=dict(w0=float(t2[4]), rho=float(t2[5]), p2=float(t2[6]),
                         r2=float(r22)))
        out[tag] = r

        print("   M0 无 w0 : |t(a1)|=%5.2f |t(a2)|=%5.2f            R²=%.4f"
              % (abs(t0[4]), abs(t0[5]), r20))
        print("   M1 +w0   : |t(w0)|=%5.2f |t(a1)|=%5.2f |t(a2)|=%5.2f  R²=%.4f"
              % (abs(t1[4]), abs(t1[5]), abs(t1[6]), r21))
        print("   M2 ρ/p2  : |t(w0)|=%5.2f |t(ρ)|=%5.2f  |t(p2)|=%5.2f  R²=%.4f"
              % (abs(t2[4]), abs(t2[5]), abs(t2[6]), r22))
        print()

    with open(os.path.join(HERE, "results", "probe_rho.json"), "w",
              encoding="utf-8") as fh:
        json.dump(out, fh, ensure_ascii=False, indent=1)
    print("已写入 results/probe_rho.json")


if __name__ == "__main__":
    main()
