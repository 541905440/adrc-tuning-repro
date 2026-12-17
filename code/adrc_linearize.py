# -*- coding: utf-8 -*-
"""A1 所需的频域量：稳定裕度 PM、最大灵敏度 Ms、增益裕度 GM。

A1（10.3934/jimo.2024166）把目标函数写成「主指标 IAE/ITAE + 稳定裕度/Ms 硬约束」。
要照做，就必须能从参数 θ 算出这些量。ADRC 是非线性的，做法是小信号线性化：

  fal(e,a,δ) 在原点附近斜率 κ = fal'(0)
    - fal_mode="paper"（Eq.35 字面）：κ = 1/δ^(a−1) = δ^(1−a)      ← 线性区实为衰减
    - fal_mode="std"  （连续版）    ：κ = 1/δ^(1−a) = δ^(a−1)
  注意两者互为倒数；a=1 时同为 1。

闭环状态（忽略 TD，取 v1≈r、v2≈0）：
  x = [y, ẏ, z1, z2, z3, e2f]
  u = ( b11·κ1·(r−z1) − b12·κ2·z2 + b13·(−z2−e2f)/τ − z3 ) / b0

于是 T(s)=Y/R，S=1−T 可直接得 Ms=max|S(jω)|（无需反解 L，数值稳健）；
PM 需 L=T/S，在 |L|=1 处算，该点 |T|=0.5，数值同样安全。
GM 在 ∠L=−180° 处，|T|→1，数值不稳，故只作参考输出，不进约束。

用法：
  from adrc_linearize import freq_metrics
  mm = freq_metrics(theta, fal_mode="paper")   # -> dict(Ms, PM, GM, wc, n_unstable_lin)
"""
import math
import numpy as np

import adrc_model as m
import adrc_pipeline as ap


def _kappa(a, delta, mode="paper"):
    """fal 在原点的小信号斜率。"""
    if mode == "std":
        return 1.0 / (delta ** (1.0 - a))
    return 1.0 / (delta ** (a - 1.0))


def build(theta, fal_mode="paper", a1p=None, a2p=None, b=None):
    """构造线性化闭环 (A, B, C, D)，状态 x=[y, yd, z1, z2, z3, e2f]。"""
    r_, h0, w0, b11, b12, b13, a1, a2, sig = [float(v) for v in theta]
    a1p = m.DEF["a1p"] if a1p is None else a1p
    a2p = m.DEF["a2p"] if a2p is None else a2p
    bp = m.DEF["b"] if b is None else b

    b0 = bp
    tau = max(h0, 1.0 / w0) if w0 > 0 else h0
    be1, be2, be3 = 3.0 * w0, 3.0 * w0 ** 2, w0 ** 3

    k1 = _kappa(a1, sig, fal_mode)     # NLSEF 的 e1 通道
    k2 = _kappa(a2, sig, fal_mode)     # NLSEF 的 e2 通道
    ke1 = _kappa(a1, sig, fal_mode)    # ESO 用 a1
    ke2 = _kappa(a2, sig, fal_mode)    # ESO 用 a2

    # u = (b11k1(r-z1) - b12k2 z2 + b13(-z2-e2f)/tau - z3)/b0
    cz1 = -b11 * k1 / b0
    cz2 = (-b12 * k2 - b13 / tau) / b0
    cz3 = -1.0 / b0
    cef = (-b13 / tau) / b0
    cr = (b11 * k1) / b0

    A = np.zeros((6, 6))
    B = np.zeros((6, 1))
    # row0: y' = yd
    A[0, 1] = 1.0
    # row1: yd' = -a1p*yd - a2p*y + b*u
    A[1, 0] = -a2p
    A[1, 1] = -a1p
    A[1, 2] = bp * cz1
    A[1, 3] = bp * cz2
    A[1, 4] = bp * cz3
    A[1, 5] = bp * cef
    B[1, 0] = bp * cr
    # row2: z1' = z2 - be1*(z1-y)
    A[2, 0] = be1
    A[2, 2] = -be1
    A[2, 3] = 1.0
    # row3: z2' = z3 - be2*ke1*(z1-y) + b0*u
    A[3, 0] = be2 * ke1 + b0 * cz1
    A[3, 2] = -be2 * ke1 + b0 * cz1
    A[3, 3] = b0 * cz2
    A[3, 4] = b0 * cz3
    A[3, 5] = b0 * cef
    B[3, 0] = b0 * cr
    # row4: z3' = -be3*ke2*(z1-y)
    A[4, 0] = be3 * ke2
    A[4, 2] = -be3 * ke2
    # row5: e2f' = (-z2 - e2f)/tau
    A[5, 3] = -1.0 / tau
    A[5, 5] = -1.0 / tau

    C = np.zeros((1, 6))
    C[0, 0] = 1.0
    D = np.zeros((1, 1))
    return A, B, C, D


def freq_metrics(theta, fal_mode="paper", wgrid=None, **kw):
    """返回 Ms / PM / GM / 闭环极点稳定性。"""
    A, B, C, D = build(theta, fal_mode, **kw)
    ev = np.linalg.eigvals(A)
    maxre = float(np.max(ev.real))
    out = dict(max_real_eig=maxre, lin_unstable=bool(maxre > 1e-9),
               Ms=float("inf"), PM=float("nan"), GM=float("nan"), wc=float("nan"))
    if maxre > 1e-9:
        return out     # 线性化已不稳，不必再算频域

    if wgrid is None:
        wgrid = np.logspace(-1, 4, 400)
    jw = 1j * wgrid
    T = np.empty(len(wgrid), dtype=complex)
    for i, s in enumerate(jw):
        T[i] = (C @ np.linalg.solve(s * np.eye(6) - A, B))[0, 0]

    S = 1.0 - T
    out["Ms"] = float(np.max(np.abs(S)))
    # Ms 所在频率（带宽的直观参考）
    out["w_Ms"] = float(wgrid[int(np.argmax(np.abs(S)))])

    # L = T/S，只在 |S| 不太小时可用
    with np.errstate(divide="ignore", invalid="ignore"):
        L = T / S
    mag = np.abs(L)
    # |L|=1 穿越
    idx = np.where(np.diff(np.sign(mag - 1.0)) != 0)[0]
    if len(idx):
        i = idx[0]
        # 线性插值到 |L|=1
        a0, a1 = mag[i], mag[i + 1]
        t = (1.0 - a0) / (a1 - a0) if a1 != a0 else 0.0
        wc = wgrid[i] + t * (wgrid[i + 1] - wgrid[i])
        Lc = L[i] + t * (L[i + 1] - L[i])
        out["wc"] = float(wc)
        out["PM"] = float(180.0 + math.degrees(math.atan2(Lc.imag, Lc.real)))
    # ∠L = -180° 穿越（GM，仅参考）
    ph = np.unwrap(np.angle(L))
    idxp = np.where(np.diff(np.sign(ph + math.pi)) != 0)[0]
    if len(idxp):
        i = idxp[-1]
        out["GM"] = float(-20.0 * math.log10(max(mag[i], 1e-12)))
    return out


if __name__ == "__main__":
    import sys
    LB, UB = ap.LB, ap.UB
    pts = [("LB", LB), ("UB", UB), ("MID", ap.decode(np.full(m.DIM, 0.5)))]
    rng = np.random.default_rng(0)
    pts += [("R%02d" % i, ap.decode(rng.random(m.DIM))) for i in range(3)]
    print("%-6s %-9s %10s %9s %9s %8s"
          % ("点", "fal_mode", "maxRe(eig)", "Ms", "PM(deg)", "wc"))
    for tag, th in pts:
        for mode in ("paper", "std"):
            r = freq_metrics(th, mode)
            print("%-6s %-9s %10.3e %9.3f %9.2f %8.1f%s"
                  % (tag, mode, r["max_real_eig"], r["Ms"], r["PM"], r["wc"],
                     "  UNSTABLE" if r["lin_unstable"] else ""))
