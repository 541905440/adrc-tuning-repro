# -*- coding: utf-8 -*-
"""离散域线性化核对（与 simulate 的积分时序完全一致）。

连续域的 A 给出 MID 不稳（maxRe=+4.09），但仿真是稳的（J=0.76）。
两个可能：(a) 连续 A 有笔误；(b) 忽略了 TD 或时序差异。
这里按 simulate 的**实际离散时序**重建 F/G，若离散谱半径 <1 则可确认 (a)。

离散时序（与 adrc_model.simulate 一致）：
  u(k) 用步首状态 → 对象 ZOH 前进 → ESO 欧拉更新
  状态 x=[y, yd, z1, z2, z3, e2f]，忽略 TD（v1=r, v2=0）
"""
import numpy as np
import adrc_model as m
import adrc_pipeline as ap


def _kappa(a, delta, mode):
    return 1.0 / (delta ** (1.0 - a)) if mode == "std" else 1.0 / (delta ** (a - 1.0))


def build_disc(theta, mode, Ts=None):
    Ts = Ts or m.DEF["Ts"]
    r_, h0, w0, b11, b12, b13, a1, a2, sig = [float(v) for v in theta]
    b0 = m.DEF["b"]
    a1p, a2p = m.DEF["a1p"], m.DEF["a2p"]
    tau = max(h0, 1.0 / w0)

    Ad, Bd_u, Bd_d = m._zoh_plant(Ts, a1p, a2p, b0)
    a00, a01, a10, a11 = Ad[0, 0], Ad[0, 1], Ad[1, 0], Ad[1, 1]
    bu0, bu1 = Bd_u[0, 0] if Bd_u.ndim > 1 else Bd_u[0], Bd_u[1, 0] if Bd_u.ndim > 1 else Bd_u[1]

    be1, be2, be3 = 3.0 * w0, 3.0 * w0 * w0, w0 * w0 * w0
    k1 = _kappa(a1, sig, mode)
    k2 = _kappa(a2, sig, mode)

    # u = cu_r*r + cu_z1*z1 + cu_z2*z2 + cu_z3*z3 + cu_ef*e2f
    cu_r = (b11 * k1) / b0
    cu_z1 = -(b11 * k1) / b0
    cu_z2 = -(b12 * k2 + b13 / tau) / b0
    cu_z3 = -1.0 / b0
    cu_ef = -(b13 / tau) / b0

    F = np.zeros((6, 6))
    G = np.zeros((6, 1))
    # y+
    F[0] = [a00, a01, bu0 * cu_z1, bu0 * cu_z2, bu0 * cu_z3, bu0 * cu_ef]
    G[0, 0] = bu0 * cu_r
    # yd+
    F[1] = [a10, a11, bu1 * cu_z1, bu1 * cu_z2, bu1 * cu_z3, bu1 * cu_ef]
    G[1, 0] = bu1 * cu_r
    # z1+ = z1 + Ts*(z2 - be1*(z1-y))
    F[2] = [Ts * be1, 0.0, 1.0 - Ts * be1, Ts, 0.0, 0.0]
    # z2+ = z2 + Ts*(z3 - be2*k1*(z1-y) + b0*u)
    F[3] = [Ts * be2 * k1 + Ts * b0 * cu_z1, 0.0,
            -Ts * be2 * k1 + Ts * b0 * cu_z1,
            1.0 + Ts * b0 * cu_z2, Ts * b0 * cu_z3, Ts * b0 * cu_ef]
    G[3, 0] = Ts * b0 * cu_r
    # z3+ = z3 + Ts*(-be3*k2*(z1-y))
    F[4] = [Ts * be3 * k2, 0.0, -Ts * be3 * k2, 0.0, 1.0, 0.0]
    # e2f+ = e2f + Ts*((-z2-e2f)/tau)
    F[5] = [0.0, 0.0, 0.0, -Ts / tau, 0.0, 1.0 - Ts / tau]
    return F, G, dict(k1=k1, k2=k2, tau=tau)


def report(theta, tag):
    print("\n%-6s" % tag, end="")
    for mode in ("paper", "std"):
        F, G, p = build_disc(theta, mode)
        ev = np.linalg.eigvals(F)
        rho = float(np.max(np.abs(ev)))
        d = m.simulate(theta, fal_mode=mode)
        J = d["J"] if not d.get("diverge") else float("inf")
        print("  [%s] rho=%.6f %s  sim J=%s  k1=%.3f k2=%.3f"
              % (mode, rho, "STABLE" if rho < 1 else "UNSTABLE",
                 ("%.4g" % J) if np.isfinite(J) else "div", p["k1"], p["k2"]),
              end="")
    print()


if __name__ == "__main__":
    pts = [("MID", ap.decode(np.full(m.DIM, 0.5))),
           ("LB", ap.LB), ("UB", ap.UB)]
    rng = np.random.default_rng(0)
    pts += [("R%02d" % i, ap.decode(rng.random(m.DIM))) for i in range(3)]
    print("离散谱半径 rho（<1 稳定），与仿真一致性核对")
    for tag, th in pts:
        report(th, tag)
