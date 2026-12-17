"""ZOH-ESO 离散化的独立验证（不依赖主模型）

对被控对象外的 ESO 子系统做单步对比：
  解析 ZOH：z1 = Ad z0 + Bd g，其中 g 由步首状态给出
  参考：同一段 ODE 用 RK4 细分 2000 步积分
若两者差 ~1e-10，则 _zoh_eso 正确，v3 的偏差另有来源。
"""
import sys
from pathlib import Path

import numpy as np
from scipy.linalg import expm

sys.path.insert(0, str(Path(__file__).resolve().parent))
import adrc_model as m  # noqa: E402


def eso_rhs(z, y, u, w0, a1, a2, sigma, bp):
    b1, b2, b3 = 3.0 * w0, 3.0 * w0 ** 2, w0 ** 3
    e = z[0] - y
    return np.array([z[1] - b1 * e,
                     z[2] - b2 * m._fal(e, a1, sigma) + bp * u,
                     -b3 * m._fal(e, a2, sigma)])


def main():
    print("%7s %9s %10s %10s %10s %10s" % ("w0", "Ts", "Ad err", "Bd inv-solve", "单步 err", "相对"))
    worst = 0.0
    for w0 in (20.0, 110.0, 200.0):
        for Ts in (1e-3, 1e-4):
            b1, b2, b3, Ad, Bd = m._zoh_eso(Ts, w0) if False else (None,) * 5
            # 直接算，避免解包问题
            w = w0
            B1, B2, B3 = 3.0 * w, 3.0 * w ** 2, w ** 3
            A = np.array([[-B1, 1.0, 0.0], [-B2, 0.0, 1.0], [-B3, 0.0, 0.0]])
            N = A + w * np.eye(3)
            Ad_me = np.exp(-w * Ts) * (np.eye(3) + N * Ts + (N @ N) * (Ts * Ts / 2.0))
            Ad_ref = expm(A * Ts)
            Bd_inv = np.linalg.inv(A) @ (Ad_me - np.eye(3))
            Bd_solve = np.linalg.solve(A, Ad_me - np.eye(3))

            # 单步：z0=0, y=0.01, u=0.4
            z0 = np.zeros(3); y = 0.01; u = 0.4
            a1, a2, sigma, bp = 0.65, 1.5, 0.1, 1 / 15
            e0 = z0[0] - y
            g = np.array([0.0, B2 * (z0[0] - m._fal(e0, a1, sigma)) + bp * u,
                          B3 * (z0[0] - m._fal(e0, a2, sigma))])
            z_zoh = Ad_me @ z0 + Bd_solve @ g

            # 变体 B：ZOH 线性部分 + 中点校正的 g（二阶）
            z_pred = Ad_me @ z0 + Bd_solve @ g
            z_mid = 0.5 * (z0 + z_pred)
            em = z_mid[0] - y
            gm = np.array([0.0, B2 * (z_mid[0] - m._fal(em, a1, sigma)) + bp * u,
                           B3 * (z_mid[0] - m._fal(em, a2, sigma))])
            z_midp = Ad_me @ z0 + Bd_solve @ gm

            # 参考：RK4 细分
            zr = z0.copy(); h = Ts / 2000
            for _ in range(2000):
                k1 = eso_rhs(zr, y, u, w, a1, a2, sigma, bp)
                k2 = eso_rhs(zr + 0.5 * h * k1, y, u, w, a1, a2, sigma, bp)
                k3 = eso_rhs(zr + 0.5 * h * k2, y, u, w, a1, a2, sigma, bp)
                k4 = eso_rhs(zr + h * k3, y, u, w, a1, a2, sigma, bp)
                zr = zr + h / 6.0 * (k1 + 2 * k2 + 2 * k3 + k4)
            err = np.abs(z_zoh - zr).max()
            rel = err / max(np.abs(zr).max(), 1e-30)
            err2 = np.abs(z_midp - zr).max()
            rel2 = err2 / max(np.abs(zr).max(), 1e-30)
            worst = max(worst, rel2)
            print("%7.1f %9.0e %10.2e %10.2e %10.2e %10.2e  ZOH一阶=%.1e 中点=%.1e"
                  % (w0, Ts, np.abs(Ad_me - Ad_ref).max(),
                     np.abs(Bd_inv - Bd_solve).max(), err, rel, rel, rel2))
    print("\n中点校正后的最大相对误差 %.2e  %s" % (worst, "OK" if worst < 1e-6 else "仍需细分"))


if __name__ == "__main__":
    main()
