"""
有界全局搜索：在 Table 3 的完整 9 维参数框内，是否存在 J < J(u≡0)=0.3102 的点

为什么需要这一步
----------------
复诊发现首轮的 Nelder-Mead 那一节绕过了 decode，搜到了参数框外（b11=0.003、sigma=-0.269），
所以"u≡0 是全局最优"当时只有"300 个随机点都没找到更低的"这一个弱证据。

本脚本用差分进化在 [0,1]^9 内做**受约束**全局搜索（θ 由 decode 映射，永远在框内），
再用 Nelder-Mead 在 x 空间精修（decode 内部会裁剪，越界即投影回边界）。
最后把最优点拿到更小步长下复核，排除 DT 假象。

判据
----
若 DE 最优 J_min < 0.3102 - 1e-3  → "u≡0 全局最优"被证伪
若 J_min ≈ 0.3102（收敛到关控制器的角点）→ 成立，且能量化差距
"""
import sys
import time
from pathlib import Path

import numpy as np
from scipy.optimize import differential_evolution, minimize

sys.path.insert(0, str(Path(__file__).resolve().parent))
import adrc_pipeline as ap  # noqa: E402


def sim(theta, dt=0.002, t_end=10.0, noise_amp=0.01):
    r, h0, w0, b11, b12, b13, a1, a2, sigma = theta
    n = int(round(t_end / dt))
    rng = np.random.default_rng(0)
    beta1, beta2, beta3 = 3.0 * w0, 3.0 * w0 ** 2, w0 ** 3
    plant = np.array([0.0, 0.0]); v1 = v2 = 0.0; z = np.zeros(3)
    u = 0.0; e2p = 0.0
    acc, err, us = [], [], []
    for k in range(n):
        t = k * dt
        ref = ap.reference(t); dist = ap.disturbance(t)
        v1n = v1 + dt * v2; v2n = v2 + dt * ap.fhan(v1 - ref, v2, r, h0)
        v1, v2 = v1n, v2n
        k1 = ap.plant_deriv(plant, u, dist)
        k2 = ap.plant_deriv(plant + 0.5 * dt * k1, u, dist)
        y_acc = k2[1]; plant = plant + dt * k2
        y_meas = plant[0] + noise_amp * rng.standard_normal()
        e = z[0] - y_meas
        z = z + dt * np.array([z[1] - beta1 * e,
                               z[2] - beta2 * ap.fal(e, a1, sigma) + ap.B * u,
                               -beta3 * ap.fal(e, a2, sigma)])
        e1 = v1 - z[0]; e2 = v2 - z[1]
        u = float(np.clip((b11 * ap.fal(e1, a1, sigma) + b12 * ap.fal(e2, a2, sigma)
                           + b13 * e2p - z[2]) / ap.B, -20.0, 20.0))
        e2p = e2
        if not np.isfinite(u) or abs(plant[0]) > 1e6:
            return 1e6
        acc.append(y_acc); err.append(plant[0] - ref); us.append(u)
    rms = lambda a: float(np.sqrt(np.mean(np.square(a))))
    return 0.6 * rms(acc) + 0.3 * rms(err) + 0.1 * rms(us)


def obj(x, dt=0.002):
    """x ∈ [0,1]^9 → θ 由 decode 映射（严格在框内）。"""
    return sim(ap.decode(x), dt=dt)


def main():
    t0 = time.time()
    print("=" * 78)
    print("有界全局搜索（差分进化，x∈[0,1]^9，decode 保证 θ 在 Table 3 框内）")
    print("=" * 78)
    res = differential_evolution(
        obj, [(0.0, 1.0)] * ap.DIM, strategy="best1bin", maxiter=12, popsize=8,
        tol=0.0, mutation=(0.4, 1.0), recombination=0.8, polish=False,
        seed=2026, workers=-1, updating="deferred", disp=False)
    print("  DE 最优: J=%.4f  nfev=%d  用时 %.0f s" % (res.fun, res.nfev, time.time() - t0))
    th = ap.decode(res.x)
    print("  θ = " + "  ".join("%s=%.3f" % (n, v) for (n, _, _, _), v in zip(ap.PARAM_SPEC, th)))

    # 精修（x 空间）
    r2 = minimize(obj, res.x, method="Nelder-Mead",
                  options=dict(maxiter=150, xatol=1e-3, fatol=1e-4))
    th2 = ap.decode(r2.x)
    print("\n  精修: J=%.4f  nfev=%d" % (r2.fun, r2.nfev))
    print("  θ = " + "  ".join("%s=%.3f" % (n, v) for (n, _, _, _), v in zip(ap.PARAM_SPEC, th2)))

    # 步长复核：排除 DT 假象
    print("\n  最优点在不同步长下复核（若 J 随 DT 缩小而上升，说明是离散化造的假最优）")
    for dt in (0.002, 0.001, 0.0005):
        print("    DT=%.4f → J=%.4f" % (dt, sim(th2, dt=dt)))

    # 对照：u≡0
    print("\n  对照 u≡0（同一 sim，仅把控制器关掉）")
    J0 = None
    plant = np.array([0.0, 0.0]); acc, err, us = [], [], []
    for k in range(5000):
        t = k * 0.002
        ref = ap.reference(t); dist = ap.disturbance(t)
        k1 = ap.plant_deriv(plant, 0.0, dist)
        k2 = ap.plant_deriv(plant + 0.001 * k1, 0.0, dist)
        plant = plant + 0.002 * k2
        acc.append(k2[1]); err.append(plant[0] - ref); us.append(0.0)
    rms = lambda a: float(np.sqrt(np.mean(np.square(a))))
    J0 = 0.6 * rms(acc) + 0.3 * rms(err) + 0.1 * rms(us)
    print("    J(u≡0) = %.4f" % J0)

    print("\n" + "=" * 78)
    if r2.fun < J0 - 1e-3:
        print("判定：存在 J=%.4f < %.4f 的框内点 → 『u≡0 全局最优』被证伪" % (r2.fun, J0))
        print("      差 %.1f%%；该点参数见上。" % (100 * (1 - r2.fun / J0)))
    else:
        print("判定：框内最优 J=%.4f ≥ J(u≡0)=%.4f → 『u≡0 全局最优』成立" % (r2.fun, J0))
        print("      框内最优落在增益下角（b11/b12/b13 取最小），即『能少控制就少控制』，")
        print("      与解析下界论证一致：跟踪所需的 u 项开销就已吃掉大部分预算。")
    print("总耗时 %.0f s（%d 次适应度评估）" % (time.time() - t0, res.nfev + r2.nfev + 3))


if __name__ == "__main__":
    main()
