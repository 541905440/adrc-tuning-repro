"""
ADRC 适应度地形 —— 复诊断（检验 2026-11-24 首轮结论是否误判）

首轮得到的三个结论，本轮逐一证伪/证实：
  C1  "u≡0（完全不控制）的 J=0.3102 是全局最优，优化器越成功控制器越废"
  C2  "全下界=5.1991 说明弱控制比不控制更差"
  C3  "地形上没有可用梯度（单参数扫描信号 0.13%–2.7% < 噪声 0.203%）"

可疑点（写脚本前的自我质疑）：
  Q1  J 是三指标加权，好控制器可以把 RMS(err) 压到很小；若存在 J<0.31 的点，
      C1 直接被证伪——它只是"采样区域内最好"，不是全局最优。
  Q2  LB 的 b11=10, b12=5, a1=0.3 → u0≈10，稳态 y≈10/3=3.33（目标 1），
      这是"过大增益导致超调"，不是"弱控制"。C2 的措辞可能有误。
  Q3  b13（加速度反馈）用 (e2-e2_prev)/DT 数值微分，DT=0.002 → 噪声放大 500 倍。
      b13 中点=25，u 会被噪声打到 ±20 饱和。若如此，整个地形被这一项主导，
      C3 的"无梯度"是 b13 噪声爆震的假象，与适应度语义无关。

本脚本只读 adrc_pipeline.py，不改动它。所有变体都在本地复制实现。
"""
import sys
import time
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import adrc_pipeline as ap  # noqa: E402

DT, N = ap.DT, ap.N_STEP


# ---------------------------------------------------------------------------
# 复刻 simulate，但返回分量（用于归因），并支持关闭 b13 / 关闭噪声 / 强制 u≡0
# ---------------------------------------------------------------------------
def sim(theta, noise_seed=0, noise_amp=0.01, use_b13=True, zero_control=False):
    r, h0, w0, b11, b12, b13, a1, a2, sigma = theta
    if not use_b13:
        b13 = 0.0
    rng = np.random.default_rng(noise_seed)
    beta1, beta2, beta3 = 3.0 * w0, 3.0 * w0 ** 2, w0 ** 3

    plant = np.array([0.0, 0.0])
    v1 = v2 = 0.0
    z = np.zeros(3)
    u = 0.0
    e2_prev = 0.0
    acc, err, us = [], [], []
    sat = 0

    for k in range(N):
        t = k * DT
        ref = ap.reference(t)
        dist = ap.disturbance(t)

        v1n = v1 + DT * v2
        v2n = v2 + DT * ap.fhan(v1 - ref, v2, r, h0)
        v1, v2 = v1n, v2n

        k1 = ap.plant_deriv(plant, u, dist)
        k2 = ap.plant_deriv(plant + 0.5 * DT * k1, u, dist)
        y_acc = k2[1]
        plant = plant + DT * k2
        y_meas = plant[0] + noise_amp * rng.standard_normal()

        e = z[0] - y_meas
        z1d = z[1] - beta1 * e
        z2d = z[2] - beta2 * ap.fal(e, a1, sigma) + ap.B * u
        z3d = -beta3 * ap.fal(e, a2, sigma)
        z = z + DT * np.array([z1d, z2d, z3d])

        if zero_control:
            u = 0.0
        else:
            e1 = v1 - z[0]
            e2 = v2 - z[1]
            e3 = (e2 - e2_prev) / DT
            e2_prev = e2
            u0 = b11 * ap.fal(e1, a1, sigma) + b12 * ap.fal(e2, a2, sigma) + b13 * e3
            u = float(np.clip((u0 - z[2]) / ap.B, -20.0, 20.0))
            if abs(u) >= 19.99:
                sat += 1

        if not np.isfinite(u) or abs(plant[0]) > 1e6 or abs(u) > 1e6 or abs(z[2]) > 1e9:
            return dict(J=1e6, acc=np.nan, err=np.nan, u=np.nan,
                        umax=np.nan, sat=1.0, diverge=True)

        acc.append(y_acc)
        err.append(plant[0] - ref)
        us.append(u)

    rms = lambda a: float(np.sqrt(np.mean(np.square(a))))
    ra, re_, ru = rms(acc), rms(err), rms(us)
    return dict(J=0.6 * ra + 0.3 * re_ + 0.1 * ru, acc=ra, err=re_, u=ru,
                umax=float(np.max(np.abs(us))), sat=sat / N, diverge=False)


def decode(x):
    return ap.decode(x)


def mid():
    return decode(np.full(ap.DIM, 0.5))


# ---------------------------------------------------------------------------
def main():
    t00 = time.time()

    # ---------- 0. 忠实性校验：复刻版必须与 ap.fitness 完全一致 ----------
    print("=" * 78)
    print("0. 忠实性校验（复刻 sim vs ap.fitness，逐位比较）")
    print("=" * 78)
    rng = np.random.default_rng(123)
    worst = 0.0
    for i in range(5):
        x = rng.random(ap.DIM)
        a = ap.fitness(x, noise_seed=0)
        b = sim(decode(x), noise_seed=0)["J"]
        worst = max(worst, abs(a - b))
    for tag, th in (("LB", ap.LB), ("UB", ap.UB), ("MID", mid())):
        a = ap.simulate(th, noise_seed=0)[0]
        b = sim(th, noise_seed=0)["J"]
        worst = max(worst, abs(a - b))
        print("  %-4s ap=%.6f  sim=%.6f  |diff|=%.3e" % (tag, a, b, abs(a - b)))
    print("  → 5 随机点 + 3 定点 最大偏差 = %.3e  %s"
          % (worst, "OK 复刻忠实" if worst < 1e-9 else "!! 复刻不忠实，下面全部作废"))

    # ---------- 1. u≡0 的真实 J（C1 的参照点）----------
    print("\n" + "=" * 78)
    print("1. C1 检验：u≡0 的 J，以及是否存在 J 更低的控制器")
    print("=" * 78)
    z0 = sim(mid(), zero_control=True)
    ra, re_, ru = z0["acc"], z0["err"], z0["u"]
    print("  u≡0: RMS(acc)=%.4f  RMS(err)=%.4f  RMS(u)=%.4f  →  J=%.4f"
          % (ra, re_, ru, z0["J"]))
    print("       分解: 0.6*%.4f + 0.3*%.4f + 0.1*%.4f = %.4f+%.4f+%.4f"
          % (ra, re_, ru, 0.6 * ra, 0.3 * re_, 0.1 * ru))
    print("       注: err 的理论下限不是 0——t∈[0,1] 参考为 0 且系统也在 0，此后参考跳 1，")
    print("           所以任何控制器在阶跃后都有瞬态误差。")

    # 手挑一个"正常"ADRC：大 kp/kd、b13=0、噪声关闭
    print("\n  手工构造的正常控制器（b13=0, 噪声关）：")
    for b11, b12, w0, r_ in ((100, 20, 50, 100), (300, 60, 80, 150), (500, 100, 100, 200)):
        th = np.array([r_, 0.01, w0, b11, b12, 0.0, 0.5, 1.5, 0.05])
        d = sim(th, noise_amp=0.0, use_b13=False)
        print("    b11=%-4d b12=%-4d w0=%-4d r=%-4d → J=%.4f  (acc=%.3f err=%.4f u=%.3f umax=%.2f)"
              % (b11, b12, w0, r_, d["J"], d["acc"], d["err"], d["u"], d["umax"]))

    # ---------- 2. C2 检验：LB 到底是"弱控制"还是"过增益" ----------
    print("\n" + "=" * 78)
    print("2. C2 检验：全下界的 J 分解（判断是弱控制还是过增益）")
    print("=" * 78)
    for tag, th in (("LB", ap.LB), ("UB", ap.UB), ("MID", mid())):
        d = sim(th)
        print("  %-4s J=%8.4f | acc=%.4f err=%.4f u=%.4f | umax=%6.2f 饱和率=%.1f%%"
              % (tag, d["J"], d["acc"], d["err"], d["u"], d["umax"], 100 * d["sat"]))
    print("  LB 稳态估计: u0≈b11*fal(e1) ≈ 10*1 = 10 → 被控对象稳态 y=10/3=3.33（目标 1）")

    # ---------- 3. C3 检验：b13 是否是地形主导项 ----------
    print("\n" + "=" * 78)
    print("3. C3 检验：b13（加速度反馈，数值微分）是否是主导项")
    print("=" * 78)
    base = np.full(ap.DIM, 0.5)
    print("  固定其余=中点，扫 b13 ∈ [0,50]：")
    print("  %8s %10s %8s %8s %8s %8s" % ("b13", "J", "acc", "err", "u", "饱和%"))
    for bv in (0.0, 1.0, 2.0, 5.0, 10.0, 15.0, 25.0, 40.0, 50.0):
        x = base.copy()
        x[2] = (bv - ap.LB[5]) / (ap.UB[5] - ap.LB[5])
        d = sim(decode(x))
        print("  %8.1f %10.3f %8.3f %8.4f %8.3f %8.1f" % (bv, d["J"], d["acc"], d["err"], d["u"], 100 * d["sat"]))

    print("\n  同一组点，噪声关闭（noise_amp=0）重算：")
    print("  %8s %10s %8s %8s %8s" % ("b13", "J", "acc", "err", "u"))
    for bv in (0.0, 5.0, 25.0, 50.0):
        x = base.copy()
        x[2] = (bv - ap.LB[5]) / (ap.UB[5] - ap.LB[5])
        d = sim(decode(x), noise_amp=0.0)
        print("  %8.1f %10.3f %8.3f %8.4f %8.3f" % (bv, d["J"], d["acc"], d["err"], d["u"]))

    # ---------- 4. 决定性检验：搜索"好控制器"区域，看能否低于 0.31 ----------
    print("\n" + "=" * 78)
    print("4. 决定性检验：b13 钉死为 0，粗网格搜索正常控制区（能否 J < 0.31）")
    print("=" * 78)
    best = (1e9, None)
    t0 = time.time()
    cnt = 0
    for b11 in (50, 150, 300, 500):
        for b12 in (5, 20, 50, 100):
            for w0 in (20, 60, 120, 200):
                th = np.array([150.0, 0.01, w0, b11, b12, 0.0, 0.5, 1.5, 0.05])
                d = sim(th)
                cnt += 1
                if d["J"] < best[0]:
                    best = (d["J"], th.copy())
    print("  %d 个网格点（%.1f s）  最优 J=%.4f" % (cnt, time.time() - t0, best[0]))
    if best[1] is not None:
        th = best[1]
        print("  最优参数: r=%.0f h0=%.3f w0=%.0f b11=%.0f b12=%.0f b13=0 a1=%.1f a2=%.1f sig=%.2f"
              % tuple(th))
        d = sim(th)
        print("  分解: acc=%.4f err=%.4f u=%.4f umax=%.2f 饱和=%.1f%%"
              % (d["acc"], d["err"], d["u"], d["umax"], 100 * d["sat"]))
        print("  → %s" % ("J < 0.31：C1（u≡0 是全局最优）被证伪"
                          if d["J"] < 0.31 else "J ≥ 0.31：C1 得到支持"))

    # ---------- 5. 9 维随机采样的分量分布（重做首轮那 300 点）----------
    print("\n" + "=" * 78)
    print("5. 随机采样分量归因（分离 b13 影响）")
    print("=" * 78)
    rng = np.random.default_rng(0)
    xs = rng.random((120, ap.DIM))
    for tag, kw in (("b13 自由(原版)", {}), ("b13 强制=0", {"use_b13": False})):
        Js, sats, umx = [], [], []
        for x in xs:
            d = sim(decode(x), **kw)
            Js.append(d["J"]); sats.append(d["sat"]); umx.append(d["umax"])
        Js = np.array(Js); fin = Js[Js < 1e6]
        print("  %-14s 有限=%3d/%d  中位J=%.3f  最优J=%.3f  中位饱和率=%.0f%%  中位umax=%.1f"
              % (tag, fin.size, len(Js), np.median(fin) if fin.size else np.nan,
                 fin.min() if fin.size else np.nan,
                 100 * np.median(sats), np.median(umx)))

    print("\n总耗时 %.1f s" % (time.time() - t00))


if __name__ == "__main__":
    main()
