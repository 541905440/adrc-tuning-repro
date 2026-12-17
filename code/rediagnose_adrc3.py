"""
ADRC 地形复诊断 第 3 步 —— 追查"MID 处 u 每步翻符号"的根源

第 2 步的硬事实：
  - MID 轨迹：u 在 +20/-20 之间**逐步跳变**，5000 步里符号翻转 457 次，y 却几乎不动（0→0.22）
  - 放开限幅到 ±200/±2000，J 反而涨到 140/1400（不是限幅卡住，是控制器本身要爆）
  - a1/sigma 在 [0.3,1]×[0.01,0.2] 全域扫，J 恒在 13.0–14.3（H-B 被排除）
  - 权重一换（纯跟踪 0/1/0），LB 的 J 从 5.20 掉到 0.184，反超 u≡0 的 0.876（H-C 成立但非唯一）

剩下唯一没查的：**是不是我把 DT 选错了**。
若抖振频率钉在 w0（ESO 带宽）而周期步数随 DT 反比变化，就是离散化暂态放大；
若周期步数不变（物理频率随 DT 变），才是控制律本身的问题。
"""
import sys
import time
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import adrc_pipeline as ap  # noqa: E402


def sim(theta, dt=0.002, t_end=10.0, noise_seed=0, noise_amp=0.01,
        clip=20.0, filt_hz=0.0, zero_control=False):
    """filt_hz>0 时对量测加一阶低通（截止 freq）。"""
    r, h0, w0, b11, b12, b13, a1, a2, sigma = theta
    n = int(round(t_end / dt))
    rng = np.random.default_rng(noise_seed)
    beta1, beta2, beta3 = 3.0 * w0, 3.0 * w0 ** 2, w0 ** 3
    alpha = (1.0 - np.exp(-2 * np.pi * filt_hz * dt)) if filt_hz > 0 else 1.0

    plant = np.array([0.0, 0.0])
    v1 = v2 = 0.0
    z = np.zeros(3)
    u = 0.0
    e2_prev = 0.0
    yf = 0.0
    acc, err, us = [], [], []
    sat = 0
    z2max = 0.0

    for k in range(n):
        t = k * dt
        ref = ap.reference(t)
        dist = ap.disturbance(t)

        v1n = v1 + dt * v2
        v2n = v2 + dt * ap.fhan(v1 - ref, v2, r, h0)
        v1, v2 = v1n, v2n

        k1 = ap.plant_deriv(plant, u, dist)
        k2 = ap.plant_deriv(plant + 0.5 * dt * k1, u, dist)
        y_acc = k2[1]
        plant = plant + dt * k2
        y_meas = plant[0] + noise_amp * rng.standard_normal()
        yf = yf + alpha * (y_meas - yf)

        e = z[0] - yf
        z1d = z[1] - beta1 * e
        z2d = z[2] - beta2 * ap.fal(e, a1, sigma) + ap.B * u
        z3d = -beta3 * ap.fal(e, a2, sigma)
        z = z + dt * np.array([z1d, z2d, z3d])

        if zero_control:
            u = 0.0
        else:
            e1 = v1 - z[0]
            e2 = v2 - z[1]
            e3 = (e2 - e2_prev) / dt
            e2_prev = e2
            u0 = b11 * ap.fal(e1, a1, sigma) + b12 * ap.fal(e2, a2, sigma) + 0.0 * e3
            u = float(np.clip((u0 - z[2]) / ap.B, -clip, clip))
            if abs(u) >= 0.999 * clip:
                sat += 1

        if not np.isfinite(u) or abs(plant[0]) > 1e6 or abs(u) > 1e6 or abs(z[2]) > 1e9:
            return dict(J=1e6, acc=np.nan, err=np.nan, u=np.nan, sat=1.0, flips=0, diverge=True)

        acc.append(y_acc); err.append(plant[0] - ref); us.append(u)
        z2max = max(z2max, abs(z[1]))

    rms = lambda a: float(np.sqrt(np.mean(np.square(a))))
    ra, re_, ru = rms(acc), rms(err), rms(us)
    s = np.sign(np.round(np.array(us), 4)); s = s[s != 0]
    flips = int(np.sum(np.abs(np.diff(s)) > 0)) if s.size > 1 else 0
    return dict(J=0.6 * ra + 0.3 * re_ + 0.1 * ru, acc=ra, err=re_, u=ru,
                sat=sat / n, flips=flips, n=n, maxz2=z2max, diverge=False,
                flip_hz=flips / 2 / t_end)


def main():
    t00 = time.time()
    mid = ap.decode(np.full(ap.DIM, 0.5))
    lb = ap.LB.copy()

    # ---------- A. DT 敏感性：抖振频率是否钉在 w0 ----------
    print("=" * 82)
    print("A. 步长敏感性（MID, w0=110 → w0*DT 列见右）")
    print("=" * 82)
    print("  %8s %8s %9s %8s %8s %8s %9s %8s"
          % ("DT", "w0*DT", "J", "acc", "err", "u", "翻转次数", "翻转Hz"))
    for dt in (0.004, 0.002, 0.001, 0.0005, 0.0002):
        d = sim(mid, dt=dt)
        print("  %8.4f %8.3f %9.3f %8.3f %8.4f %8.3f %9d %8.2f"
              % (dt, 110 * dt, d["J"], d["acc"], d["err"], d["u"], d["flips"], d["flip_hz"]))
    print("\n  同一组 DT，换 LB（w0=20）：")
    print("  %8s %8s %9s %8s %8s %8s %9s %8s"
          % ("DT", "w0*DT", "J", "acc", "err", "u", "翻转次数", "翻转Hz"))
    for dt in (0.004, 0.002, 0.001, 0.0005, 0.0002):
        d = sim(lb, dt=dt)
        print("  %8.4f %8.3f %9.3f %8.3f %8.4f %8.3f %9d %8.2f"
              % (dt, 20 * dt, d["J"], d["acc"], d["err"], d["u"], d["flips"], d["flip_hz"]))

    # ---------- B. w0 扫描：抖振是否随 ESO 带宽走 ----------
    print("\n" + "=" * 82)
    print("B. w0 扫描（DT=0.002, b11=100, b12=20, a1=0.5, a2=1.5, sigma=0.05, b13=0）")
    print("=" * 82)
    print("  %6s %9s %8s %8s %8s %9s %8s"
          % ("w0", "J", "acc", "err", "u", "翻转次数", "翻转Hz"))
    for w0 in (10, 20, 40, 80, 110, 160, 200):
        th = np.array([150.0, 0.01, float(w0), 100.0, 20.0, 0.0, 0.5, 1.5, 0.05])
        d = sim(th)
        print("  %6d %9.3f %8.3f %8.4f %8.3f %9d %8.2f"
              % (w0, d["J"], d["acc"], d["err"], d["u"], d["flips"], d["flip_hz"]))

    # ---------- C. 量测低通：能否压掉抖振 ----------
    print("\n" + "=" * 82)
    print("C. 量测一阶低通（MID，DT=0.002）")
    print("=" * 82)
    print("  %8s %9s %8s %8s %8s %9s" % ("截止Hz", "J", "acc", "err", "u", "翻转Hz"))
    for fhz in (0.0, 20.0, 50.0, 100.0, 250.0):
        d = sim(mid, filt_hz=fhz)
        print("  %8.0f %9.3f %8.3f %8.4f %8.3f %9.2f"
              % (fhz, d["J"], d["acc"], d["err"], d["u"], d["flip_hz"]))

    # ---------- D. 增益扫描：抖振是否由 b11*b12 乘积触发 ----------
    print("\n" + "=" * 82)
    print("D. b11 × b12 扫描（其余=LB: r=10,h0=0.001,w0=20,a1=0.3,a2=1,sigma=0.01）")
    print("=" * 82)
    print("  %6s %6s %9s %8s %8s %9s" % ("b11", "b12", "J", "acc", "err", "翻转Hz"))
    for b11 in (2, 5, 10, 20, 50, 100, 300):
        for b12 in (1, 5, 20):
            th = np.array([10.0, 0.001, 20.0, float(b11), float(b12), 0.0, 0.3, 1.0, 0.01])
            d = sim(th)
            print("  %6d %6d %9.3f %8.3f %8.4f %9.2f"
                  % (b11, b12, d["J"], d["acc"], d["err"], d["flip_hz"]))

    print("\n总耗时 %.1f s" % (time.time() - t00))


if __name__ == "__main__":
    main()
