"""
ADRC 地形复诊断 第 2 步 —— 定位"为什么几乎所有控制器都 J≈13-14"

第 1 步已确认的事实：
  - u≡0 的 J = 0.3102（acc=0.079, err=0.876, u=0）
  - LB 的 J = 5.199（acc=7.29, err=0.184, u=7.72，饱和 0.8%）—— 跟踪好但加速度爆
  - MID 的 J = 14.25（acc=20.0, u=20.0，饱和 100%）—— 输出钉在限幅上
  - 手工"正常"控制器（b11=100..500）同样 100% 饱和，J≈13

待判定的三个候选机制（互斥/可叠加）：
  H-A  执行器限幅 ±20 与 Table 3 的增益量级（b11 到 500）不匹配 → 所有高增益点 bang-bang
  H-B  fal(e1, a1=0.3, sigma=0.01) 在 e≈0 处导数发散 → 即使小增益也高频抖振
  H-C  适应度本身语义错位（0.6 权重给加速度、0.3 给误差）→ u≡0 天然占优
本脚本用三组对照分离：改限幅 / 改 sigma / 改权重。
"""
import sys
import time
from pathlib import Path

import numpy as np
from scipy.optimize import minimize

sys.path.insert(0, str(Path(__file__).resolve().parent))
import adrc_pipeline as ap  # noqa: E402

DT, N = ap.DT, ap.N_STEP


def sim(theta, noise_seed=0, noise_amp=0.01, clip=20.0, use_b13=True,
        zero_control=False, w=(0.6, 0.3, 0.1), keep=False):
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
    acc, err, us, ts = [], [], [], []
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
            u = float(np.clip((u0 - z[2]) / ap.B, -clip, clip))
            if abs(u) >= 0.999 * clip:
                sat += 1

        if not np.isfinite(u) or abs(plant[0]) > 1e6 or abs(u) > 1e6 or abs(z[2]) > 1e9:
            return dict(J=1e6, acc=np.nan, err=np.nan, u=np.nan, umax=np.nan,
                        sat=1.0, diverge=True)

        acc.append(y_acc); err.append(plant[0] - ref); us.append(u)
        if keep:
            ts.append(t)

    rms = lambda a: float(np.sqrt(np.mean(np.square(a))))
    ra, re_, ru = rms(acc), rms(err), rms(us)
    d = dict(J=w[0] * ra + w[1] * re_ + w[2] * ru, acc=ra, err=re_, u=ru,
             umax=float(np.max(np.abs(us))), sat=sat / N, diverge=False)
    if keep:
        d["trace"] = dict(t=np.array(ts), y=np.array(err) + np.array(
            [ap.reference(x) for x in ts]), u=np.array(us), err=np.array(err), acc=np.array(acc))
    return d


def main():
    t00 = time.time()
    mid = ap.decode(np.full(ap.DIM, 0.5))

    # ---------- A. 时域轨迹：LB 的加速度为什么会到 7.3 ----------
    print("=" * 78)
    print("A. 轨迹对照（每 0.25 s 采样）")
    print("=" * 78)
    for tag, th in (("LB", ap.LB), ("MID", mid)):
        d = sim(th, keep=True)
        tr = d["trace"]
        idx = [int(x / DT) for x in np.arange(0, 10.001, 0.25)]
        print("\n  [%s]  J=%.3f acc=%.3f err=%.4f u=%.3f" % (tag, d["J"], d["acc"], d["err"], d["u"]))
        print("     t:  " + " ".join("%6.2f" % tr["t"][i] for i in idx[:20]))
        print("     y:  " + " ".join("%6.3f" % tr["y"][i] for i in idx[:20]))
        print("     u:  " + " ".join("%6.2f" % tr["u"][i] for i in idx[:20]))
        # u 的符号翻转次数（抖振指标）
        s = np.sign(np.round(tr["u"], 3))
        s = s[s != 0]
        flips = int(np.sum(np.abs(np.diff(s)) > 0)) if s.size > 1 else 0
        print("     u 符号翻转 %d 次 / %d 步" % (flips, N))

    # ---------- B. 限幅敏感性（H-A）----------
    print("\n" + "=" * 78)
    print("B. 假设 H-A：执行器限幅 ±20 是否卡住了所有点")
    print("=" * 78)
    rng = np.random.default_rng(7)
    xs = rng.random((15, ap.DIM))
    print("  %-6s %10s %10s %10s   %s" % ("点", "clip=20", "clip=200", "clip=2000", "饱和率(20/200)"))
    rows = [("LB", ap.LB), ("MID", mid), ("UB", ap.UB)] + \
           [("R%02d" % i, ap.decode(x)) for i, x in enumerate(xs)]
    flips_b, flips_c = 0, 0
    for tag, th in rows:
        a = sim(th, clip=20.0); b = sim(th, clip=200.0); c = sim(th, clip=2000.0)
        if b["J"] < 0.31: flips_b += 1
        if c["J"] < 0.31: flips_c += 1
        print("  %-6s %10.3f %10.3f %10.3f   %5.1f%% / %5.1f%%"
              % (tag, a["J"], b["J"], c["J"], 100 * a["sat"], 100 * b["sat"]))
    print("  → clip=200 时 J<0.31 的点数: %d/%d ; clip=2000: %d/%d"
          % (flips_b, len(rows), flips_c, len(rows)))

    # ---------- C. sigma / a1 抖振（H-B）----------
    print("\n" + "=" * 78)
    print("C. 假设 H-B：fal(e1, a1, sigma) 在 e≈0 处的抖振")
    print("=" * 78)
    print("  fal(1e-3, a1, sigma) 随 a1/sigma 的取值（a1 越小、sigma 越小，输出越大）")
    print("  %6s %8s %10s %10s %10s" % ("a1", "sigma", "e=1e-4", "e=1e-3", "e=1e-2"))
    for a1 in (0.3, 0.5, 0.75, 1.0):
        for sg in (0.01, 0.05, 0.2):
            print("  %6.2f %8.2f %10.5f %10.5f %10.5f"
                  % (a1, sg, ap.fal(1e-4, a1, sg), ap.fal(1e-3, a1, sg), ap.fal(1e-2, a1, sg)))
    print("\n  同一 b11/b12，仅改 a1、sigma（b13=0，clip=20）：")
    print("  %6s %8s %10s %8s %8s" % ("a1", "sigma", "J", "acc", "u"))
    for a1 in (0.3, 0.5, 1.0):
        for sg in (0.01, 0.1, 0.2):
            th = np.array([150.0, 0.01, 100.0, 100.0, 20.0, 0.0, a1, 1.5, sg])
            d = sim(th)
            print("  %6.2f %8.2f %10.3f %8.3f %8.3f" % (a1, sg, d["J"], d["acc"], d["u"]))

    # ---------- D. 权重敏感性（H-C）----------
    print("\n" + "=" * 78)
    print("D. 假设 H-C：指标权重对排序的影响")
    print("=" * 78)
    schemes = {"原(0.6,0.3,0.1)": (0.6, 0.3, 0.1),
               "等权(1/3)": (1 / 3, 1 / 3, 1 / 3),
               "重跟踪(0.2,0.7,0.1)": (0.2, 0.7, 0.1),
               "纯跟踪(0,1,0)": (0.0, 1.0, 0.0)}
    cand = [("u≡0", None), ("LB", ap.LB), ("MID", mid), ("UB", ap.UB)]
    for b11 in (10, 20, 50, 100):
        cand.append(("b11=%d" % b11,
                     np.array([150.0, 0.01, 100.0, float(b11), 10.0, 0.0, 0.5, 1.5, 0.05])))
    print("  %-10s" % "方案" + "".join("%14s" % k for k in schemes))
    for tag, th in cand:
        vals = []
        for k, w in schemes.items():
            if th is None:
                d = sim(mid, zero_control=True, w=w)
            else:
                d = sim(th, w=w)
            vals.append(d["J"])
        print("  %-10s" % tag + "".join("%14.4f" % v for v in vals))

    # ---------- E. 决定性问题：在 Table 3 范围内能否找到 J<0.31 ----------
    print("\n" + "=" * 78)
    print("E. 局部精修：从网格最优出发的 Nelder-Mead（8 维，b13 固定 0）")
    print("=" * 78)

    def obj8(x8, clip=20.0):
        th = np.concatenate([x8[:5], [0.0], x8[5:]])
        return sim(th, clip=clip)["J"]

    x0 = np.array([0.7, 0.2, 0.45, 0.18, 0.15, 0.3, 0.5, 0.2])  # 前一步网格最优附近
    for clip in (20.0, 200.0):
        t0 = time.time()
        res = minimize(obj8, x0, args=(clip,), method="Nelder-Mead",
                       options=dict(maxiter=120, xatol=1e-2, fatol=1e-3))
        th = np.concatenate([res.x[:5], [0.0], res.x[5:]])
        print("  clip=%-6.0f → J_min=%.4f  (%.0f s, %d 次评估)"
              % (clip, res.fun, time.time() - t0, res.nfev))
        print("            θ: " + " ".join("%s=%.3f" % (n, v)
                                            for (n, _, _, _), v in zip(ap.PARAM_SPEC, th)))
        d = sim(th, clip=clip)
        print("            分解 acc=%.4f err=%.4f u=%.4f 饱和=%.1f%%"
              % (d["acc"], d["err"], d["u"], 100 * d["sat"]))

    print("\n总耗时 %.1f s" % (time.time() - t00))


if __name__ == "__main__":
    main()
