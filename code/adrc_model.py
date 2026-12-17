"""
ADRC 整定模型 v3 —— Stage 0 内核（离散控制器 + ZOH 精确对象）

为什么要 v3
-----------
v2（RK4 连续积分）仍是一阶收敛：因为 TD 与零阶保持控制本身是一阶的。
继续缩步长只能逼近"某个连续理想"，而这个理想**并不是要仿真的对象**——
真实的数字控制器就是按固定周期 Ts 采样的。

v3 换成标准的"离散控制器 + 精确对象"协同仿真：
  · 控制器（TD / ESO / NLSEF）按 Ts 采样，天然离散，不存在积分误差；
  · 被控对象是线性二阶，在 u、d 于 Ts 内保持常值的假设下有**解析解**（ZOH 精确），
    因而完全没有积分误差；
  · ESO 的线性部分也用 ZOH 精确离散（否则 β3=ω0³ 达 8e6，在 Ts=1e-3 下前向欧拉必爆），
    非线性项按步首值 ZOH。

于是 J 是 θ 的**良定义函数**，不再依赖"步长"这个人为参数。剩下的唯一采样参数 Ts
是物理量（控制器周期），按 S0.0 的要求检查其敏感性即可。

与 adrc_pipeline.py 的关系
--------------------------
控制律结构不变。前一版（v2，连续 RK4）保留为 adrc_model_v2_audit.py 供审计。
忠实性闸仍可在 integrator="euler" 下复现 adrc_pipeline.py 的数值（1e-15 级）。

量纲假设（同 v1/v2）
  D1 参考 0.01 m；D2 噪声默认 0；D3 b=1/15，u∈±2000 N；D4 β13 用滤波微分。

ESO 的 ZOH 推导
  z' = A z + g,  A = [[-β1,1,0],[-β2,0,1],[-β3,0,0]], g = [0, β2(z1-fal1)+b·u, β3(z1-fal2)]
  z_{k+1} = Ad z_k + Bd g_k,  Ad = exp(A·Ts),  Bd = A^{-1}(Ad - I)
  A 有三重特征值 -w0，故 Ad = e^{-w0·Ts}(I + N·Ts + N²·Ts²/2), N = A + w0·I, N³=0。
"""
from __future__ import annotations

import math
import sys
from pathlib import Path

import numpy as np

_HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(_HERE))
import adrc_pipeline as ap  # noqa: E402

PARAM_SPEC = ap.PARAM_SPEC
DIM = ap.DIM
LB, UB = ap.LB, ap.UB
PENALTY = 1e6

DEF = dict(
    Ts=1.25e-4,       # 工作采样步长（见 S0.0 判定：ESO 非线性部分需 w0*Ts≤0.014）
    t_end=10.0,
    ref_amp=0.01,
    dist_amp=0.005,
    a1p=2.0, a2p=3.0,
    b=1.0 / 15.0,
    clip=2000.0,
    noise=0.0,
    seed=0,
    b13_mode="filt",
    plant="zoh",      # zoh（精确）| euler（仅忠实性闸）
    eso="euler",      # euler（工作）| zoh（已验证对非线性输入仅一阶，不如 euler 稳）
    sample="pre",     # pre（步首采样，物理正确）| post（ap 的做法，仅忠实性闸）
    fal_mode="paper", # paper（原文 Eq.35 字面）| std（连续版）
    linear_eso=False,  # True: ESO 内 fal 退化为线性（a→1），仅用于通道消融
    linear_nlsef=False, # True: 控制律内 fal 退化为线性，仅用于通道消融
    eso_comp=False,    # True: linear_eso 时把 b2,b3 乘以 δ^(a−1) 以保持等效观测器增益
)

LEGACY = dict(Ts=2e-3, ref_amp=1.0, dist_amp=0.5, b=1.0, clip=20.0, noise=0.01,
              b13_mode="raw", plant="euler", eso="euler", sample="post",
              fal_mode="paper")


def _sign(x):
    return 1.0 if x > 0 else (-1.0 if x < 0 else 0.0)


def _fhan(x1, x2, r, h):
    d = r * h
    d0 = d * h
    y = x1 + h * x2
    a0 = math.sqrt(d * d + 8.0 * r * abs(y))
    a = (x2 + (a0 - d) * 0.5 * _sign(y)) if abs(y) > d0 else (x2 + y / h)
    return -r * _sign(a) if abs(a) > d else -r * a / d


def _fal(e, a, delta, mode="paper"):
    """fal 非线性增益。

    mode="paper"：原文 Eq.35 字面写法 e/delta^(a-1)。
                  注意：该式在 |e|=delta 处**不连续**（a=0.3,delta=0.011 时两分支相差
                  552 倍），且与 fal 的设计意图"小误差大增益"相反（线性区实为衰减）。
    mode="std"  ：标准写法 e/delta^(1-a)，在 |e|=delta 处精确连续，线性区放大。
                  韩京清原始定义即此式。
    两种模式在 a=1 时恒等。默认 paper 是为保持对原文的忠实性；对比见 stage3_fal.py。
    """
    ae = abs(e)
    if ae <= delta:
        if mode == "std":
            return e / (delta ** (1.0 - a))
        return e / (delta ** (a - 1.0))
    return (ae ** a) * _sign(e)


def _zoh_plant(Ts, a1p, a2p, bp):
    """二阶对象 y'' = -a1*y' - a2*y + bp*u + d 的 ZOH 精确离散（2x2）。"""
    s = 0.5 * a1p
    disc = a2p - s * s
    if disc > 1e-12:
        wn = math.sqrt(disc)
        e = math.exp(-s * Ts)
        c, si = math.cos(wn * Ts), math.sin(wn * Ts)
        Ad = np.array([[e * (c + s / wn * si), e * si / wn],
                       [-e * a2p / wn * si, e * (c - s / wn * si)]])
    else:                                   # 临界阻尼兜底
        e = math.exp(-s * Ts)
        Ad = np.array([[e * (1 + s * Ts), e * Ts],
                       [-e * a2p * Ts, e * (1 - s * Ts)]])
    Ainv = np.array([[-a1p / a2p, -1.0 / a2p], [1.0, 0.0]])
    Bd_u = Ainv @ (Ad - np.eye(2)) @ np.array([0.0, bp])
    Bd_d = Ainv @ (Ad - np.eye(2)) @ np.array([0.0, 1.0])
    return Ad, Bd_u, Bd_d


def _zoh_eso(Ts, w0):
    """ESO 线性部分的 ZOH 精确离散（3x3），三重极点 -w0，N³=0。"""
    b1, b2, b3 = 3.0 * w0, 3.0 * w0 ** 2, w0 ** 3
    A = np.array([[-b1, 1.0, 0.0], [-b2, 0.0, 1.0], [-b3, 0.0, 0.0]])
    N = A + w0 * np.eye(3)
    Ad = math.exp(-w0 * Ts) * (np.eye(3) + N * Ts + N @ N * (Ts * Ts / 2.0))
    Bd = np.linalg.inv(A) @ (Ad - np.eye(3))
    return b1, b2, b3, Ad, Bd


def simulate(theta, zero_control=False, keep=False, keep_e=False, **kw):
    cfg = dict(DEF)
    cfg.update(kw)
    Ts, t_end = cfg["Ts"], cfg["t_end"]
    ref_amp, dist_amp = cfg["ref_amp"], cfg["dist_amp"]
    bp, clip, namp = cfg["b"], cfg["clip"], cfg["noise"]
    a1p, a2p = cfg["a1p"], cfg["a2p"]
    raw_e3 = (cfg["b13_mode"] != "filt")
    fmode = cfg.get("fal_mode", "paper")
    use_zoh_plant = (cfg["plant"] == "zoh")
    use_zoh_eso = (cfg["eso"] == "zoh")

    # ---- 留出场景的三个可选钩子（默认全部关闭，行为与原实现逐位一致）----
    # ref_tab / dist_tab: [(t0, amp), ...]，t >= t0 时取该段幅值；None 表示沿用原阶梯
    # gain: 对象增益相对标称值的倍数。只改对象，不改控制器里的 b0 = 1/bp，
    #       因此 gain != 1 等价于模型失配（用于鲁棒性评估）。
    ref_tab = cfg.get("ref_tab")
    dist_tab = cfg.get("dist_tab")
    gain = float(cfg.get("gain", 1.0))
    bp_plant = bp * gain
    ref_scale = abs(ref_amp)
    for _tab in (ref_tab,):
        if _tab:
            ref_scale = max([abs(a) for _, a in _tab] + [ref_scale])

    r, h0, w0, b11, b12, b13, a1, a2, sigma = [float(v) for v in theta]
    n = int(round(t_end / Ts))
    b0_inv = 1.0 / bp
    tau = max(h0, 1.0 / w0) if w0 > 0 else h0

    if use_zoh_plant:
        Ad, Bd_u, Bd_d = _zoh_plant(Ts, a1p, a2p, bp_plant)
        a00, a01, a10, a11 = Ad[0, 0], Ad[0, 1], Ad[1, 0], Ad[1, 1]
        bu0, bu1, bd0, bd1 = Bd_u[0], Bd_u[1], Bd_d[0], Bd_d[1]
    if use_zoh_eso:
        b1, b2, b3, Ae, Be = _zoh_eso(Ts, w0)
        e00, e01, e02 = Ae[0, 0], Ae[0, 1], Ae[0, 2]
        e10, e11, e12 = Ae[1, 0], Ae[1, 1], Ae[1, 2]
        e20, e21, e22 = Ae[2, 0], Ae[2, 1], Ae[2, 2]
        g00, g01, g02 = Be[0, 0], Be[0, 1], Be[0, 2]
        g10, g11, g12 = Be[1, 0], Be[1, 1], Be[1, 2]
        g20, g21, g22 = Be[2, 0], Be[2, 1], Be[2, 2]
    else:
        b1, b2, b3 = 3.0 * w0, 3.0 * w0 ** 2, w0 ** 3
        if cfg["eso_comp"] and cfg["linear_eso"]:
            # 线性化后 fal→e，若不补偿则观测器增益被改；这里乘回 κ 保持等效
            b2 *= sigma ** (a1 - 1.0)
            b3 *= sigma ** (a2 - 1.0)

    rng = np.random.default_rng(cfg["seed"])
    gauss = rng.standard_normal

    y = 0.0; yd = 0.0
    v1 = 0.0; v2 = 0.0
    z1 = 0.0; z2 = 0.0; z3 = 0.0
    e2f = 0.0; e2p = 0.0
    u = 0.0

    s_acc = s_err = s_u = s_iae = s_itae = s_ise = 0.0
    s_mid = s_end = s_umid = s_uend = 0.0
    n_mid = n_end = 0
    umax = 0.0
    sat = sat_early = 0
    n_early = min(n, max(1, int(round(0.5 / Ts))))
    prev_sign = 0; flips = 0
    ymax = 0.0; s_yend = 0.0; n_yend = 0      # 超调与末值
    tvu = 0.0; u_prev = 0.0                    # 控制量总变差 TV(u)
    ys = [] if keep else None
    # keep_e：按固定步长抽样记录 ESO 误差 (e1,e2)，用于测 fal 线性区内外的驻留时间。
    # 只记录、不参与任何反馈计算，因此不改变动力学与原结果。
    es = [] if keep_e else None

    for k in range(n):
        t = k * Ts
        if ref_tab is None:
            ref = 0.0 if t < 1.0 else ref_amp
        else:
            ref = 0.0
            for _t0, _a in ref_tab:      # 表格按 t0 升序
                if t >= _t0:
                    ref = _a
                else:
                    break
        if dist_tab is None:
            dist = 0.0 if t < 5.0 else dist_amp
        else:
            dist = 0.0
            for _t0, _a in dist_tab:
                if t >= _t0:
                    dist = _a
                else:
                    break
        pre_sample = (cfg["sample"] == "pre")
        if pre_sample:
            y_meas = (y + namp * gauss()) if namp else y

        # --- TD（离散 fhan，与 ap 一致：用旧状态同时更新）---
        v1n = v1 + Ts * v2
        v2n = v2 + Ts * _fhan(v1 - ref, v2, r, h0)
        v1, v2 = v1n, v2n

        # --- 对象 ---
        y_acc = -a2p * y - a1p * yd + bp_plant * u + dist
        if use_zoh_plant:
            y, yd = (a00 * y + a01 * yd + bu0 * u + bd0 * dist,
                     a10 * y + a11 * yd + bu1 * u + bd1 * dist)
        else:
            k1y = yd
            k1v = -a1p * yd - a2p * y + bp_plant * u + dist
            my = y + 0.5 * Ts * k1y
            mv = yd + 0.5 * Ts * k1v
            y_acc = -a1p * mv - a2p * my + bp_plant * u + dist
            y = y + Ts * mv
            yd = yd + Ts * y_acc

        if not pre_sample:
            y_meas = (y + namp * gauss()) if namp else y

        # --- ESO ---
        e = z1 - y_meas
        f1 = _fal(e, 1.0 if cfg["linear_eso"] else a1, sigma, fmode)
        f2 = _fal(e, 1.0 if cfg["linear_eso"] else a2, sigma, fmode)
        if use_zoh_eso:
            g1 = 0.0
            g2 = b2 * (z1 - f1) + bp * u
            g3 = b3 * (z1 - f2)
            z1, z2, z3 = (e00 * z1 + e01 * z2 + e02 * z3 + g00 * g1 + g01 * g2 + g02 * g3,
                          e10 * z1 + e11 * z2 + e12 * z3 + g10 * g1 + g11 * g2 + g12 * g3,
                          e20 * z1 + e21 * z2 + e22 * z3 + g20 * g1 + g21 * g2 + g22 * g3)
        else:
            z1n = z1 + Ts * (z2 - b1 * e)
            z2n = z2 + Ts * (z3 - b2 * f1 + bp * u)
            z3n = z3 + Ts * (-b3 * f2)
            z1, z2, z3 = z1n, z2n, z3n

        # --- NLSEF（与 ap 一致：ESO 之后算，供下一步）---
        if zero_control:
            u = 0.0
        else:
            e1 = v1 - z1
            e2 = v2 - z2
            if raw_e3:
                e3 = (e2 - e2p) / Ts
            else:
                e3 = (e2 - e2f) / tau
            e2p = e2
            e2f = e2f + Ts * (e2 - e2f) / tau
            _an = 1.0 if cfg["linear_nlsef"] else a1
            _am = 1.0 if cfg["linear_nlsef"] else a2
            u0 = b11 * _fal(e1, _an, sigma, fmode) + b12 * _fal(e2, _am, sigma, fmode) + b13 * e3
            u = (u0 - z3) * b0_inv
            if keep_e and (k % 10) == 0:
                es.append((e1, e2))
            if u > clip:
                u = clip; sat += 1
                if k < n_early:
                    sat_early += 1
            elif u < -clip:
                u = -clip; sat += 1
                if k < n_early:
                    sat_early += 1

        if (not math.isfinite(u)) or (not math.isfinite(y)) or abs(y) > 100.0 * ref_scale:
            return dict(J=PENALTY, acc=float("nan"), err=float("nan"), u=float("nan"),
                        iae=float("nan"), itae=float("nan"), ise=float("nan"),
                        umax=float("nan"), sat=1.0, sat_early=1.0, flips=0, hz=0.0,
                        diverge=True, unstable=True, n=n)

        err = y - ref
        s_acc += y_acc * y_acc; s_err += err * err; s_u += u * u
        s_iae += abs(err); s_itae += t * abs(err); s_ise += err * err
        au = abs(u)
        if au > umax:
            umax = au
        if 2.0 <= t < 4.0:
            s_mid += err * err; s_umid += u * u; n_mid += 1
        elif t >= 8.0:
            s_end += err * err; s_uend += u * u; n_end += 1
        if t >= 1.0 and y > ymax:
            ymax = y
        tvu += abs(u - u_prev); u_prev = u
        if t >= 8.0:
            s_yend += y; n_yend += 1
        sgn = 1 if u > 1e-12 else (-1 if u < -1e-12 else 0)
        if sgn != 0:
            if prev_sign != 0 and sgn != prev_sign:
                flips += 1
            prev_sign = sgn
        if keep:
            ys.append((t, y, ref, u, y_acc))

    sq = math.sqrt
    e_mid = sq(s_mid / n_mid) if n_mid else 0.0
    e_end = sq(s_end / n_end) if n_end else 0.0
    u_mid = sq(s_umid / n_mid) if n_mid else 0.0
    u_end = sq(s_uend / n_end) if n_end else 0.0
    unstable = ((e_mid > 1e-12 and e_end > 2.0 * e_mid) or
                (u_mid > 1e-9 and u_end > 2.0 * u_mid))
    if unstable:
        return dict(J=PENALTY, acc=float("nan"), err=e_end, u=u_end,
                    iae=float("nan"), itae=float("nan"), ise=float("nan"),
                    umax=umax, sat=sat / n, sat_early=sat_early / n_early if n_early else 0.0,
                    flips=flips, hz=flips / 2.0 / t_end, diverge=True, unstable=True,
                    n=n, e_mid=e_mid, e_end=e_end, u_mid=u_mid, u_end=u_end)

    return dict(
        J=0.6 * sq(s_acc / n) + 0.3 * sq(s_err / n) + 0.1 * sq(s_u / n),
        acc=sq(s_acc / n), err=sq(s_err / n), u=sq(s_u / n),
        iae=s_iae / n, itae=s_itae / n, ise=s_ise / n, umax=umax,
        sat=sat / n, sat_early=(sat_early / n_early if n_early else 0.0),
        flips=flips, hz=flips / 2.0 / t_end, diverge=False, unstable=False, n=n,
        e_mid=e_mid, e_end=e_end, u_mid=u_mid, u_end=u_end,
        ymax=ymax, yend=(s_yend / n_yend if n_yend else float("nan")),
        tvu=tvu, tvu_rate=(tvu / (u_end * n) if (n_yend and u_end > 1e-12) else float("nan")),
        **({"trace": ys} if keep else {}),
        **({"e_trace": es} if keep_e else {}),
    )


def u_ss(ref_amp, b, a2p=3.0, dist_amp=0.005):
    return (a2p * ref_amp - dist_amp) / b


def fidelity(verbose=True):
    rng = np.random.default_rng(123)
    cases = [("LB", ap.LB), ("UB", ap.UB), ("MID", ap.decode(np.full(DIM, 0.5)))]
    cases += [("R%d" % i, ap.decode(rng.random(DIM))) for i in range(5)]
    worst = 0.0
    for tag, th in cases:
        t0 = th.copy(); t0[5] = 0.0
        a = ap.simulate(t0, noise_seed=0)[0]
        b = simulate(t0, seed=0, **LEGACY)["J"]
        rel = abs(a - b) / max(abs(a), 1e-12)
        worst = max(worst, rel)
        if verbose:
            print("    %-4s ap=%14.8f  v3=%14.8f  rel=%.2e" % (tag, a, b, rel))
    return worst


if __name__ == "__main__":
    import time
    print("=== 忠实性闸（LEGACY: euler + b13=0，对齐 adrc_pipeline.py）===")
    w = fidelity()
    print("  → 最大相对偏差 %.2e  %s" % (w, "OK" if w < 1e-12 else "!! 不忠实"))

    print("\n=== v3 默认（Ts=1e-3，ZOH 精确对象 + ZOH-ESO）===")
    th = ap.decode(np.full(DIM, 0.5))
    t0 = time.time(); d = simulate(th); t1 = time.time()
    print("  MID: J=%.6f acc=%.4f err=%.3e u=%.3f sat=%.2f%% flips=%d  %.3fs"
          % (d["J"], d["acc"], d["err"], d["u"], 100 * d["sat"], d["flips"], t1 - t0))
    print("  u_ss=%.4f N" % u_ss(DEF["ref_amp"], DEF["b"], dist_amp=DEF["dist_amp"]))
    z = simulate(ap.LB, zero_control=True)
    print("  u≡0: J=%.6f err=%.3e" % (z["J"], z["err"]))

    print("\n=== 一致性：ZOH-ESO vs 前向欧拉 ESO（Ts=1e-4，后者足够细以近似连续）===")
    for eso in ("zoh", "euler"):
        d = simulate(th, eso=eso, Ts=1e-4)
        print("  eso=%-6s J=%.6f err=%.3e u=%.3f" % (eso, d["J"], d["err"], d["u"]))
