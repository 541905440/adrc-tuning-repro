# -*- coding: utf-8 -*-
"""
probe_channel.py — a 的残余显著性来自哪条通道：控制律，还是观测器
==================================================================
§5.3 的实测结果：增益坐标在 Plant A 上把 a1/a2 的 |t| 打到 0.25/0.37，
在 Plant B 上只打到 3.69/4.55。机制未定（驻留假说已被 probe_dwell 推翻：
两对象 |e1|、|e2| ≤ δ 的占比都是 1.000）。

本脚本不去猜，直接做 2×2 消融，把 a 的效应按通道拆开：

    控制律非线性      控制律线性(a→1, b→g)
ESO 非线性    baseline            V_C
ESO 线性(a→1) V_E                 V_CE

判据（预先写定，结果出来不解释成别的东西）：
  · V_C 与 baseline 逐点 J 相同 ⇒ 控制律通道的 a 被 g 完全吸收，GDR 成立；
    若 V_C 有系统差，差值就是控制律在 |e|>δ 区的贡献。
  · V_E 与 baseline 的差 ⇒ 观测器通道的 a 的贡献（未补偿 b2/b3，是干预不是
    等效变换，故只读量级与方向，不读绝对符号）。
  · 若 |V_C−base| ≪ |V_E−base| ⇒ 残余显著性属观测器通道，机制确认。
  · 若两者都大 ⇒ 机制为多通道，正文不得归因于单一通道。

另记录一个结构性事实：ESO 的 a1 只缩放 z2 通道（b2·κ1）、a2 只缩放 z3 通道
（b3·κ2），而 w0 同时缩放 b1=3w0、b2=3w0²、b3=w0³。除非 a1=a2，否则不存在
单一 w0 同时替代两个缩放因子 —— 这就是"不可吸收"的代数理由。

用法
    python probe_channel.py [--n 200]
输出
    results/probe_channel.json
"""
import argparse
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import adrc_model as m      # noqa: E402
import adrc_pipeline as ap  # noqa: E402

SEED = 2026
PLANT_B = dict(a1p=5.6569, a2p=8.0, b=0.2)


def lhs(n, dim, rng):
    cut = (np.arange(n)[:, None] + rng.random((n, dim))) / n
    for j in range(dim):
        rng.shuffle(cut[:, j])
    return cut


def to_gain_coords(th):
    """b -> g = b*delta^(a-1)，其余不动。用于控制律的等效线性化。"""
    t = np.array(th, dtype=float)
    d = t[8]
    t[3] = t[3] * d ** (t[6] - 1.0)   # g11
    t[4] = t[4] * d ** (t[7] - 1.0)   # g12
    return t


def run(X, tag, **plant):
    J0, JC, JE, JCE, JEC = [], [], [], [], []
    frac_out, energy_out = [], []
    for x in X:
        th = ap.decode(x)
        g = to_gain_coords(th)
        try:
            d0 = m.simulate(th, fal_mode="std", keep_e=True, **plant)            # baseline（带误差轨迹）
            dC = m.simulate(g, fal_mode="std", linear_nlsef=True, **plant)       # 控制律等效线性
            dE = m.simulate(th, fal_mode="std", linear_eso=True, **plant)        # ESO 线性（未补偿）
            dCE = m.simulate(g, fal_mode="std", linear_eso=True,
                             linear_nlsef=True, **plant)                        # 都线性（未补偿）
            dEC = m.simulate(th, fal_mode="std", linear_eso=True,
                             eso_comp=True, **plant)                            # ESO 线性 + 增益补偿
        except Exception:
            continue
        vals = [d.get("J") for d in (d0, dC, dE, dCE, dEC)]
        if any(v is None or not np.isfinite(v) for v in vals):
            continue
        J0.append(vals[0]); JC.append(vals[1]); JE.append(vals[2])
        JCE.append(vals[3]); JEC.append(vals[4])
        e = np.asarray(d0.get("e_trace") or [], dtype=float)
        if e.size:
            dl = float(th[8])
            out1 = np.abs(e[:, 0]) > dl
            out2 = np.abs(e[:, 1]) > dl
            frac_out.append(float((out1 | out2).mean()))
            tot = float(np.abs(e[:, 0]).sum() + np.abs(e[:, 1]).sum())
            ex = float((np.abs(e[:, 0]) * out1).sum() + (np.abs(e[:, 1]) * out2).sum())
            energy_out.append(ex / tot if tot > 0 else 0.0)
        else:
            frac_out.append(float("nan")); energy_out.append(float("nan"))

    J0, JC, JE, JCE, JEC = map(np.array, (J0, JC, JE, JCE, JEC))
    dC = JC - J0     # 控制律通道（等效线性化，应≡0）
    dE = JE - J0     # ESO 通道（未补偿，混合了 w0 混淆）
    dCE = JCE - J0   # 两通道同时
    dEC = JEC - J0   # ESO 线性 + 补偿（应≡0，证明 a 在观测器里只是增益）

    def q(v):
        return dict(median=float(np.median(v)), mean=float(v.mean()),
                    abs_median=float(np.median(np.abs(v))),
                    q25=float(np.quantile(v, .25)), q75=float(np.quantile(v, .75)),
                    frac_identical=float((v == 0).mean()))

    fo = np.array(frac_out); eo = np.array(energy_out)
    ok = np.isfinite(eo) & np.isfinite(dC)
    corr = float(np.corrcoef(np.abs(dC[ok]), eo[ok])[0, 1]) if ok.sum() > 4 else float("nan")
    hi = eo[ok] > np.median(eo[ok]) if ok.sum() > 4 else np.zeros(0, bool)
    lo = ~hi
    out = dict(tag=tag, n=len(J0),
               frac_out_median=float(np.nanmedian(fo)),
               energy_out_median=float(np.nanmedian(eo)),
               energy_out_q90=float(np.nanquantile(eo, .9)),
               corr_absdctrl_energy=corr,
               abs_dctrl_hi_energy=float(np.median(np.abs(dC[ok][hi]))) if hi.any() else float("nan"),
               abs_dctrl_lo_energy=float(np.median(np.abs(dC[ok][lo]))) if lo.any() else float("nan"),
               logJ0_median=float(np.median(np.log10(J0))),
               d_control=q(dC), d_eso=q(dE), d_both=q(dCE),
               d_eso_comp=q(dEC),
               max_abs_d_control=float(np.abs(dC).max()),
               max_abs_d_eso_comp=float(np.abs(dEC).max()),
               ratio_control_over_eso=float(
                   np.median(np.abs(dC)) / max(np.median(np.abs(dE)), 1e-15)))
    print("%s  n=%d  log10J0 中位=%.3f" % (tag, out["n"], out["logJ0_median"]))
    print("   Δ控制律 中位=%+.5f |中位|=%.5f 逐点相同 %.1f%%"
          % (out["d_control"]["median"], out["d_control"]["abs_median"],
             100 * out["d_control"]["frac_identical"]))
    print("   Δ观测器 中位=%+.5f |中位|=%.5f IQR=[%.5f, %.5f]"
          % (out["d_eso"]["median"], out["d_eso"]["abs_median"],
             out["d_eso"]["q25"], out["d_eso"]["q75"]))
    print("   Δ两者   |中位|=%.5f" % out["d_both"]["abs_median"])
    print("   ΔESO+补偿 中位=%+.3e  逐点相同 %.1f%%  max|Δ|=%.2e"
          % (out["d_eso_comp"]["median"], 100 * out["d_eso_comp"]["frac_identical"],
             out["max_abs_d_eso_comp"]))
    print("   max|Δ控制律|=%.2e" % out["max_abs_d_control"])
    print("   越界步占比 中位=%.4f  IAE 越界能量占比 中位=%.4f  q90=%.4f"
          % (out["frac_out_median"], out["energy_out_median"], out["energy_out_q90"]))
    print("   corr(|Δ控制律|, 越界能量占比)=%+.3f  | high-E %.2e vs low-E %.2e"
          % (out["corr_absdctrl_energy"], out["abs_dctrl_hi_energy"],
             out["abs_dctrl_lo_energy"]))
    print("   |Δ控制律| / |Δ观测器| = %.3f" % out["ratio_control_over_eso"])
    return out


def main():
    ap_ = argparse.ArgumentParser()
    ap_.add_argument("--n", type=int, default=200)
    args = ap_.parse_args()

    rng = np.random.default_rng(SEED)
    X = lhs(args.n, m.DIM, rng)

    print("a 的效应按通道分解（fal_mode=std，同一批 LHS 点）\n")
    A = run(X, "Plant A")
    B = run(X, "Plant B", **PLANT_B)

    p = os.path.join(HERE, "results", "probe_channel.json")
    with open(p, "w", encoding="utf-8") as fh:
        json.dump(dict(plantA=A, plantB=B, plantB_spec=PLANT_B, n=args.n), fh,
                  ensure_ascii=False, indent=1)
    print("\n已写入 results/probe_channel.json")


if __name__ == "__main__":
    main()
