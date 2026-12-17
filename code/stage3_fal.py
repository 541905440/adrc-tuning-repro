# -*- coding: utf-8 -*-
"""Stage 3：fal 定义对整定地形的影响（原文 Eq.35 字面 vs 标准连续版）。

动机：
  原文 Eq.35 的线性区写作 e/δ^(a−1)，该式在 |e|=δ 处**不连续**
  （a=0.3, δ=0.011 时两分支相差 552 倍），且与 fal"小误差大增益"的设计意图相反
  （线性区实为衰减：δ^(a−1)=23.6>1 作分母）。
  标准定义 e/δ^(1−a) 在 |e|=δ 处精确连续。

  若 Stage 1 观察到的"σ 主导稳定性（跨箱 47.9×）"是**由这个不连续造成**的，
  则换成连续版后：σ 的主导性应大幅下降，增益参数应恢复主导。

  这是一条可证伪的预测，本脚本就是它的检验。
  同一批 LHS 点、同一 seed、同一 Ts，只切换 fal_mode。
"""
import argparse, json, math, os, sys, time
import numpy as np

sys.path.insert(0, ".")
import adrc_model as m
import adrc_pipeline as ap

REF = m.DEF["ref_amp"]; T_END = m.DEF["t_end"]; CLIP = m.DEF["clip"]
LAM = 0.05
NAMES = [q[0] for q in m.PARAM_SPEC]


def lhs(n, dim, rng):
    cut = (np.arange(n)[:, None] + rng.random((n, dim))) / n
    for j in range(dim):
        rng.shuffle(cut[:, j])
    return cut


def run(mode, n, seed, Ts):
    rng = np.random.default_rng(seed)
    X = lhs(n, m.DIM, rng)
    out = []
    for x in X:
        th = ap.decode(x)
        d = m.simulate(th, Ts=Ts, fal_mode=mode)
        if d.get("diverge") or d.get("unstable"):
            out.append(dict(J=math.inf, theta=list(map(float, th)), u=None, err=None))
        else:
            J = d["iae"] / (REF * T_END) + LAM * d["u"] / CLIP
            out.append(dict(J=J, theta=list(map(float, th)), u=d["u"], err=d["err"]))
    return out


def spear(x, y):
    def rk(a):
        a = np.asarray(a, float)
        o = np.argsort(np.argsort(a)).astype(float)
        _, inv, cnt = np.unique(a, return_inverse=True, return_counts=True)
        for k in np.where(cnt > 1)[0]:
            idx = np.where(inv == k)[0]
            o[idx] = o[idx].mean()
        return o
    rx, ry = rk(x), rk(y)
    rx -= rx.mean(); ry -= ry.mean()
    dd = math.sqrt((rx ** 2).sum() * (ry ** 2).sum())
    return float((rx * ry).sum() / dd) if dd > 0 else float("nan")


def summarise(recs, tag):
    J = np.array([r["J"] for r in recs])
    F = np.isfinite(J)
    TH = np.array([r["theta"] for r in recs])
    n_un = int((~F).sum())
    print("\n  [%s] 失稳 %d/%d = %.1f%%" % (tag, n_un, len(recs), 100.0 * n_un / len(recs)))
    if F.sum() == 0:
        return dict(tag=tag, unstable=1.0)
    Jf = J[F]
    print("        有限 J: min=%.4g 中位=%.4g max=%.4g 动态范围=%.1f×"
          % (Jf.min(), np.median(Jf), Jf.max(), Jf.max() / max(Jf.min(), 1e-30)))
    res = dict(tag=tag, unstable=n_un / len(recs), n_fin=int(F.sum()),
               jmin=float(Jf.min()), jmed=float(np.median(Jf)),
               jmax=float(Jf.max()), span=float(Jf.max() / max(Jf.min(), 1e-30)),
               rho={}, box={})
    print("        %-6s %8s %10s %10s" % ("参数", "rho", "跨箱落差", "失稳率范围"))
    for j, nm in enumerate(NAMES):
        r = spear(TH[F, j], Jf)
        v = TH[:, j]
        qs = np.percentile(v, [0, 20, 40, 60, 80, 100])
        gms, us = [], []
        for k in range(5):
            lo, hi = qs[k], qs[k + 1]
            msk = (v >= lo) & (v <= hi if k == 4 else v < hi)
            if msk.sum() == 0:
                continue
            us.append((~F[msk]).mean())
            f = J[msk & F]
            if f.size:
                gms.append(float(np.exp(np.mean(np.log(np.maximum(f, 1e-12))))))
        span = (max(gms) / max(min(gms), 1e-12)) if len(gms) > 1 else float("nan")
        res["rho"][nm] = r
        res["box"][nm] = span
        print("        %-6s %+8.3f %10.1f× %6.0f%%–%3.0f%%"
              % (nm, r, span, 100 * min(us), 100 * max(us)))
    return res


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--n", type=int, default=200)
    p.add_argument("--seed", type=int, default=2026)
    p.add_argument("--Ts", type=float, default=m.DEF["Ts"])
    p.add_argument("--out", default="results/stage3_fal.json")
    a = p.parse_args()

    os.makedirs("results", exist_ok=True)
    print("=" * 86)
    print("Stage 3  fal 定义对比   n=%d  seed=%d  Ts=%.3g" % (a.n, a.seed, a.Ts))
    print("=" * 86)

    t0 = time.time()
    res = {}
    for mode in ("paper", "std"):
        ta = time.time()
        recs = run(mode, a.n, a.seed, a.Ts)
        res[mode] = summarise(recs, "fal_mode=%s" % mode)
        res[mode]["points"] = recs
        res[mode]["sec"] = round(time.time() - ta, 1)
        print("        用时 %.0f s" % (time.time() - ta))

    print("\n" + "=" * 86)
    print("预测检验：若 σ 的主导性来自 Eq.35 的不连续，std 模式下应显著下降")
    print("=" * 86)
    P, S = res["paper"], res["std"]
    print("  %-8s %12s %12s %10s" % ("参数", "paper 跨箱", "std 跨箱", "变化"))
    for nm in NAMES:
        bp, bs = P["box"][nm], S["box"][nm]
        ch = ("%.2f×" % (bs / bp)) if np.isfinite(bp) and bp > 0 and np.isfinite(bs) else "—"
        star = "  <<<" if nm == "sigma" else ""
        print("  %-8s %11.1f× %11.1f× %10s%s" % (nm, bp, bs, ch, star))
    print("\n  失稳率: paper %.1f%%  →  std %.1f%%"
          % (100 * P["unstable"], 100 * S["unstable"]))
    print("  J 动态范围: paper %.1f×  →  std %.1f×" % (P["span"], S["span"]))
    print("  J 中位数  : paper %.4g  →  std %.4g" % (P["jmed"], S["jmed"]))

    sig_p, sig_s = P["box"]["sigma"], S["box"]["sigma"]
    print("\n  判定：σ 跨箱落差 %.1f× → %.1f×（%.0f%% 的缩减）"
          % (sig_p, sig_s, 100 * (1 - sig_s / sig_p)))
    print("        %s" % ("预测成立：σ 的主导性主要是 Eq.35 不连续造成的"
                          if sig_s < 0.5 * sig_p else
                          "预测不成立：σ 主导性与 fal 的不连续性无关，需另找机制"))

    json.dump({k: {kk: vv for kk, vv in v.items()} for k, v in res.items()},
              open(a.out, "w", encoding="utf-8"), ensure_ascii=False, indent=1)
    print("\n总用时 %.0f s，写入 %s" % (time.time() - t0, a.out))


if __name__ == "__main__":
    main()
