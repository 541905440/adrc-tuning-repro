# -*- coding: utf-8 -*-
"""Stage 1 地形诊断 —— 借鉴「昂贵优化」的采样策略，而非穷举起点。

为什么不用"50 起点聚类"：
  单次评估 0.72 s（Stage 0 定的 Ts=1.25e-4），50 起点 × 局部搜索 = 数万次 ≈ 数小时。
  文献里处理昂贵黑箱的标准做法是「先低预算全局采样，量化地形统计特征，再决定要不要局部搜索」。
  本脚本只做第一阶段：拉丁超立方 + 秩相关 + 断面扫描，回答三个问题：

  Q1 罚值平原有多大？  —— 失稳/发散点占比。若 >30%，任何"单峰/多峰"判断都是假的。
  Q2 谁在主导 J？      —— 每个参数的 Spearman 秩相关（对非单调地形也有效）。
  Q3 有没有可用梯度？  —— 沿每个参数做断面扫描，看是否存在单调下降方向。

输出：results/stage1_landscape.json
"""
import argparse, json, math, os, sys, time
import numpy as np

sys.path.insert(0, ".")
import adrc_model as m                      # noqa: E402
import adrc_pipeline as ap                  # noqa: E402

REF = m.DEF["ref_amp"]
T_END = m.DEF["t_end"]
CLIP = m.DEF["clip"]

# 主适应度：clip 归一 IAE + 效率项（Stage 0 已验证 u≡0 在其下差 115 倍）
LAM = 0.05


def fitness(th, **kw):
    d = m.simulate(th, **kw)
    if d.get("diverge") or d.get("unstable"):
        return dict(J=math.inf, diverge=True, raw=d)
    e = d["iae"] / (REF * T_END)
    uu = d["u"] / CLIP
    return dict(J=e + LAM * uu, diverge=False, raw=d)


def lhs(n, dim, rng):
    """拉丁超立方：[0,1]^dim。"""
    cut = (np.arange(n)[:, None] + rng.random((n, dim))) / n
    for j in range(dim):
        rng.shuffle(cut[:, j])
    return cut


def spearman(x, y):
    """秩相关（对非单调有效）。用平均秩处理并列。"""
    def rank(a):
        a = np.asarray(a, float)
        order = a.argsort()
        r = np.empty(len(a))
        r[order] = np.arange(1, len(a) + 1)
        # 并列取平均
        _, inv, cnt = np.unique(a, return_inverse=True, return_counts=True)
        if (cnt > 1).any():
            for k in np.where(cnt > 1)[0]:
                idx = np.where(inv == k)[0]
                r[idx] = r[idx].mean()
        return r
    rx, ry = rank(x), rank(y)
    rx = rx - rx.mean(); ry = ry - ry.mean()
    den = math.sqrt((rx ** 2).sum() * (ry ** 2).sum())
    return float((rx * ry).sum() / den) if den > 0 else float("nan")


def main():
    ap_ = argparse.ArgumentParser()
    ap_.add_argument("--n", type=int, default=200)
    ap_.add_argument("--Ts", type=float, default=m.DEF["Ts"])
    ap_.add_argument("--seed", type=int, default=2026)
    ap_.add_argument("--sweep", type=int, default=7, help="断面扫描点数")
    ap_.add_argument("--out", default="results/stage1_landscape.json")
    a = ap_.parse_args()

    os.makedirs("results", exist_ok=True)
    rng = np.random.default_rng(a.seed)
    names = [p[0] for p in m.PARAM_SPEC]

    t0 = time.time()
    print("=" * 84)
    print("Stage 1 地形诊断  n=%d  Ts=%.3g  单点预计 %.2f s"
          % (a.n, a.Ts, 0.72 * (a.Ts / 1.25e-4) ** 1.0))
    print("=" * 84)

    # ---------- 0. 基线 ----------
    base = {}
    for tag, th in (("u≡0", None), ("LB", ap.LB), ("UB", ap.UB),
                    ("MID", ap.decode(np.full(m.DIM, 0.5)))):
        if th is None:
            d = m.simulate(ap.LB, zero_control=True, Ts=a.Ts)
            J = d["iae"] / (REF * T_END)          # u≡0 没有效率项
        else:
            d = m.simulate(th, Ts=a.Ts)
            J = (math.inf if d.get("diverge")
                 else d["iae"] / (REF * T_END) + LAM * d["u"] / CLIP)
        base[tag] = J
    print("\n[0] 基线（主适应度）")
    for k, v in base.items():
        print("    %-4s J = %s" % (k, "%.6g" % v if np.isfinite(v) else "inf"))
    J0 = base["u≡0"]

    # ---------- 1. 拉丁超立方 ----------
    print("\n[1] 拉丁超立方采样 %d 点 ..." % a.n)
    X = lhs(a.n, m.DIM, rng)
    recs = []
    for i, x in enumerate(X):
        th = ap.decode(x)
        r = fitness(th, Ts=a.Ts)
        d = r["raw"]
        recs.append(dict(i=i, theta=list(map(float, th)), J=r["J"],
                         diverge=r["diverge"],
                         acc=d.get("acc"), err=d.get("err"), u=d.get("u"),
                         sat=d.get("sat"), flips=d.get("flips")))
        if (i + 1) % 25 == 0:
            el = time.time() - t0
            print("    %3d/%d  已用 %.0fs  预计剩余 %.0fs"
                  % (i + 1, a.n, el, el / (i + 1) * (a.n - i - 1)))
    fin = [r for r in recs if np.isfinite(r["J"])]
    Js = np.array([r["J"] for r in fin])

    print("\n[2] Q1 罚值平原")
    print("    失稳/发散: %d / %d = %.1f%%"
          % (a.n - len(fin), a.n, 100.0 * (a.n - len(fin)) / a.n))
    if len(Js):
        print("    有限点 J: min=%.4g  p10=%.4g  中位=%.4g  p90=%.4g  max=%.4g"
              % (Js.min(), np.percentile(Js, 10), np.median(Js),
                 np.percentile(Js, 90), Js.max()))
        print("    比『不控制』更差的点: %d / %d = %.1f%%"
              % ((Js > J0).sum(), len(Js), 100.0 * (Js > J0).sum() / len(Js)))
        print("    比 LB 更好的点      : %d / %d = %.1f%%"
              % ((Js < base["LB"]).sum(), len(Js),
                 100.0 * (Js < base["LB"]).sum() / len(Js)))
        print("    动态范围 max/min = %.3g  （<3 则地形接近平坦）"
              % (Js.max() / max(Js.min(), 1e-30)))

    # ---------- 3. 秩相关：谁在主导 J ----------
    print("\n[3] Q2 参数主导性（Spearman 秩相关，仅有限点）")
    th_fin = np.array([r["theta"] for r in fin])
    print("    %-6s %-22s %8s  %s" % ("参数", "含义", "rho", "判读"))
    rho = {}
    for j, (nm, lo, hi, _u) in enumerate(m.PARAM_SPEC):
        r = spearman(th_fin[:, j], Js) if len(Js) > 5 else float("nan")
        rho[nm] = r
        lab = ("强" if abs(r) > 0.5 else "中" if abs(r) > 0.3
               else "弱" if abs(r) > 0.15 else "无")
        print("    %-6s %-22s %+8.3f  %s%s"
              % (nm, "θ∈[%g,%g]" % (lo, hi), r, lab,
                 "（越小越好）" if r < -0.35 else "（越大越好）" if r > 0.35 else ""))
    order = sorted(rho, key=lambda k: -abs(rho[k]))
    print("    → 主导参数排序: %s" % " > ".join(
        "%s(%.2f)" % (k, rho[k]) for k in order[:4]))

    # ---------- 4. 断面扫描：有没有可用梯度 ----------
    best = min(fin, key=lambda r: r["J"]) if fin else None
    if best and a.sweep >= 3:
        print("\n[4] Q3 断面扫描（从最优点出发，单参数扫 %d 点，其余固定）"
              % a.sweep)
        print("    %-6s %s" % ("参数", "  ".join("%9s" % ("x=%.2f" % v)
                                                for v in np.linspace(0, 1, a.sweep))))
        mono = {}
        for j, (nm, lo, hi, _u) in enumerate(m.PARAM_SPEC):
            vals = []
            for v in np.linspace(0, 1, a.sweep):
                x = list(X[best["i"]]); x[j] = v
                r = fitness(ap.decode(np.array(x)), Ts=a.Ts)
                vals.append(r["J"])
            arr = np.array([v if np.isfinite(v) else np.nan for v in vals])
            fin_v = arr[np.isfinite(arr)]
            # 单调性：相邻差同号比例
            if len(fin_v) >= 3:
                dd = np.diff(fin_v)
                mono[nm] = float(max((dd <= 0).mean(), (dd >= 0).mean()))
            else:
                mono[nm] = float("nan")
            print("    %-6s %s  单调度=%.2f"
                  % (nm, "  ".join("%9s" % ("%.4g" % v if np.isfinite(v) else "inf")
                                   for v in vals), mono[nm]))
        good = [k for k, v in mono.items() if np.isfinite(v) and v >= 0.8]
        print("    → 单调度≥0.8 的参数（有可用梯度）: %s"
              % (", ".join(good) if good else "无"))

    out = dict(n=a.n, Ts=a.Ts, seed=a.seed, J0=J0, base=base,
               n_unstable=a.n - len(fin), rho=rho,
               finite_stats=(dict(min=float(Js.min()), median=float(np.median(Js)),
                                  max=float(Js.max())) if len(Js) else None),
               best_theta=(best["theta"] if best else None),
               best_J=(best["J"] if best else None),
               elapsed_s=round(time.time() - t0, 1),
               points=recs)
    json.dump(out, open(a.out, "w", encoding="utf-8"), ensure_ascii=False, indent=1)
    print("\n用时 %.1f s，写入 %s" % (time.time() - t0, a.out))


if __name__ == "__main__":
    main()
