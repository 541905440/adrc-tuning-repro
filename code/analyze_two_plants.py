# -*- coding: utf-8 -*-
"""
analyze_two_plants.py — 两个被控对象的三层对照，合并成一张可直接进正文的表
=====================================================================
Plant A 的三层数据分散在三个文件里：
    base  <- results/stage4_variance.json  的 fit="A1" 单元（60 run）
    wide  <- results/stage6_gdr.json       的 layer=="wide"（60 run）
    gdr2  <- results/stage6_gdr2.json      的 layer=="gdr2"（60 run）
Plant B 全部在三层一次跑完的 results/stage7_plant2.json 里。

口径与 audit_numbers.py 的 §5.5 段落完全一致：中位取 log10 外部 IAE，
配对按 (alg, seed) 求每对差的中位再取 10 的幂，η²(A) 为单因素算法效应，
δ 与 a1 取解的中位，撞界按 theta[3] 达到 g11 上界 99.9% 计。

用法
    python analyze_two_plants.py
输出
    results/two_plants_compare.md   （表 + 备注，可直接改写成正文 §5.6）
"""
import json
import math
import os

import numpy as np
from scipy.stats import wilcoxon

HERE = os.path.dirname(os.path.abspath(__file__))


def load(name):
    with open(os.path.join(HERE, "results", name), encoding="utf-8") as fh:
        return json.load(fh)


def cell(rows, fit=None, layer=None):
    """{(alg, seed): logJ}"""
    out = {}
    for r in rows:
        if r.get("err"):
            continue
        if fit is not None and r.get("fit") != fit:
            continue
        if layer is not None and r.get("layer") != layer:
            continue
        if r.get("logJ") is None or not np.isfinite(r["logJ"]):
            continue
        out[(r["alg"], r["seed"])] = r["logJ"]
    return out


def median(c):
    return float(np.median(list(c.values())))


def iqr(c):
    v = np.array(list(c.values()))
    return float(np.subtract(*np.percentile(v, [75, 25])))


def eta2_alg(c):
    g = {}
    for (al, _s), v in c.items():
        g.setdefault(al, []).append(v)
    arr = [np.array(x) for x in g.values()]
    y = np.concatenate(arr)
    mu = y.mean()
    sst = ((y - mu) ** 2).sum()
    return float(sum(len(a) * (a.mean() - mu) ** 2 for a in arr) / sst) if sst > 0 else float("nan")


def span_alg(c):
    g = {}
    for (al, _s), v in c.items():
        g.setdefault(al, []).append(v)
    m = [np.median(v) for v in g.values()]
    return 10 ** (max(m) - min(m))


def pair(a, b):
    ks = sorted(set(a) & set(b))
    d = np.array([b[k] - a[k] for k in ks])
    p2 = float(wilcoxon(d).pvalue)
    p1 = float(wilcoxon(d, alternative="less").pvalue)
    return dict(n=len(ks), diff=float(np.median(d)),
                ratio=10 ** float(np.median(d)), p_two=p2, p_less=p1)


def theta_med(rows, layer, idx):
    v = [r["theta"][idx] for r in rows
         if not r.get("err") and r.get("layer") == layer and r.get("theta")]
    return float(np.median(v)) if v else float("nan")


def saturate(rows, layer, ub=315493.0):   # 撞界判据 >0.985·ub
    """撞 g11 上界的 run 数。

    注意 decode() 在 gdr/gdr2 模式下把 th[3] 覆写成了 b11 = g11/κ，
    所以增益要乘回 κ = δ^(a1−1) 才能还原，与 audit_numbers.py 同式。
    """
    n = k = 0
    for r in rows:
        if r.get("err") or r.get("layer") != layer or not r.get("theta"):
            continue
        th = r["theta"]
        n += 1
        g11 = th[3] * th[8] ** (th[6] - 1.0)
        if g11 > ub * 0.985:   # 与 audit_numbers.py 的 §5.5 口径一致
            k += 1
    return k, n


def saturate_coef(rows, layer, ub=12560.0):
    """撞系数框上界的 run 数（wide 层用）。"""
    v = [r["theta"][3] for r in rows
         if not r.get("err") and r.get("layer") == layer and r.get("theta")]
    return sum(1 for x in v if x > ub * 0.999), len(v)


def describe(tag, base, wide, gdr2, rows_for_theta, sat_layer="gdr2"):
    print("\n" + "=" * 78)
    print(tag)
    print("=" * 78)
    d = {}
    for nm, c in (("base", base), ("wide", wide), ("gdr2", gdr2)):
        d[nm] = dict(median=median(c), iqr=iqr(c), eta2=eta2_alg(c), span=span_alg(c))
        print("  %-5s n=%3d  med=%+.4f  IQR=%.3f  span=%.2fx  eta2=%+.4f"
              % (nm, len(c), d[nm]["median"], d[nm]["iqr"], d[nm]["span"], d[nm]["eta2"]))
    d["bw"] = pair(base, wide)
    d["wg"] = pair(wide, gdr2)
    d["bg"] = pair(base, gdr2)
    for nm, lab in (("bw", "base->wide"), ("wg", "wide->gdr2"), ("bg", "base->gdr2")):
        p = d[nm]
        print("  %-11s n=%3d  %.3fx  p(two)=%.2e  p(one)=%.2e"
              % (lab, p["n"], p["ratio"], p["p_two"], p["p_less"]))
    if rows_for_theta is not None:
        d["delta"] = {L: theta_med(rows_for_theta, L, 8) for L in ("base", "wide", "gdr2")}
        d["a1"] = {L: theta_med(rows_for_theta, L, 6) for L in ("base", "wide", "gdr2")}
        print("  delta med  base=%.4f  wide=%.4f  gdr2=%.4f"
              % (d["delta"]["base"], d["delta"]["wide"], d["delta"]["gdr2"]))
        print("  a1    med  base=%.3f  wide=%.3f  gdr2=%.3f"
              % (d["a1"]["base"], d["a1"]["wide"], d["a1"]["gdr2"]))
    k, n = saturate(rows_for_theta, sat_layer)
    d["sat"] = (k, n)
    d["sat_coef"] = saturate_coef(rows_for_theta, "wide")
    print("  g11 saturation: %d / %d   b11 at coefficient bound: %d / %d"
          % (k, n, d["sat_coef"][0], d["sat_coef"][1]))
    return d


def main():
    # ---------------- Plant A ----------------
    s4 = load("stage4_variance.json")["rows"]
    s6 = load("stage6_gdr.json")["rows"]
    s62 = load("stage6_gdr2.json")["rows"]
    a_base = cell(s4, fit="A1")
    a_wide = cell(s6, layer="wide")
    a_gdr2 = cell(s62, layer="gdr2")
    # theta 需要两个来源：wide 在 s6，gdr2 在 s62，base 没有 theta（stage4 未存）
    a_rows = s6 + s62

    A = describe("Plant A  a1p=2  a2p=3  b=1/15  wn=1.732  zeta=0.577  tv=0.125",
                 a_base, a_wide, a_gdr2, a_rows)
    # base 层 stage4 未存 theta，δ 只有 wide / gdr2 两个点可报
    A["delta"]["base"] = float("nan")

    # ---------------- Plant B ----------------
    d7 = load("stage7_plant2.json")
    r7 = d7["rows"]
    b_base = cell(r7, layer="base")
    b_wide = cell(r7, layer="wide")
    b_gdr2 = cell(r7, layer="gdr2")
    B = describe("Plant B  a1p=5.657  a2p=8  b=0.2  wn=2.828  zeta=1.000  tv=0.0396",
                 b_base, b_wide, b_gdr2, r7)
    B["delta"]["base"] = B["delta"]["base"]

    # ---------------- 并排 ----------------
    print("\n" + "=" * 78)
    print("并排：三条是否同向")
    print("=" * 78)
    lines = []

    def row(label, fa, fb):
        print("%-34s %16s %16s" % (label, fa, fb))
        lines.append((label, fa, fb))

    row("base -> wide（放宽框）", "%.3fx" % A["bw"]["ratio"], "%.3fx" % B["bw"]["ratio"])
    row("  p (two-sided)", "%.1e" % A["bw"]["p_two"], "%.1e" % B["bw"]["p_two"])
    row("wide -> gdr2（换坐标）", "%.3fx" % A["wg"]["ratio"], "%.3fx" % B["wg"]["ratio"])
    row("  p (two-sided)", "%.1e" % A["wg"]["p_two"], "%.1e" % B["wg"]["p_two"])
    row("base -> gdr2（合计）", "%.3fx" % A["bg"]["ratio"], "%.3fx" % B["bg"]["ratio"])
    row("eta2(A) base", "%.3f" % A["base"]["eta2"], "%.3f" % B["base"]["eta2"])
    row("eta2(A) wide", "%.3f" % A["wide"]["eta2"], "%.3f" % B["wide"]["eta2"])
    row("eta2(A) gdr2", "%.3f" % A["gdr2"]["eta2"], "%.3f" % B["gdr2"]["eta2"])
    row("span base", "%.2fx" % A["base"]["span"], "%.2fx" % B["base"]["span"])
    row("span wide", "%.2fx" % A["wide"]["span"], "%.2fx" % B["wide"]["span"])
    row("span gdr2", "%.2fx" % A["gdr2"]["span"], "%.2fx" % B["gdr2"]["span"])
    row("delta med wide", "%.4f" % A["delta"]["wide"], "%.4f" % B["delta"]["wide"])
    row("delta med gdr2", "%.4f" % A["delta"]["gdr2"], "%.4f" % B["delta"]["gdr2"])
    row("a1 med gdr2", "%.3f" % A["a1"]["gdr2"], "%.3f" % B["a1"]["gdr2"])
    row("g11 saturated (gdr2)", "%d/%d" % A["sat"], "%d/%d" % B["sat"])
    row("b11 at box top (wide)", "%d/%d" % A["sat_coef"], "%d/%d" % B["sat_coef"])

    out = os.path.join(HERE, "results", "two_plants_compare.md")
    with open(out, "w", encoding="utf-8") as fh:
        fh.write("# 两个被控对象的三层对照\n\n")
        fh.write("| | Plant A | Plant B |\n|---|---|---|\n")
        fh.write("| 对象 | `a1p=2, a2p=3, b=1/15` | `a1p=5.6569, a2p=8, b=0.2` |\n")
        fh.write("| wn / zeta | 1.732 / 0.577 | 2.828 / 1.000 |\n")
        fh.write("| u_ss | 0.375 | 0.375 |\n")
        fh.write("| eps_tv | 0.125 | 0.0396 |\n")
        for label, fa, fb in lines:
            fh.write("| %s | %s | %s |\n" % (label, fa, fb))
    print("\n已写入 %s" % out)


if __name__ == "__main__":
    main()
