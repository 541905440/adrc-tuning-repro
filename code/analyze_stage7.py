# -*- coding: utf-8 -*-
"""
analyze_stage7.py — 两个被控对象的三层对照并排比较
===================================================
读 results/stage6_gdr.json（Plant A）与 results/stage7_plant2.json（Plant B），
输出一张并排表，回答一个问题：§5.5 的三条（中位改善、δ 迁移、η²(A) 退化）
在第二对象上是否同向。

两张表都只做"每对象内部"的配对（base→wide、wide→gdr2），
跨对象不配对：两个 plant 的 J 尺度不同（IAE 归一化后仍受 ωn 影响），
比值可以比，绝对 dex 不可以比。

用法
    python analyze_stage7.py
输出
    results/stage7_compare.md（可直接贴进补充材料）+ 屏幕摘要
"""
import json
import math
import sys

import numpy as np


def load(path):
    with open(path, encoding="utf-8") as fh:
        return json.load(fh)


def med_logJ(rows, layer):
    v = [r["logJ"] for r in rows if r.get("layer") == layer and not r.get("err")]
    return float(np.median(v)) if v else float("nan")


def feas_rate(rows, layer):
    v = [bool(r["feasible"]) for r in rows
         if r.get("layer") == layer and not r.get("err")]
    return sum(v) / len(v) if v else float("nan")


def eta2(rows, layer):
    """单因素（算法）η²，响应 log10 外部 IAE。与 stage6.eta2_A 同构。"""
    from collections import defaultdict
    g = defaultdict(list)
    for r in rows:
        if r.get("layer") == layer and not r.get("err"):
            g[r["alg"]].append(r["logJ"])
    arr = [np.array(v, float) for v in g.values() if v]
    if len(arr) < 2:
        return float("nan")
    y = np.concatenate(arr)
    grand = y.mean()
    ss_tot = float(((y - grand) ** 2).sum())
    ss_a = float(sum(len(v) * (v.mean() - grand) ** 2 for v in arr))
    return ss_a / ss_tot if ss_tot > 0 else float("nan")


def span_alg_medians(rows, layer):
    """算法中位数的 max/min，对应 §5.5 表的 'span of algorithm medians'。"""
    from collections import defaultdict
    g = defaultdict(list)
    for r in rows:
        if r.get("layer") == layer and not r.get("err"):
            g[r["alg"]].append(r["logJ"])
    m = [float(np.median(v)) for v in g.values() if v]
    return (10 ** (max(m) - min(m))) if len(m) > 1 else float("nan")


def iqr(rows, layer):
    v = [r["logJ"] for r in rows if r.get("layer") == layer and not r.get("err")]
    if not v:
        return float("nan")
    q1, q3 = np.quantile(v, [0.25, 0.75])
    return float(q3 - q1)


def paired(rows, la, lb, key=("alg", "seed")):
    """lb − la 的中位差（log10）与配对 Wilcoxon。"""
    from scipy import stats
    ka = {tuple(r[k] for k in key): r["logJ"] for r in rows
          if r.get("layer") == la and not r.get("err")}
    kb = {tuple(r[k] for k in key): r["logJ"] for r in rows
          if r.get("layer") == lb and not r.get("err")}
    common = sorted(set(ka) & set(kb))
    if len(common) < 6:
        return dict(n=len(common), ratio=float("nan"), p=float("nan"))
    a = np.array([ka[k] for k in common])
    b = np.array([kb[k] for k in common])
    d = float(np.median(b - a))
    try:
        _, p = stats.wilcoxon(b, a)
    except ValueError:
        p = float("nan")
    return dict(n=len(common), diff=d, ratio=10 ** d, p=p)


def theta_median(rows, layer, idx, ncols=9):
    v = []
    for r in rows:
        if r.get("layer") == layer and not r.get("err"):
            th = r.get("theta")
            if th and len(th) == ncols:
                v.append(th[idx])
    return float(np.median(v)) if v else float("nan")


def report(tag, data, layers):
    rows = data["rows"]
    out = {"tag": tag, "rows": rows, "layers": {}}
    print("\n" + "=" * 78)
    print("%s  n=%d" % (tag, len([r for r in rows if not r.get("err")])))
    print("=" * 78)
    print("%-8s %12s %10s %9s %9s %9s" % ("layer", "med log10IAE", "feas", "IQR", "span", "eta2(A)"))
    for L in layers:
        m = med_logJ(rows, L)
        f = feas_rate(rows, L)
        out["layers"][L] = dict(median=m, feas=f, iqr=iqr(rows, L),
                                span=span_alg_medians(rows, L), eta2=eta2(rows, L),
                                delta=theta_median(rows, L, 8),
                                a1=theta_median(rows, L, 6))
        print("%-8s %+12.4f %9.1f%% %9.3f %8.2fx %9.4f"
              % (L, m, 100 * f, out["layers"][L]["iqr"],
                 out["layers"][L]["span"], out["layers"][L]["eta2"]))
    print("%-8s %12s %10s %9s %9s %9s" % ("δ中位", "", "", "", "", ""))
    for L in layers:
        print("  %-6s δ=%.4f  a1=%.3f" % (L, out["layers"][L]["delta"], out["layers"][L]["a1"]))

    out["p_bw"] = paired(rows, "base", "wide")
    out["p_wg"] = paired(rows, "wide", "gdr2")
    print("\n配对（每对象内部）")
    for nm, p in [("base→wide", out["p_bw"]), ("wide→gdr2", out["p_wg"])]:
        if p["n"] >= 6:
            print("  %-10s n=%3d  比值 %.3fx  p=%.3g" % (nm, p["n"], p["ratio"], p["p"]))
        else:
            print("  %-10s 样本不足" % nm)
    return out


def main():
    A = load("results/stage6_gdr.json")
    B = load("results/stage7_plant2.json")
    print("Plant A: a1p=2 a2p=3 b=1/15  ωn=1.732 ζ=0.577")
    print("Plant B: a1p=%.4f a2p=%.1f b=%.3f  ωn=%.3f ζ=%.3f  tv=%.4f"
          % (B["plant"]["a1p"], B["plant"]["a2p"], B["plant"]["b"],
             math.sqrt(B["plant"]["a2p"]),
             B["plant"]["a1p"] / (2 * math.sqrt(B["plant"]["a2p"])),
             B["eps"]["tv"]))

    ra = report("Plant A（原）", A, ["base", "wide", "gdr2"])
    rb = report("Plant B（新）", B, ["base", "wide", "gdr2"])

    print("\n" + "=" * 78)
    print("并排比较：三条结论是否同向")
    print("=" * 78)
    print("%-26s %14s %14s" % ("", "Plant A", "Plant B"))
    rows = [
        ("base→wide 比值", ra["p_bw"].get("ratio"), rb["p_bw"].get("ratio")),
        ("wide→gdr2 比值", ra["p_wg"].get("ratio"), rb["p_wg"].get("ratio")),
        ("base 中位", ra["layers"]["base"]["median"], rb["layers"]["base"]["median"]),
        ("wide 中位", ra["layers"]["wide"]["median"], rb["layers"]["wide"]["median"]),
        ("gdr2 中位", ra["layers"]["gdr2"]["median"], rb["layers"]["gdr2"]["median"]),
        ("η²(A) base", ra["layers"]["base"]["eta2"], rb["layers"]["base"]["eta2"]),
        ("η²(A) wide", ra["layers"]["wide"]["eta2"], rb["layers"]["wide"]["eta2"]),
        ("η²(A) gdr2", ra["layers"]["gdr2"]["eta2"], rb["layers"]["gdr2"]["eta2"]),
        ("δ 中位 base", ra["layers"]["base"]["delta"], rb["layers"]["base"]["delta"]),
        ("δ 中位 gdr2", ra["layers"]["gdr2"]["delta"], rb["layers"]["gdr2"]["delta"]),
        ("可行率 base", ra["layers"]["base"]["feas"], rb["layers"]["base"]["feas"]),
        ("可行率 gdr2", ra["layers"]["gdr2"]["feas"], rb["layers"]["gdr2"]["feas"]),
    ]
    for nm, va, vb in rows:
        fa = ("%.3f" % va) if isinstance(va, float) and abs(va) < 100 else str(va)
        fb = ("%.3f" % vb) if isinstance(vb, float) and abs(vb) < 100 else str(vb)
        if isinstance(va, float) and nm.startswith("可行率"):
            fa, fb = "%.0f%%" % (100 * va), "%.0f%%" % (100 * vb)
        print("%-26s %14s %14s" % (nm, fa, fb))

    with open("results/stage7_compare.md", "w", encoding="utf-8") as fh:
        w = fh.write
        w("# 两个被控对象的三层对照\n\n")
        w("| | Plant A | Plant B |\n|---|---|---|\n")
        w("| 对象 | `a1p=2, a2p=3, b=1/15` | `a1p=5.6569, a2p=8, b=0.2` |\n")
        w("| ωn / ζ | 1.732 / 0.577 | 2.828 / 1.000 |\n")
        w("| 稳态控制量 u_ss | 0.375 | 0.375 |\n")
        for nm, va, vb in rows:
            fa = ("%.4f" % va) if isinstance(va, float) and abs(va) < 100 else str(va)
            fb = ("%.4f" % vb) if isinstance(vb, float) and abs(vb) < 100 else str(vb)
            w("| %s | %s | %s |\n" % (nm, fa, fb))
    print("\n已写入 results/stage7_compare.md")


if __name__ == "__main__":
    main()
