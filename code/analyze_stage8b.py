# -*- coding: utf-8 -*-
"""Stage 8 补充分析：逐对比分解 + 分算法一致性。"""
import json
import numpy as np
from scipy.stats import wilcoxon

R = "results"


def load(path, layer):
    d = json.load(open(path, encoding="utf-8"))
    out = {}
    for r in d["rows"]:
        if r.get("layer") != layer or r.get("logJ") is None or r.get("err"):
            continue
        out[(r["alg"], r["seed"])] = r["logJ"]
    return out


def s8():
    out = {}
    for r in json.load(open(f"{R}/stage8_delta_mediation.json", encoding="utf-8"))["rows"]:
        if r.get("logJ") is None or r.get("err"):
            continue
        out.setdefault((r["plant"], r["arm"]), {})[(r["alg"], r["seed"])] = r["logJ"]
    return out


def w(a, b):
    k = sorted(set(a) & set(b))
    da = np.array([a[x] for x in k])
    db = np.array([b[x] for x in k])
    d = db - da
    p = float(wilcoxon(db, da)[1]) if np.any(d != 0) else 1.0
    return d, k, p


W_OLD = {"A": load(f"{R}/stage6_gdr.json", "wide"), "B": load(f"{R}/stage7_plant2.json", "wide")}
G_OLD = {"A": load(f"{R}/stage6_gdr2.json", "gdr2"), "B": load(f"{R}/stage7_plant2.json", "gdr2")}
S8 = s8()

print("=" * 84)
print("逐对比（pairwise）分解：总效应 = 坐标效应(δ钉住) + δ项")
print("=" * 84)
lines = []
for plant in ("A", "B"):
    wf = S8[(plant, "wide_fix")]
    gf = S8[(plant, "gdr2_fix")]
    k = sorted(set(W_OLD[plant]) & set(G_OLD[plant]) & set(wf) & set(gf))
    print(f"\n-- Plant {plant}  共同配对 n={len(k)}")
    tot, coo, dl = [], [], []
    for key in k:
        t = G_OLD[plant][key] - W_OLD[plant][key]          # 总效应
        c = gf[key] - wf[key]                              # δ 钉住后的坐标效应
        tot.append(t)
        coo.append(c)
        dl.append(t - c)                                   # δ 项（含交互）
    tot, coo, dl = map(np.array, (tot, coo, dl))
    for name, arr in (("总效应 wide->gdr2", tot), ("坐标效应 @δ钉住", coo), ("δ 项（差之差）", dl)):
        p = float(wilcoxon(arr)[1]) if np.any(arr != 0) else 1.0
        print(f"  {name:<20s} 中位 {np.median(arr):+.4f} log10  比值 {10**(-np.median(arr)):.3f}x  "
              f"p={p:.2e}  同号 {int((arr < 0).sum())}/{int((arr > 0).sum())}")
    share = np.median(coo) / np.median(tot)
    print(f"  坐标效应占总效应 {share * 100:.0f}%   δ 项占 {(1 - share) * 100:.0f}%")
    lines.append((plant, np.median(tot), np.median(coo), np.median(dl), share))

print("\n" + "=" * 84)
print("分算法：δ 钉住后的坐标效应（中位 log10，负=更好）")
print("=" * 84)
print(f"{'plant':6s} {'alg':5s} {'总效应':>9s} {'坐标效应':>9s} {'δ项':>8s} {'比值':>7s}")
for plant in ("A", "B"):
    wf = S8[(plant, "wide_fix")]
    gf = S8[(plant, "gdr2_fix")]
    for alg in ("OCO", "PSO", "DE", "GWO", "HHO"):
        k = [x for x in sorted(W_OLD[plant]) if x[0] == alg and x in G_OLD[plant] and x in wf and x in gf]
        t = np.median([G_OLD[plant][x] - W_OLD[plant][x] for x in k])
        c = np.median([gf[x] - wf[x] for x in k])
        print(f"{plant:6s} {alg:5s} {t:+9.4f} {c:+9.4f} {t - c:+8.4f} {10**(-c):7.3f}x")

print("\n" + "=" * 84)
print("a1 与 δ 在 δ 钉住臂里的落点（证明 a1 不是靠 δ 抬起来的）")
print("=" * 84)
S = json.load(open(f"{R}/stage8_delta_mediation.json", encoding="utf-8"))["summary"]
for plant in ("A", "B"):
    for arm in ("wide_fix", "gdr2_fix"):
        s = S[f"{plant}|{arm}"]
        print(f"  {plant}|{arm:9s} δ={s['sigma_med']:.4f}  a1={s['a1_med']:.3f}  "
              f"κ1=δ^(a1-1)={s['sigma_med'] ** (s['a1_med'] - 1):.3f}")
