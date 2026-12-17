# -*- coding: utf-8 -*-
"""Stage 1 核对：到底是"谁"决定 J？

Stage 1 主结果给了一个反直觉排序（a1≈sigma >> b12 > w0 > b11≈b13≈h0≈r），
但 Spearman 是在 200 点全局上算的，可能被其余 8 维的噪声淹没。
本脚本做三件事，避免把断面扫描的局部假象当成结论：

  C1 分箱：把每个参数切 5 箱，看每箱的 **失稳率** 与 **J 中位数**（全局口径，不是局部断面）
  C2 交叉表：a1 × sigma 的失稳率矩阵（若稳定性由这两维决定，矩阵应有清晰边界）
  C3 反事实：把 a1/sigma 固定在被证明安全的区域，其余 7 维随机扰动，
             看 J 的波动是否显著变小 —— 这是"有效维度低"的直接检验
"""
import json, math, itertools
import numpy as np

D = json.load(open("results/stage1_landscape.json", encoding="utf-8"))
P = D["points"]
NAMES = ["r", "h0", "w0", "b11", "b12", "b13", "a1", "a2", "sigma"]
TH = np.array([p["theta"] for p in P])
J = np.array([p["J"] for p in P])
FIN = np.isfinite(J)
print("总点数 %d，有限 %d，失稳 %d (%.1f%%)"
      % (len(P), FIN.sum(), (~FIN).sum(), 100.0 * (~FIN).sum() / len(P)))

print("\n" + "=" * 88)
print("C1 分箱：每个参数的 5 分位区间内，失稳率与有限 J 中位数")
print("=" * 88)
print("%-6s %-14s %8s %8s %11s %11s" % ("参数", "分箱区间", "n", "失稳率", "J中位", "J几何均值"))
rows = []
for j, nm in enumerate(NAMES):
    v = TH[:, j]
    qs = np.percentile(v, [0, 20, 40, 60, 80, 100])
    for k in range(5):
        lo, hi = qs[k], qs[k + 1]
        msk = (v >= lo) & (v <= hi if k == 4 else v < hi)
        n = msk.sum()
        if n == 0:
            continue
        unst = (~FIN[msk]).sum() / n
        f = J[msk & FIN]
        med = float(np.median(f)) if f.size else float("nan")
        gm = float(np.exp(np.mean(np.log(np.maximum(f, 1e-12))))) if f.size else float("nan")
        rows.append((nm, k, lo, hi, n, unst, med, gm))
    # 该参数的"跨箱落差"：几何均值的 max/min（只算有限点）
    g = [r[7] for r in rows if r[0] == nm and np.isfinite(r[7])]
    u = [r[5] for r in rows if r[0] == nm]
    print("  %-6s 跨箱 J 落差=%.1f×   失稳率范围 %.0f%%–%.0f%%"
          % (nm, (max(g) / max(min(g), 1e-12)) if len(g) > 1 else float("nan"),
             100 * min(u), 100 * max(u)))
    for r in rows:
        if r[0] != nm:
            continue
        print("        [%7.4g,%7.4g) n=%2d 失稳%4.0f%%  J中位=%9.4g  几何均值=%9.4g"
              % (r[2], r[3], r[4], 100 * r[5], r[6], r[7]))

print("\n" + "=" * 88)
print("C2 交叉表：a1 × sigma 的失稳率（若稳定性由这两维决定，应有清晰边界）")
print("=" * 88)
i1, i2 = NAMES.index("a1"), NAMES.index("sigma")
b1 = np.percentile(TH[:, i1], [0, 33, 67, 100])
b2 = np.percentile(TH[:, i2], [0, 33, 67, 100])
print("  a1 分界: %s" % " / ".join("%.3f" % x for x in b1))
print("  sigma 分界: %s" % " / ".join("%.4f" % x for x in b2))
hdr = "  %-16s" % "a1 \\ sigma"
for k in range(3):
    hdr += "%18s" % ("σ∈[%.3f,%.3f)" % (b2[k], b2[k + 1]))
print(hdr)
for k in range(3):
    line = "  [%.3f,%.3f)  " % (b1[k], b1[k + 1])
    for l in range(3):
        msk = ((TH[:, i1] >= b1[k]) & (TH[:, i1] <= b1[k + 1] if k == 2 else TH[:, i1] < b1[k + 1])
               & (TH[:, i2] >= b2[l]) & (TH[:, i2] <= b2[l + 1] if l == 2 else TH[:, i2] < b2[l + 1]))
        n = msk.sum()
        if n == 0:
            line += "%18s" % "—"
            continue
        u = (~FIN[msk]).sum() / n
        f = J[msk & FIN]
        med = float(np.median(f)) if f.size else float("nan")
        line += "%18s" % ("失稳%3.0f%% J=%.2g" % (100 * u, med))
    print(line)

print("\n" + "=" * 88)
print("C3 反事实：固定 a1/sigma 在安全区，其余 7 维全随机 → J 的波动有多大")
print("=" * 88)
# 安全区：a1 上 1/3，sigma 上 1/3
safe = (TH[:, i1] >= b1[1]) & (TH[:, i2] >= b2[1])
print("  安全区内点数: %d / %d" % (safe.sum(), len(P)))
f = J[safe & FIN]
print("  安全区 J: 有限 %d 点  min=%.4g  中位=%.4g  max=%.4g  倍数=%.1f×"
      % (f.size, f.min(), np.median(f), f.max(), f.max() / max(f.min(), 1e-12)))
unsafe = ~safe
fu = J[unsafe]
print("  安全区外: 失稳 %d / %d = %.1f%%"
      % ((~np.isfinite(fu)).sum(), fu.size,
         100.0 * (~np.isfinite(fu)).sum() / max(fu.size, 1)))
gf = np.exp(np.mean(np.log(np.maximum(f, 1e-12))))
print("  安全区几何均值 %.5g   →  与全局最优 %.5g 相差 %.2f×"
      % (gf, np.nanmin(J[FIN]), gf / np.nanmin(J[FIN])))

print("\n" + "=" * 88)
print("C4 有效维度粗估：安全区内，各参数与 J 的 Spearman")
print("=" * 88)
def spear(x, y):
    def rk(a):
        o = np.argsort(np.argsort(a)).astype(float)
        _, inv, cnt = np.unique(a, return_inverse=True, return_counts=True)
        for k in np.where(cnt > 1)[0]:
            idx = np.where(inv == k)[0]
            o[idx] = o[idx].mean()
        return o
    rx, ry = rk(x), rk(y)
    rx = rx - rx.mean(); ry = ry - ry.mean()
    d = math.sqrt((rx ** 2).sum() * (ry ** 2).sum())
    return float((rx * ry).sum() / d) if d > 0 else float("nan")

for j, nm in enumerate(NAMES):
    r = spear(TH[safe & FIN, j], J[safe & FIN])
    flag = "**" if abs(r) > 0.35 else "*" if abs(r) > 0.2 else ""
    print("  %-6s rho=%+0.3f %s" % (nm, r, flag))
print("\n  （** = 安全区内仍主导；* = 中等。若只有 1–2 个参数带 **，即为低有效维度）")
