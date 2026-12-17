"""
逐位比对：新内核 vs adrc_pipeline.simulate，找出第一个偏离的步号

为什么要这一步
--------------
忠实性闸在 8 个点里有 3 个偏差 1e-3，其余 1e-15。
两种可能：(a) 实现有 bug（偏离从第 0 步开始）；(b) 饱和/抖振系统的混沌放大
（前若干步完全一致，某个时刻最后一位不同被指数放大）。
判定方式：逐位比较 u 序列，报第一个 |Δu|>0 的步号。
  若首偏步号 = 0  → 实现 bug，必须修
  若首偏步号 > 100 且 |Δu| 从 1e-16 起 → 混沌放大，属于数值系统的固有限制
"""
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import adrc_pipeline as ap  # noqa: E402
import adrc_model as m  # noqa: E402


def first_diff(theta, tag):
    _, tr = ap.simulate(theta, noise_seed=0, capture=True)
    u_ap = np.array(tr["u"], dtype=float)
    y_ap = np.array(tr["y"], dtype=float)

    d = m.simulate(theta, dt=2e-3, b_plant=1.0, b0=1.0, clip=20.0,
                   noise=0.01, seed=0, keep=True)
    tr2 = d["trace"]
    u_new = np.array([r[3] for r in tr2], dtype=float)
    y_new = np.array([r[1] for r in tr2], dtype=float)

    n = min(len(u_ap), len(u_new))
    du = np.abs(u_ap[:n] - u_new[:n])
    dy = np.abs(y_ap[:n] - y_new[:n])
    idx = np.where((du > 0) | (dy > 0))[0]
    print("\n[%s] J_ap=%.8f  J_new=%.8f" % (tag, ap.simulate(theta, noise_seed=0)[0], d["J"]))
    if idx.size == 0:
        print("  逐位相同（%d 步全等）" % n)
        return 0
    i0 = int(idx[0])
    print("  首个偏离步号 = %d / %d" % (i0, n))
    print("  该步 |Δu|=%.3e  |Δy|=%.3e" % (du[i0], dy[i0]))
    for j in range(max(0, i0 - 2), min(n, i0 + 3)):
        print("    step %5d  u_ap=%+.15f  u_new=%+.15f  Δ=%.2e"
              % (j, u_ap[j], u_new[j], du[j]))
    # 偏差增长曲线
    print("  偏差增长: ", end="")
    for frac in (0.0, 0.1, 0.25, 0.5, 0.75, 1.0):
        k = min(n - 1, int(frac * (n - 1)))
        print("步%d:%.1e  " % (k, du[k]), end="")
    print()
    return i0


if __name__ == "__main__":
    rng = np.random.default_rng(123)
    cases = [("LB", ap.LB), ("MID", ap.decode(np.full(m.DIM, 0.5)))]
    # 复现忠实性闸里 R0..R4 的同一组随机点
    pts = [ap.decode(rng.random(m.DIM)) for _ in range(5)]
    for i, th in enumerate(pts):
        cases.append(("R%d" % i, th))
    firsts = []
    for tag, th in cases:
        firsts.append(first_diff(th, tag))
    print("\n=== 汇总 ===")
    print("  首偏步号: " + ", ".join("%s=%d" % (c[0], f) for c, f in zip(cases, firsts)))
    print("  判定: 首偏步号为 0 → 实现 bug；>100 → 混沌放大（数值系统固有）")
