"""
两个未决问题的定点排查

Q1 忠实性闸里 R1/R3/R4 偏差 ~3e-3：是实现 bug 还是混沌放大？
   做法：b13=0，逐位比较 u/y 序列，报首个偏离步号与偏离量级。
   判定：首偏量级 ~1e-16 且步号 >50 → 混沌放大；首偏量级 ≥1e-6 → 实现 bug。

Q2 新配置 MID 出现 330 Hz 抖振（u RMS 21 N vs 稳态 0.375 N），J 被抖振主导：
   做法：噪声 / b13 / dt / w0 四因素单变量关闭，看翻转频率跟谁走。
   判定：哪个因素一关就掉到 <5 Hz，哪个就是抖振源。
"""
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import adrc_pipeline as ap  # noqa: E402
import adrc_model as m  # noqa: E402


def q1():
    print("=" * 76)
    print("Q1  R1/R3/R4 的偏差来源（b13=0，LEGACY 配置）")
    print("=" * 76)
    rng = np.random.default_rng(123)
    pts = [ap.decode(rng.random(m.DIM)) for _ in range(5)]
    for tag, th in [("R1", pts[1]), ("R3", pts[3]), ("R4", pts[4])]:
        th = th.copy(); th[5] = 0.0
        _, tr = ap.simulate(th, noise_seed=0, capture=True)
        u_ap = np.array(tr["u"]); y_ap = np.array(tr["y"])
        d = m.simulate(th, seed=0, keep=True, **m.LEGACY)
        u_new = np.array([r[3] for r in d["trace"]])
        y_new = np.array([r[1] for r in d["trace"]])
        du = np.abs(u_ap - u_new); dy = np.abs(y_ap - y_new)
        idx = np.where((du > 0) | (dy > 0))[0]
        print("\n  [%s] J_ap=%.8f J_new=%.8f" % (tag, ap.simulate(th, noise_seed=0)[0], d["J"]))
        if idx.size == 0:
            print("    逐位相同")
            continue
        i0 = int(idx[0])
        # 找到首个"y 也开始不同"的步（y 是连续量，比 u 的限幅跳变更能说明问题）
        iy = int(np.where(dy > 0)[0][0])
        print("    首个偏离: u 在步 %d (Δ=%.2e)   y 在步 %d (Δ=%.2e)"
              % (i0, du[i0], iy, dy[iy]))
        print("    前 5 个非零 Δu: " + ", ".join("%.1e" % du[i] for i in idx[:5]))
        # 若首个 u 偏差是限幅翻转（Δ=2*clip），说明是临界点判定分歧
        print("    该步 u_ap=%+.15f  u_new=%+.15f" % (u_ap[i0], u_new[i0]))


def q2():
    print("\n" + "=" * 76)
    print("Q2  新配置下 MID 的抖振源（单因素关闭）")
    print("=" * 76)
    th = ap.decode(np.full(m.DIM, 0.5))
    base = dict(m.DEF)
    rows = [
        ("基线（全开）", {}),
        ("噪声=0", dict(noise=0.0)),
        ("b13=0", None),          # 特殊处理
        ("噪声=0 且 b13=0", None),
        ("dt=2e-4", dict(dt=2e-4)),
        ("dt=1e-3", dict(dt=1e-3)),
        ("w0 上限 110→强制 30", None),
        ("b12=0", None),
    ]
    print("  %-22s %9s %9s %10s %8s %8s %7s"
          % ("配置", "J", "acc", "u(RMS)", "sat%", "翻转Hz", "err"))
    for tag, kw in rows:
        t2 = th.copy()
        cfg = dict(base)
        if kw is None:
            if "b13=0" in tag:
                t2[5] = 0.0
            if "w0" in tag:
                t2[2] = 30.0
            if "b12=0" in tag:
                t2[4] = 0.0
            if "噪声=0" in tag:
                cfg["noise"] = 0.0
        else:
            cfg.update(kw)
            if "b13=0" in tag:
                t2[5] = 0.0
        d = m.simulate(t2, **cfg)
        print("  %-22s %9.4f %9.4f %10.4f %8.2f %8.1f %7.2e"
              % (tag, d["J"], d["acc"], d["u"], 100 * d["sat"], d["hz"], d["err"]))


if __name__ == "__main__":
    q1()
    q2()
