"""
ADRC 整定适应度的地形诊断（轻量探针）

目的
----
在把任何优化器押到 ADRC 9 维整定上之前，先回答一个前置问题：
    这个适应度地形是多峰还是单峰？
因为主实验（G0/G1/G2，7200 次）已经证明：
    探索在多峰上有价值（G2 vs G0 达 100–1900×），在单峰上有害（d=50 单峰上差 60 个量级）
所以"OCO 原版的探索关闭缺陷在 ADRC 上有没有代价"，完全取决于地形。

本脚本只做三件便宜的事
----------------------
1. 随机采样：J 的分布形状（是否重尾、有多少低值点）
2. 单参数扫描：固定其余参数在中点，逐个扫 r / w0 / b11 / a1，看是否出现多谷
3. 多起点粗局部搜索（可选 --basins N）：用 Nelder-Mead 从 N 个随机点下降，
   统计收敛值的离散度 —— 落到几个明显不同的 J 值，就有几个盆地

边界
----
被控对象是 adrc_pipeline.py 里的二阶简化模型，**不是**原文 3-DOF + Kwok。
本脚本结论只描述"这个简化对象的地形"，不得外推为"ADRC 整定问题的地形"。
"""
import argparse
import sys
import time
from pathlib import Path

import numpy as np
from scipy.optimize import minimize

sys.path.insert(0, str(Path(__file__).resolve().parent))
import adrc_pipeline as ap  # noqa: E402

NAMES = [p[0] for p in ap.PARAM_SPEC]


def f(x, seed=0):
    return ap.fitness(x, noise_seed=seed)


def random_sampling(n, seed=0, noise=0):
    rng = np.random.default_rng(seed)
    out = np.empty(n)
    for i in range(n):
        out[i] = f(rng.random(ap.DIM), noise)
    fin = out[out < 1e6]
    print("\n=== 1. 随机采样 %d 点（固定噪声 seed=%d）===" % (n, noise))
    if fin.size:
        qs = np.percentile(fin, [0, 5, 25, 50, 75, 95, 100])
        print("  有限 %d / %d   发散 %d" % (fin.size, n, n - fin.size))
        print("  分位  0%%=%.4f 5%%=%.4f 25%%=%.4f 中位=%.4f 75%%=%.4f 95%%=%.4f 100%%=%.4f"
              % tuple(qs))
        print("  最优/中位 = %.3f   （越小说明随机命中好盆地的比例越高）"
              % (fin.min() / qs[3] if qs[3] else float("nan")))
    return out


def sweep(name, n=25, noise=0):
    """固定其余参数在中点，扫描单个参数。"""
    j = NAMES.index(name)
    lo, hi = ap.PARAM_SPEC[j][1], ap.PARAM_SPEC[j][2]
    base = np.full(ap.DIM, 0.5)
    vals, Js = np.linspace(0, 1, n), []
    for v in vals:
        x = base.copy()
        x[j] = v
        Js.append(f(x, noise))
    Js = np.array(Js)
    phys = ap.LB[j] + vals * (ap.UB[j] - ap.LB[j])
    # 局部极小计数（严格低于左右邻居）
    loc = [i for i in range(1, n - 1) if Js[i] < Js[i - 1] and Js[i] < Js[i + 1]]
    print("\n--- 扫描 %-5s  [%.4g, %.4g]  其余=中点 ---" % (name, lo, hi))
    print("  J 范围 [%.4f, %.4f]   端点落差 %.2f%%"
          % (Js.min(), Js.max(), 100 * (Js.max() - Js.min()) / Js.max() if Js.max() else 0))
    print("  局部极小个数 = %d  %s"
          % (len(loc), ["%.4g(J=%.3f)" % (phys[i], Js[i]) for i in loc[:6]]))
    step = max(1, n // 12)
    print("  剖面: " + "  ".join("%.3g:%.3f" % (phys[i], Js[i]) for i in range(0, n, step)))
    return Js, loc


def basins(n_start=30, maxiter=200, noise=0, seed=1):
    """多起点 Nelder-Mead，统计收敛值离散度。"""
    rng = np.random.default_rng(seed)
    results = []
    t0 = time.time()
    for i in range(n_start):
        x0 = rng.random(ap.DIM)
        r = minimize(lambda z: f(z, noise), x0, method="Nelder-Mead",
                     options=dict(maxiter=maxiter, xatol=1e-3, fatol=1e-4))
        results.append(float(r.fun))
    res = np.array(results)
    res = np.sort(res[np.isfinite(res)])
    print("\n=== 2. 多起点 Nelder-Mead（%d 起点, maxiter=%d, %.1f s）==="
          % (n_start, maxiter, time.time() - t0))
    print("  收敛值: min=%.4f 中位=%.4f max=%.4f" % (res.min(), np.median(res), res.max()))
    # 以 2% 相对差聚类
    groups = []
    for v in res:
        if groups and abs(v - np.mean(groups[-1])) <= 0.02 * max(abs(np.mean(groups[-1])), 1e-9):
            groups[-1].append(v)
        else:
            groups.append([v])
    print("  按 2%% 相对差聚类：%d 个盆地" % len(groups))
    for g in groups[:8]:
        print("    J≈%.4f  （%d/%d 起点）" % (np.mean(g), len(g), len(res)))
    return res, groups


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--n", type=int, default=300)
    p.add_argument("--basins", type=int, default=0)
    p.add_argument("--noise", type=int, default=0)
    a = p.parse_args()

    print("=" * 78)
    print("ADRC 地形诊断 —— 对象为 adrc_pipeline.py 的二阶简化模型（非原文 3-DOF+Kwok）")
    print("=" * 78, flush=True)

    random_sampling(a.n, noise=a.noise)
    for nm in ("r", "w0", "b11"):
        sweep(nm, noise=a.noise)
    if a.basins:
        basins(a.basins, noise=a.noise)


if __name__ == "__main__":
    main()
