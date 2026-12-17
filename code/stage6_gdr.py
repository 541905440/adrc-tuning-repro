# -*- coding: utf-8 -*-
"""
stage6_gdr.py — GDR（增益解耦重参数化）整定的端到端验证
=========================================================
目的
----
回答：把搜索坐标从实现系数 (b11,b12) 换成等效增益 (g11,g12)，是否让
600 次评估的有限预算更有效率？并把这个效应与「仅仅放宽边界」分离。

三层对照（每层 5 算法 × 12 种子 = 60 run，适应度统一为 A1，fal 统一 std）
    L0  base   : b11∈[10,500],   b12∈[5,100]        原坐标、原边界（= stage4 A1 格，已有）
    L1  wide   : b11∈[10,12560], b12∈[0.05,100]     原坐标、放宽边界
    L2  gdr    : g11∈[10,12560], g12∈[0.05,100]     GDR 坐标、同名边界
本脚本只跑 L1、L2。L0 从 results/stage4_variance.json 的 fit=A1 行读入。

为什么三个边界值长这样
----------------------
小误差区 fal 的等效增益因子 κ(a,δ)=δ^(a−1)。在参数框内
    κ1 ∈ [0.2^(1−1), 0.01^(0.3−1)] = [1, 25.12]
    κ2 ∈ [0.01^(2−1), 0.2^(1−1)]    = [0.01, 1]
故完整可达增益范围
    g11 = b11·κ1 ∈ [10×1, 500×25.12] = [10, 12560]
    g12 = b12·κ2 ∈ [5×0.01, 100×1]   = [0.05, 100]
L1 用这套边界、L2 用同一套边界，两者的名义可达集相同，
于是 L2−L1 只反映「坐标几何」，L1−L0 只反映「边界放宽」。

预注册判据（跑前写死）
    P1  L2 的中位 log10(IAE_ext) 低于 L1，Wilcoxon 配对 p<0.05
    P2  L2 的可行率高于 L1
    P3  L2 的 η²(A) 高于 L1 → 适应度不再被增益乘子淹没，算法差异才显现
任一条不成立照实报告。

用法
----
    python stage6_gdr.py --smoke          # 2 算法 × 2 种子，验证脚本
    python stage6_gdr.py                  # 全量 120 run
"""
from __future__ import annotations

import argparse
import json
import math
import os
import sys
import time
from collections import defaultdict
from multiprocessing import Pool

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.abspath(os.path.join(HERE, "..", "..", "OCO_官方")))

import adrc_fitness_a1 as A1
from oco import OCO

DIM = 9
POP, ITERS = 20, 20
BIG = 1.0e6

ALGS = ["OCO", "PSO", "DE", "GWO", "HHO"]
FAL = "std"

# 参数顺序 r,h0,w0,b11,b12,b13,a1,a2,sigma
LB_BASE = np.array([10.0, 0.001, 20.0, 10.0, 5.0, 0.0, 0.3, 1.0, 0.01])
UB_BASE = np.array([200.0, 0.05, 200.0, 500.0, 100.0, 50.0, 1.0, 2.0, 0.2])

LB_WIDE = LB_BASE.copy(); LB_WIDE[3], LB_WIDE[4] = 10.0, 0.05
UB_WIDE = UB_BASE.copy(); UB_WIDE[3], UB_WIDE[4] = 12560.0, 100.0

# gdr2：与 wide 层的**可达增益集**严格对齐的 GDR 框。
#   wide 在 b 空间取 [10,12560]×[0.05,100]，而 g = b·κ(a,δ)，κ1∈[1,25.1189]、κ2∈[0.01,1]，
#   故实际可达 g11∈[10, 315493]、g12∈[5e-4, 100]。gdr2 直接在这个 g 矩形上搜索。
#   旧 gdr 层把 12560 当成 g11 上限（沿用 b 空间的数字），g 空间被砍到 1/25，两层不可比，
#   数据保留在 results/stage6_gdr.json 里作为该缺陷的证据（见 D11）。
LB_GDR = LB_BASE.copy(); LB_GDR[3], LB_GDR[4] = 10.0, 5.0e-4
UB_GDR = UB_BASE.copy(); UB_GDR[3], UB_GDR[4] = 315493.0, 100.0

BOX = {"base": (LB_BASE, UB_BASE), "wide": (LB_WIDE, UB_WIDE),
       "gdr": (LB_WIDE, UB_WIDE), "gdr2": (LB_GDR, UB_GDR)}

BOUNDS01 = (0.0, 1.0)


def kappa(a, delta):
    """fal 小误差区等效增益因子 κ = δ^(a−1)。"""
    return float(delta) ** (float(a) - 1.0)


def decode(x, mode):
    """x∈[0,1]^9 → 物理参数 theta∈R^9。

    mode='wide' ：b11,b12 直接在放宽后的边界上线性映射。
    mode='gdr'  ：第 4、5 维解释为等效增益 g11,g12，再反解 b = g/κ(a,δ)。
                  **该层边界有缺陷**，g 空间比 wide 小 25 倍，仅保留作对照证据。
    mode='gdr2' ：同上，但 g 框与 wide 的可达增益集严格对齐。

    反解时 b 不受原系数区间约束（原界只是作者约定，非物理约束），
    饱和与稳定性交由 A1 的四条硬约束判定。
    """
    x = np.clip(np.asarray(x, dtype=float), 0.0, 1.0)
    lb, ub = BOX.get(mode, (LB_BASE, UB_BASE))
    th = lb + x * (ub - lb)
    if mode in ("gdr", "gdr2"):
        g11, g12 = th[3], th[4]
        k1 = kappa(th[6], th[8])
        k2 = kappa(th[7], th[8])
        th[3] = g11 / k1
        th[4] = g12 / k2
    return th


def a1_pack(theta):
    r = A1.evaluate(theta, metric="iae", mode=FAL)
    if r.get("diverge"):
        return BIG, dict(J=math.inf, feasible=False, cv=math.inf)
    val = r["J"] if r["feasible"] else r["J"] + 1000.0 * (1.0 + r["cv"]) + 1.0
    return val, dict(J=r["J"], feasible=bool(r["feasible"]), cv=r["cv"])


def make_func(mode, trace):
    def f(x):
        v, _ = a1_pack(decode(x, mode))
        trace.append(v)
        return v
    return f


def build_alg(name, func, seed, pop, iters):
    if name == "OCO":
        a = OCO(func, DIM, BOUNDS01, pop_size=pop, iters=iters, seed=seed)
        a.do_ls = False
        return a
    from competitors.algorithms import PSO, DE, GWO, HHO
    return dict(PSO=PSO, DE=DE, GWO=GWO, HHO=HHO)[name](
        func, DIM, BOUNDS01, pop_size=pop, iters=iters)


def run_one(job):
    layer, alg, seed, pop, iters = job
    t0 = time.time()
    np.random.seed(seed)
    trace = []
    func = make_func(layer, trace)
    try:
        a = build_alg(alg, func, seed, pop, iters)
        xb, fb, _ = a.optimize(return_history=True)
        xb = np.clip(np.asarray(xb, dtype=float), 0.0, 1.0)
    except Exception as e:
        return dict(layer=layer, alg=alg, seed=seed, err="%s: %s" % (type(e).__name__, e),
                    sec=time.time() - t0)

    th = decode(xb, layer)
    ext = A1.evaluate(th, metric="iae", mode=FAL)
    div = bool(ext.get("diverge"))
    J = float("inf") if div else float(ext["J"])
    feas = False if div else bool(ext["feasible"])

    tr = np.minimum.accumulate(np.asarray(trace, dtype=float))
    marks = {str(k): float(tr[k - 1]) for k in (20, 50, 100, 200, 400) if tr.size >= k}

    return dict(layer=layer, alg=alg, seed=seed, f_best=float(fb), J_ext=J,
                feasible=feas, n_eval=len(trace), marks=marks,
                theta=[float(v) for v in th], sec=time.time() - t0)


def eta2_A(rows, key):
    """单因素（算法）η²，响应为 log10 外部 IAE。"""
    groups = defaultdict(list)
    for r in rows:
        if not r.get("err"):
            groups[r["alg"]].append(r[key])
    arrays = [np.array(g, dtype=float) for g in groups.values() if g]
    if len(arrays) < 2:
        return float("nan")
    y = np.concatenate(arrays)
    grand = y.mean()
    ss_tot = float(((y - grand) ** 2).sum())
    ss_a = float(sum(len(v) * (v.mean() - grand) ** 2 for v in arrays))
    return ss_a / ss_tot if ss_tot > 0 else float("nan")


def main():
    ap_ = argparse.ArgumentParser()
    ap_.add_argument("--smoke", action="store_true")
    ap_.add_argument("--layers", default="wide,gdr")
    ap_.add_argument("--seeds", type=int, default=12)
    ap_.add_argument("--workers", type=int, default=11)
    ap_.add_argument("--out", default="results/stage6_gdr.json")
    args = ap_.parse_args()

    algs = ["OCO", "PSO"] if args.smoke else ALGS
    seeds = list(range(2 if args.smoke else args.seeds))
    layers = [s.strip() for s in args.layers.split(",") if s.strip()]
    pop, iters = (5, 8) if args.smoke else (POP, ITERS)

    jobs = [(L, a, s, pop, iters) for L in layers for a in algs for s in seeds]
    print("=" * 80)
    print("GDR 验证：%d 层 × %d 算法 × %d 种子 = %d run，每 run %d 次评估"
          % (len(layers), len(algs), len(seeds), len(jobs), pop * iters))
    print("  层 %s | 适应度 A1 | fal %s" % (layers, FAL))
    print("=" * 80, flush=True)

    t0 = time.time()
    rows = []
    with Pool(min(args.workers, len(jobs))) as pool:
        for i, r in enumerate(pool.imap_unordered(run_one, jobs), 1):
            rows.append(r)
            if i % 8 == 0 or i == len(jobs):
                el = time.time() - t0
                print("  %3d/%d  %5.1f min  ETA %.1f min"
                      % (i, len(jobs), el / 60, el / i * (len(jobs) - i) / 60), flush=True)

    errs = [r for r in rows if r.get("err")]
    if errs:
        print("\n失败 %d 条：" % len(errs))
        for r in errs[:3]:
            print("  ", r["layer"], r["alg"], r["seed"], r["err"])

    fin = [r["J_ext"] for r in rows if not r.get("err") and np.isfinite(r["J_ext"]) and r["J_ext"] > 0]
    sent = (max(fin) * 1e6) if fin else 1.0
    for r in rows:
        if r.get("err"):
            continue
        J = r["J_ext"]
        r["logJ"] = math.log10(J) if (np.isfinite(J) and J > 0) else math.log10(sent)

    print("\n" + "=" * 80)
    print("各层汇总（外部 IAE，A1 口径）")
    print("=" * 80)
    summary = {}
    for L in layers:
        sub = [r for r in rows if r["layer"] == L and not r.get("err")]
        if not sub:
            continue
        lj = np.array([r["logJ"] for r in sub])
        feas = sum(1 for r in sub if r["feasible"]) / len(sub)
        summary[L] = dict(n=len(sub), median_log10=float(np.median(lj)),
                          feas_rate=float(feas), eta2_A=eta2_A(sub, "logJ"),
                          per_alg={a: float(np.median([r["logJ"] for r in sub if r["alg"] == a]))
                                   for a in algs})
        print("  %-5s n=%3d  中位 log10 IAE=%+.4f  可行率=%5.1f%%  eta2(A)=%.4f"
              % (L, len(sub), summary[L]["median_log10"], 100 * feas, summary[L]["eta2_A"]))
        print("        " + "  ".join("%s=%+.3f" % (a, v) for a, v in summary[L]["per_alg"].items()))

    # 配对检验：各 GDR 层 vs wide，按 (alg, seed) 配对
    from scipy import stats
    key = lambda r: (r["alg"], r["seed"])
    ref = {key(r): r["logJ"] for r in rows if r["layer"] == "wide" and not r.get("err")}
    for L in [x for x in layers if x != "wide"]:
        g = {key(r): r["logJ"] for r in rows if r["layer"] == L and not r.get("err")}
        common = sorted(set(ref) & set(g))
        if len(common) < 6:
            continue
        a = np.array([ref[k] for k in common])
        b = np.array([g[k] for k in common])
        try:
            st, p = stats.wilcoxon(b, a, alternative="less")
            st2, p2 = stats.wilcoxon(b, a)
        except ValueError:
            st, p, st2, p2 = float("nan"), 1.0, float("nan"), 1.0
        summary["paired_%s_vs_wide" % L] = dict(
            n=len(common), median_diff_log10=float(np.median(b - a)),
            wilcoxon_stat=float(st), p_less=float(p), p_two_sided=float(p2))
        print("\n  配对（%s − wide，log10 IAE，负值表示 %s 更好）：" % (L, L))
        print("    n=%d  中位差=%+.4f  (比值 %.3fx)  Wilcoxon p(单侧)=%.3g  p(双侧)=%.3g"
              % (len(common), float(np.median(b - a)), 10 ** float(np.median(b - a)), p, p2))

    with open(args.out, "w", encoding="utf-8") as fh:
        json.dump(dict(summary=summary, rows=rows), fh, ensure_ascii=False, indent=1)
    print("\n已写入 %s  （%.1f min）" % (args.out, (time.time() - t0) / 60))


if __name__ == "__main__":
    main()
