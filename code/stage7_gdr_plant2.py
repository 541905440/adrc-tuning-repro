# -*- coding: utf-8 -*-
"""
stage7_gdr_plant2.py — GDR 在第二被控对象上的重复
==================================================
动机
----
§5.5 的三层对照只在 Plant A（a1p=2, a2p=3, b=1/15）上做过。一个对象上的坐标效应
可以解释为"恰好在这个对象上 b 与 κ 的错配比较大"，所以必须在一个动力学尺度不同的
对象上重复同一套设计，否则 (a) 坐标效应 (b) δ 迁移 (c) η² 退化 三条都只是单例。

Plant B 的选型约束（三条同时满足才成立）
-----------------------------------------
1. 稳态控制量不变：u_ss = (a2p·ref − d)/b 必须等于 Plant A 的 0.375。
   否则 b11/b12 的参数框（量纲=控制量/误差）失去可比性，base 层会全不可行，
   实验测的是"框选错了"而不是"坐标"。
2. a2p/b 比值接近（A 为 45，B 为 40）：同样是为了让同一组 b11/b12 落在相近的
   闭环带宽上。
3. 阻尼与带宽都要不同：a1p=2√a2p 取临界阻尼，ωn 由 1.732 提到 2.828。
   只改一个参数会被说成"同一个对象"。

于是
    A  a1p=2.0     a2p=3.0  b=1/15  ωn=1.732  ζ=0.577（欠阻尼）
    B  a1p=5.6569  a2p=8.0  b=0.2   ωn=2.828  ζ=1.000（临界阻尼）

A1 约束阈值的处理
-----------------
eps_tv 原为 0.125，由 Plant A 的 60 点 LHS p90 标定（见 adrc_fitness_a1.py）。
Plant B 上必须重标：脚本接收 --tv，默认取 probe_plant2.json 里 B 的 g3_p90。
其余三条（ss=0.02, os=0.20, sat=0.05）是物理量，不随对象尺度变，沿用。

三层
----
    base : b11∈[10, 500],    b12∈[5, 100]     原坐标、原边界
    wide : b11∈[10, 12560],  b12∈[0.05, 100]  原坐标、放宽边界
    gdr2 : g11∈[10, 315493], g12∈[5e-4, 100]  增益坐标、与 wide 可达集对齐

框与 Plant A 完全相同，这是有意的：两个对象之间的差别只是动力学，
框若同时改，就无法判断差异来自对象还是来自框。

用法
----
    python stage7_gdr_plant2.py --smoke         # 2 算法 × 2 种子
    python stage7_gdr_plant2.py --layers base,wide,gdr2 --out results/stage7_plant2.json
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
import adrc_model as m
import stage6_gdr as S6           # 复用 decode / BOX / build_alg / eta2_A
from oco import OCO               # noqa: F401

DIM = S6.DIM
POP, ITERS = S6.POP, S6.ITERS
ALGS = S6.ALGS
FAL = S6.FAL
BIG = S6.BIG

PLANT_B = dict(a1p=5.6569, a2p=8.0, b=0.2)

_EP = dict(ss=0.02, os=0.20, tv=0.125, sat=0.05)


def set_eps(tv=None):
    """锁定 Plant B 的约束阈值。tv 由探针标定，其余沿用物理量。"""
    _EP["tv"] = float(tv) if tv is not None else float(load_tv_default())


def load_tv_default():
    p = os.path.join(HERE, "results", "probe_plant2.json")
    with open(p, encoding="utf-8") as fh:
        d = json.load(fh)
    return d["plants"]["B_crit"]["summary"]["g3_p90"]


def a1_pack_B(theta):
    """与 stage6.a1_pack 同构，只换成 Plant B 与 B 的阈值。"""
    r = A1.evaluate(theta, metric="iae", eps=_EP, mode=FAL, **PLANT_B)
    if r.get("diverge"):
        return BIG, dict(J=math.inf, feasible=False, cv=math.inf)
    val = r["J"] if r["feasible"] else r["J"] + 1000.0 * (1.0 + r["cv"]) + 1.0
    return val, dict(J=r["J"], feasible=bool(r["feasible"]), cv=r["cv"])


def make_func(mode, trace):
    def f(x):
        v, _ = a1_pack_B(S6.decode(x, mode))
        trace.append(v)
        return v
    return f


def run_one(job):
    layer, alg, seed, pop, iters, tv = job
    t0 = time.time()
    _EP["tv"] = float(tv)
    np.random.seed(seed)
    trace = []
    func = make_func(layer, trace)
    try:
        a = S6.build_alg(alg, func, seed, pop, iters)
        xb, fb, _ = a.optimize(return_history=True)
        xb = np.clip(np.asarray(xb, dtype=float), 0.0, 1.0)
    except Exception as e:
        return dict(layer=layer, alg=alg, seed=seed,
                    err="%s: %s" % (type(e).__name__, e), sec=time.time() - t0)

    th = S6.decode(xb, layer)
    ext = A1.evaluate(th, metric="iae", eps=_EP, mode=FAL, **PLANT_B)
    div = bool(ext.get("diverge"))
    J = float("inf") if div else float(ext["J"])
    feas = False if div else bool(ext["feasible"])

    tr = np.minimum.accumulate(np.asarray(trace, dtype=float))
    marks = {str(k): float(tr[k - 1]) for k in (20, 50, 100, 200, 400) if tr.size >= k}

    return dict(layer=layer, alg=alg, seed=seed, f_best=float(fb), J_ext=J,
                feasible=feas, n_eval=len(trace), marks=marks,
                theta=[float(v) for v in th], sec=time.time() - t0)


def main():
    ap_ = argparse.ArgumentParser()
    ap_.add_argument("--smoke", action="store_true")
    ap_.add_argument("--layers", default="base,wide,gdr2")
    ap_.add_argument("--seeds", type=int, default=12)
    ap_.add_argument("--workers", type=int, default=11)
    ap_.add_argument("--tv", type=float, default=None)
    ap_.add_argument("--out", default="results/stage7_plant2.json")
    args = ap_.parse_args()

    set_eps(args.tv)
    tv = _EP["tv"]

    algs = ["OCO", "PSO"] if args.smoke else ALGS
    seeds = list(range(2 if args.smoke else args.seeds))
    layers = [s.strip() for s in args.layers.split(",") if s.strip()]
    pop, iters = (5, 8) if args.smoke else (POP, ITERS)

    jobs = [(L, a, s, pop, iters, tv) for L in layers for a in algs for s in seeds]
    print("=" * 80)
    print("Plant B  GDR 验证：%d 层 × %d 算法 × %d 种子 = %d run，每 run %d 次评估"
          % (len(layers), len(algs), len(seeds), len(jobs), pop * iters + pop))
    print("  a1p=%.4f a2p=%.2f b=%.4f  ωn=%.3f ζ=%.3f"
          % (PLANT_B["a1p"], PLANT_B["a2p"], PLANT_B["b"],
             math.sqrt(PLANT_B["a2p"]), PLANT_B["a1p"] / (2 * math.sqrt(PLANT_B["a2p"]))))
    print("  阈值 ss=%.3f os=%.2f tv=%.4f sat=%.3f（tv 由探针 p90 标定）"
          % (_EP["ss"], _EP["os"], _EP["tv"], _EP["sat"]))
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

    fin = [r["J_ext"] for r in rows
           if not r.get("err") and np.isfinite(r["J_ext"]) and r["J_ext"] > 0]
    sent = (max(fin) * 1e6) if fin else 1.0
    for r in rows:
        if r.get("err"):
            continue
        J = r["J_ext"]
        r["logJ"] = math.log10(J) if (np.isfinite(J) and J > 0) else math.log10(sent)

    print("\n" + "=" * 80)
    print("Plant B 各层汇总（外部 IAE，A1 口径）")
    print("=" * 80)
    summary = {}
    for L in layers:
        sub = [r for r in rows if r["layer"] == L and not r.get("err")]
        if not sub:
            continue
        lj = np.array([r["logJ"] for r in sub])
        feas = sum(1 for r in sub if r["feasible"]) / len(sub)
        summary[L] = dict(
            n=len(sub), median_log10=float(np.median(lj)),
            feas_rate=float(feas), eta2_A=S6.eta2_A(sub, "logJ"),
            per_alg={a: float(np.median([r["logJ"] for r in sub if r["alg"] == a]))
                     for a in algs})
        print("  %-5s n=%3d  中位 log10 IAE=%+.4f  可行率=%5.1f%%  eta2(A)=%.4f"
              % (L, len(sub), summary[L]["median_log10"], 100 * feas, summary[L]["eta2_A"]))
        print("        " + "  ".join("%s=%+.3f" % (a, v) for a, v in summary[L]["per_alg"].items()))

    from scipy import stats
    key = lambda r: (r["alg"], r["seed"])
    ref = {key(r): r["logJ"] for r in rows if r["layer"] == "base" and not r.get("err")}
    for L in [x for x in layers if x != "base"]:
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
        summary["paired_%s_vs_base" % L] = dict(
            n=len(common), median_diff_log10=float(np.median(b - a)),
            wilcoxon_stat=float(st), p_less=float(p), p_two_sided=float(p2))
        print("\n  配对（%s − base，log10 IAE，负值更好）：n=%d  中位差=%+.4f (%.3fx)  p单侧=%.3g"
              % (L, len(common), float(np.median(b - a)), 10 ** float(np.median(b - a)), p))

    # wide→gdr2 单独配对（与 Plant A 的 1.05× 对应）
    w = {key(r): r["logJ"] for r in rows if r["layer"] == "wide" and not r.get("err")}
    g2 = {key(r): r["logJ"] for r in rows if r["layer"] == "gdr2" and not r.get("err")}
    common = sorted(set(w) & set(g2))
    if len(common) >= 6:
        a = np.array([w[k] for k in common])
        b = np.array([g2[k] for k in common])
        try:
            st, p = stats.wilcoxon(b, a, alternative="less")
            st2, p2 = stats.wilcoxon(b, a)
        except ValueError:
            st, p, st2, p2 = float("nan"), 1.0, float("nan"), 1.0
        summary["paired_gdr2_vs_wide"] = dict(
            n=len(common), median_diff_log10=float(np.median(b - a)),
            wilcoxon_stat=float(st), p_less=float(p), p_two_sided=float(p2))
        print("\n  配对（gdr2 − wide，log10 IAE）：n=%d  中位差=%+.4f (%.3fx)  p单侧=%.3g  双侧=%.3g"
              % (len(common), float(np.median(b - a)), 10 ** float(np.median(b - a)), p, p2))

    # 增益坐标下的饱和计数（用于"下界"声明）
    sat_g = 0
    for r in rows:
        if r.get("err") or r["layer"] != "gdr2":
            continue
        th = r["theta"]
        if th[3] >= 315493.0 * 0.999:
            sat_g += 1
    print("\n  gdr2 撞 g11 上界：%d / %d" % (sat_g, sum(1 for r in rows if r["layer"] == "gdr2")))
    summary["gdr2_saturate_g11"] = sat_g

    with open(args.out, "w", encoding="utf-8") as fh:
        json.dump(dict(plant=PLANT_B, eps=_EP, summary=summary, rows=rows),
                  fh, ensure_ascii=False, indent=1)
    print("\n已写入 %s  （%.1f min）" % (args.out, (time.time() - t0) / 60))


if __name__ == "__main__":
    main()
