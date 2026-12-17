# -*- coding: utf-8 -*-
"""
stage8_delta_mediation.py — δ 的中介检验：1.05× 是不是"把 δ 解放了"换来的
=========================================================================
问题（事实层面，不是修辞层面）
------------------------------
已知两个事实：
  (i)  wide（系数坐标，放宽框）中位 δ = 0.0166(A) / 0.0144(B)
       gdr2（增益坐标，同一可及增益集）中位 δ = 0.1166(A) / 0.0958(B)
  (ii) wide → gdr2 的中位 log10 IAE 改善 0.952× / 0.957×（即 1.05×）
两件事同时发生。同时发生不等于因果。本脚本测量因果。

设计：2×2，其中"δ 自由"两格已有数据，只跑"δ 钉住"两格
--------------------------------------------------------
                    δ 自由                   δ 钉在 σ*（= wide 层中位）
    系数坐标 wide   已有：-3.851(A)          新跑：wide_fix
    增益坐标 gdr2   已有：-3.874(A)          新跑：gdr2_fix

读法（跑之前写死，四种结果各自的含义）
    gdr2_fix ≈ wide      → δ 的解放就是中介：1.05× 来自 δ 能动
    gdr2_fix ≈ gdr2      → δ 的移动是症状不是原因：1.05× 来自坐标本身
    wide_fix ≈ wide      → 钉住 δ 不损伤搜索（那一维本来就是死的），上面的比较成立
    wide_fix ≪ wide      → 钉住 δ 有代价，则 gdr2_fix 与 gdr2 的比较要按同一代价折算

为什么钉住 δ 不改变物理
----------------------
闭环里 u0 = b11·fal(e1,a1,δ)，带内 u0 = g11·e1；b 只以 1/b 的比例出现在
u=(u0-z3)/b，而对象与 ESO 看到的都是 b·u=u0-z3，故在固定 g 下闭环对 b 不变。
所以钉 δ 只改 b=g/κ 的取值（不进入环路），改的是 (a) 搜索几何 (b) fal 的分段边界。
这就是要测的那两件事。

保持 9 维、x[8] 置空
--------------------
钉住 δ 的臂仍然搜索 9 维，第 9 维被覆盖为 σ* 后丢弃。这一维是"废维"，
对搜索略有不利。因此若 gdr2_fix 追平 gdr2，结论不可能是"少一维更容易"。

用法
----
    python stage8_delta_mediation.py --smoke
    python stage8_delta_mediation.py --plants A,B --out results/stage8_delta_mediation.json
输出
    results/stage8_rows.jsonl               逐条追加，可边跑边读
    results/stage8_delta_mediation.json     汇总
"""
from __future__ import annotations

import argparse
import json
import math
import os
import sys
import time

import numpy as np
from multiprocessing import Pool

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.abspath(os.path.join(HERE, "..", "..", "OCO_官方")))

import adrc_fitness_a1 as A1
import stage6_gdr as S6
from oco import OCO  # noqa: F401

DIM = S6.DIM
POP, ITERS = S6.POP, S6.ITERS
ALGS = S6.ALGS
FAL = S6.FAL
BIG = S6.BIG

PLANT_A = dict(a1p=2.0, a2p=3.0, b=1.0 / 15.0)
PLANT_B = dict(a1p=5.6569, a2p=8.0, b=0.2)

EPS_A = dict(ss=0.02, os=0.20, tv=0.125, sat=0.05)
EPS_B = dict(ss=0.02, os=0.20, tv=0.0396, sat=0.05)

# σ*：wide 层（系数坐标、放宽框）的 δ 中位数，取自已跑数据
SIGMA_STAR = {"A": 0.0166, "B": 0.0144}

_PLANT = {}
_EPS = {}


def decode_fixed(x, arm, sigma_fix):
    """钉住 δ 的解码。arm ∈ {wide_fix, gdr2_fix}。"""
    x = np.clip(np.asarray(x, dtype=float), 0.0, 1.0)
    if arm == "wide_fix":
        lb, ub = S6.LB_WIDE, S6.UB_WIDE
    else:
        lb, ub = S6.LB_GDR, S6.UB_GDR
    th = lb + x * (ub - lb)
    if arm == "gdr2_fix":
        g11, g12 = float(th[3]), float(th[4])
        th[8] = float(sigma_fix)
        th[3] = g11 / S6.kappa(th[6], th[8])
        th[4] = g12 / S6.kappa(th[7], th[8])
    else:
        th[8] = float(sigma_fix)
    return th


def pack(theta, plant):
    r = A1.evaluate(theta, metric="iae", eps=_EPS[plant], mode=FAL, **_PLANT[plant])
    if r.get("diverge"):
        return BIG, dict(J=math.inf, feasible=False, cv=math.inf)
    val = r["J"] if r["feasible"] else r["J"] + 1000.0 * (1.0 + r["cv"]) + 1.0
    return val, dict(J=r["J"], feasible=bool(r["feasible"]), cv=r["cv"])


def run_one(job):
    arm, plant, alg, seed, pop, iters, sigma_fix = job
    t0 = time.time()
    _PLANT[plant] = PLANT_A if plant == "A" else PLANT_B
    _EPS[plant] = EPS_A if plant == "A" else EPS_B
    np.random.seed(seed)
    trace = []

    def f(x):
        v, _ = pack(decode_fixed(x, arm, sigma_fix), plant)
        trace.append(v)
        return v

    try:
        a = S6.build_alg(alg, f, seed, pop, iters)
        xb, fb, _ = a.optimize(return_history=True)
        xb = np.clip(np.asarray(xb, dtype=float), 0.0, 1.0)
    except Exception as e:
        return dict(arm=arm, plant=plant, alg=alg, seed=seed,
                    err="%s: %s" % (type(e).__name__, e), sec=time.time() - t0)

    th = decode_fixed(xb, arm, sigma_fix)
    ext = A1.evaluate(th, metric="iae", eps=_EPS[plant], mode=FAL, **_PLANT[plant])
    div = bool(ext.get("diverge"))
    J = float("inf") if div else float(ext["J"])
    feas = False if div else bool(ext["feasible"])
    g11 = float(th[3] * S6.kappa(th[6], th[8]))
    g12 = float(th[4] * S6.kappa(th[7], th[8]))

    return dict(arm=arm, plant=plant, alg=alg, seed=seed, f_best=float(fb),
                J_ext=J, feasible=feas, n_eval=len(trace),
                theta=[float(v) for v in th], g11=g11, g12=g12,
                sigma_fix=float(sigma_fix), sec=time.time() - t0)


def main():
    ap_ = argparse.ArgumentParser()
    ap_.add_argument("--smoke", action="store_true")
    ap_.add_argument("--plants", default="A,B")
    ap_.add_argument("--arms", default="wide_fix,gdr2_fix")
    ap_.add_argument("--seeds", type=int, default=12)
    ap_.add_argument("--workers", type=int, default=11)
    ap_.add_argument("--sigmaA", type=float, default=None)
    ap_.add_argument("--sigmaB", type=float, default=None)
    ap_.add_argument("--out", default="results/stage8_delta_mediation.json")
    args = ap_.parse_args()

    if args.sigmaA is not None:
        SIGMA_STAR["A"] = args.sigmaA
    if args.sigmaB is not None:
        SIGMA_STAR["B"] = args.sigmaB

    plants = [s.strip() for s in args.plants.split(",") if s.strip()]
    arms = [s.strip() for s in args.arms.split(",") if s.strip()]
    algs = ["OCO", "PSO"] if args.smoke else ALGS
    seeds = list(range(2 if args.smoke else args.seeds))
    pop, iters = (5, 8) if args.smoke else (POP, ITERS)

    jobs = [(arm, p, a, s, pop, iters, SIGMA_STAR[p])
            for p in plants for arm in arms for a in algs for s in seeds]

    print("=" * 78)
    print("δ 中介检验：%d 对象 × %d 臂 × %d 算法 × %d 种子 = %d run"
          % (len(plants), len(arms), len(algs), len(seeds), len(jobs)))
    for p in plants:
        print("  对象 %s  σ*=%.4f（wide 层 δ 中位）  阈值 tv=%.4f"
              % (p, SIGMA_STAR[p], (EPS_A if p == "A" else EPS_B)["tv"]))
    print("  臂 %s | fal %s | 每 run %d 次评估" % (arms, FAL, pop * iters + pop))
    print("=" * 78, flush=True)

    jl = os.path.join(HERE, "results", "stage8_rows.jsonl")
    t0 = time.time()
    rows = []
    with open(jl, "w", encoding="utf-8") as fh:
        with Pool(min(args.workers, len(jobs))) as pool:
            for i, r in enumerate(pool.imap_unordered(run_one, jobs), 1):
                if not r.get("err"):
                    J = r["J_ext"]
                    r["logJ"] = (math.log10(J) if (np.isfinite(J) and J > 0)
                                 else None)
                rows.append(r)
                fh.write(json.dumps(r, ensure_ascii=False) + "\n")
                fh.flush()
                if i % 4 == 0 or i == len(jobs):
                    el = time.time() - t0
                    print("  %3d/%d  %5.1f min  ETA %.1f min"
                          % (i, len(jobs), el / 60,
                             el / i * (len(jobs) - i) / 60), flush=True)

    errs = [r for r in rows if r.get("err")]
    if errs:
        print("\n失败 %d 条，前 3：" % len(errs))
        for r in errs[:3]:
            print("  ", r["arm"], r["plant"], r["alg"], r["seed"], r["err"])

    summary = {}
    print("\n" + "=" * 78)
    print("各臂汇总（外部 IAE，A1 口径，log10）")
    print("=" * 78)
    for p in plants:
        for arm in arms:
            sub = [r for r in rows
                   if r["arm"] == arm and r["plant"] == p
                   and not r.get("err") and r["logJ"] is not None]
            if not sub:
                continue
            lj = np.array([r["logJ"] for r in sub])
            sg = np.array([r["theta"][8] for r in sub])
            a1 = np.array([r["theta"][6] for r in sub])
            key = "%s|%s" % (p, arm)
            summary[key] = dict(
                n=len(sub), median_log10=float(np.median(lj)),
                feas_rate=float(sum(1 for r in sub if r["feasible"]) / len(sub)),
                eta2_A=float(S6.eta2_A(sub, "logJ")),
                sigma_med=float(np.median(sg)), a1_med=float(np.median(a1)),
                per_alg={a: float(np.median([r["logJ"] for r in sub
                                             if r["alg"] == a])) for a in algs})
            print("  %s  n=%2d  中位 log10 IAE=%+.4f  可行率=%5.1f%%  η²(A)=%.4f  δ=%.4f  a1=%.3f"
                  % (key, len(sub), summary[key]["median_log10"],
                     100 * summary[key]["feas_rate"], summary[key]["eta2_A"],
                     summary[key]["sigma_med"], summary[key]["a1_med"]))

    with open(os.path.join(HERE, args.out), "w", encoding="utf-8") as fh:
        json.dump(dict(sigma_star=SIGMA_STAR, plants=plants, arms=arms,
                       eps={"A": EPS_A, "B": EPS_B}, summary=summary,
                       rows=rows), fh, ensure_ascii=False, indent=1)
    print("\n已写入 %s  （%.1f min）" % (args.out, (time.time() - t0) / 60))


if __name__ == "__main__":
    main()
