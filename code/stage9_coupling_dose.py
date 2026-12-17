# -*- coding: utf-8 -*-
"""
stage9_coupling_dose.py — 耦合剂量实验：表征效应是否随"系数与增益的耦合度"单调变化
=================================================================================
问题
----
已知：同一可达增益集、同一目标、同一 δ 框，只用 b 坐标（ρ=0）与只用 g 坐标（ρ=1）
整定，中位 log10 IAE 差 0.0213(A) / 0.0193(B)。这是"表征效应"。
但它还是个数字，没说明随什么变化。

设计：把耦合度做成连续可调的一个标量 ρ
----------------------------------------
    b = m · κ^(−ρ),      g = b·κ = m · κ^(1−ρ),      κ = δ^(a−1)

    ρ = 0  →  b = m                （系数坐标，完全耦合；等于 stage6 的 wide）
    ρ = 1  →  b = m/κ, g = m       （增益坐标，完全解耦；等于 stage6 的 gdr2）
    ρ = ½  →  半解耦

m 的框按 ρ 反解，使 **g 的可达矩形在三个 ρ 上逐点相同**：
    m1 ∈ [g1_lo, g1_hi / κ1max^(1−ρ)],   m2 ∈ [g2_lo / κ2min^(1−ρ), g2_hi]
其中 g1∈[10, 315493]、g2∈[5e-4, 100]（与 wide 的可达增益集一致），
κ1max=0.01^(0.3−1)=25.1189，κ2min=0.01^(2−1)=0.01。
(a1,a2,δ) 的框三个 ρ 完全相同，故动力学区域、fal 分段边界、目标函数都不变。
唯一变的是"搜索坐标与增益的对齐程度"。

预测（跑之前写死）
------------------
若表征效应由耦合驱动，则 E(ρ) := 中位 log10 IAE(ρ) − 中位 log10 IAE(0) 应随 ρ 单调，
且在 ρ=½ 处约为 E(1) 的一半（A ≈ −0.0107，即 1.025×；B ≈ −0.0097，即 1.022×）。
若 E(½) ≈ E(1)，耦合不是原因，效应来自"盒子的形状"或其他。
若 E(½) ≈ 0，则效应在 ρ 上高度非线性，需要补点看拐点。

自检
----
ρ=0 与 ρ=1 的解码在数学上分别等于 wide 与 gdr2，故同种子同算法应逐位复现。
--selfcheck 会跑 ρ=0/1 各 2 条并与已有结果比对。

用法
----
    python stage9_coupling_dose.py --selfcheck
    python stage9_coupling_dose.py --rhos 0.5 --plants A,B
输出
    results/stage9_rows.jsonl
    results/stage9_coupling_dose.json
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

A1_MIN, A1_MAX = S6.LB_BASE[6], S6.UB_BASE[6]     # 0.3, 1.0
A2_MIN, A2_MAX = S6.LB_BASE[7], S6.UB_BASE[7]     # 1.0, 2.0
S_MIN, S_MAX = S6.LB_BASE[8], S6.UB_BASE[8]       # 0.01, 0.2

# 可达增益矩形（= wide 的 b 框 × κ 的极值），三个 ρ 共用
G1 = (S6.LB_WIDE[3], S6.UB_GDR[3])                # 10, 315493
G2 = (S6.LB_GDR[4], S6.UB_WIDE[4])                # 5e-4, 100
K1MAX = S_MIN ** (A1_MIN - 1.0)                   # 25.1189
K2MIN = S_MIN ** (A2_MAX - 1.0)                   # 0.01

_PLANT = {}
_EPS = {}


def m_box(rho):
    """给定 ρ，求 m 的框，使 g 的可达矩形恒为 G1×G2。

    ρ=0/1 直接返回 S6 里已有的框端点（避免 G1[1]/K1MAX 这类除法的 1e-8 舍入，
    使这两档与 wide / gdr2 逐位一致）。
    """
    if rho == 0.0:
        return ((S6.LB_WIDE[3], S6.UB_WIDE[3]), (S6.LB_WIDE[4], S6.UB_WIDE[4]))
    if rho == 1.0:
        return ((S6.LB_GDR[3], S6.UB_GDR[3]), (S6.LB_GDR[4], S6.UB_GDR[4]))
    e = 1.0 - rho        # g = m·κ^e
    m1_lo, m1_hi = G1[0], G1[1] / K1MAX ** e
    m2_lo, m2_hi = G2[0] / K2MIN ** e, G2[1]
    return (m1_lo, m1_hi), (m2_lo, m2_hi)


def decode(x, rho):
    x = np.clip(np.asarray(x, dtype=float), 0.0, 1.0)
    th = S6.LB_BASE + x * (S6.UB_BASE - S6.LB_BASE)
    (m1lo, m1hi), (m2lo, m2hi) = m_box(rho)
    m1 = m1lo + x[3] * (m1hi - m1lo)
    m2 = m2lo + x[4] * (m2hi - m2lo)
    k1 = S6.kappa(th[6], th[8])
    k2 = S6.kappa(th[7], th[8])
    th[3] = m1 * k1 ** (-rho)
    th[4] = m2 * k2 ** (-rho)
    return th


def pack(theta, plant):
    r = A1.evaluate(theta, metric="iae", eps=_EPS[plant], mode=FAL, **_PLANT[plant])
    if r.get("diverge"):
        return BIG, dict(J=math.inf, feasible=False, cv=math.inf)
    val = r["J"] if r["feasible"] else r["J"] + 1000.0 * (1.0 + r["cv"]) + 1.0
    return val, dict(J=r["J"], feasible=bool(r["feasible"]), cv=r["cv"])


def run_one(job):
    rho, plant, alg, seed, pop, iters = job
    t0 = time.time()
    _PLANT[plant] = PLANT_A if plant == "A" else PLANT_B
    _EPS[plant] = EPS_A if plant == "A" else EPS_B
    np.random.seed(seed)
    trace = []

    def f(x):
        v, _ = pack(decode(x, rho), plant)
        trace.append(v)
        return v

    try:
        a = S6.build_alg(alg, f, seed, pop, iters)
        xb, fb, _ = a.optimize(return_history=True)
        xb = np.clip(np.asarray(xb, dtype=float), 0.0, 1.0)
    except Exception as e:
        return dict(rho=rho, plant=plant, alg=alg, seed=seed,
                    err="%s: %s" % (type(e).__name__, e), sec=time.time() - t0)

    th = decode(xb, rho)
    ext = A1.evaluate(th, metric="iae", eps=_EPS[plant], mode=FAL, **_PLANT[plant])
    div = bool(ext.get("diverge"))
    J = float("inf") if div else float(ext["J"])
    feas = False if div else bool(ext["feasible"])
    g11 = float(th[3] * S6.kappa(th[6], th[8]))
    g12 = float(th[4] * S6.kappa(th[7], th[8]))
    return dict(rho=float(rho), plant=plant, alg=alg, seed=seed, f_best=float(fb),
                J_ext=J, feasible=feas, n_eval=len(trace),
                theta=[float(v) for v in th], g11=g11, g12=g12, sec=time.time() - t0)


def ref_rows():
    """已有的 ρ=0 (wide) 与 ρ=1 (gdr2) 结果，按 (plant, alg, seed) 索引。"""
    out = {}
    for plant, fw, fg in (("A", "stage6_gdr.json", "stage6_gdr2.json"),
                          ("B", "stage7_plant2.json", "stage7_plant2.json")):
        d = json.load(open(os.path.join(HERE, "results", fw), encoding="utf-8"))
        for r in d["rows"]:
            if r.get("layer") == "wide" and not r.get("err") and r.get("logJ") is not None:
                out[(plant, "wide", r["alg"], r["seed"])] = r
        d = json.load(open(os.path.join(HERE, "results", fg), encoding="utf-8"))
        for r in d["rows"]:
            if r.get("layer") == "gdr2" and not r.get("err") and r.get("logJ") is not None:
                out[(plant, "gdr2", r["alg"], r["seed"])] = r
    return out


def selfcheck():
    REF = ref_rows()
    print("自检：ρ=0 应复现 wide，ρ=1 应复现 gdr2（同算法同种子逐位相同）", flush=True)
    jobs = [(rho, plant, alg, seed, POP, ITERS)
            for rho, tag in ((0.0, "wide"), (1.0, "gdr2"))
            for plant in ("A", "B") for alg in ("OCO",) for seed in (0,)]
    bad = 0
    with Pool(min(4, len(jobs))) as pool:
        got = list(pool.imap(run_one, jobs))     # 有序，与 jobs 一一对应
    for job, r in zip(jobs, got):
        rho, plant, alg, seed = job[0], job[1], job[2], job[3]
        tag = "wide" if rho == 0.0 else "gdr2"
        ref = REF.get((plant, tag, alg, seed))
        g = r.get("J_ext")
        exp = ref["J_ext"] if ref else float("nan")
        same = (ref is not None) and abs(g - exp) <= 1e-12 * max(1.0, abs(exp))
        bad += 0 if same else 1
        print("  %s ρ=%.0f %s seed=%d  J=%.12e  ref=%.12e  %s"
              % (plant, rho, alg, seed, g, exp, "OK" if same else "MISMATCH"), flush=True)
    print("自检%s（%d 处不一致）" % ("通过" if bad == 0 else "失败", bad), flush=True)
    return bad


def main():
    ap_ = argparse.ArgumentParser()
    ap_.add_argument("--rhos", default="0.5")
    ap_.add_argument("--plants", default="A,B")
    ap_.add_argument("--seeds", type=int, default=12)
    ap_.add_argument("--workers", type=int, default=11)
    ap_.add_argument("--selfcheck", action="store_true")
    ap_.add_argument("--smoke", action="store_true")
    ap_.add_argument("--out", default="results/stage9_coupling_dose.json")
    args = ap_.parse_args()

    if args.selfcheck:
        sys.exit(1 if selfcheck() else 0)

    rhos = [float(s) for s in args.rhos.split(",") if s.strip()]
    plants = [s.strip() for s in args.plants.split(",") if s.strip()]
    algs = ["OCO", "PSO"] if args.smoke else ALGS
    seeds = list(range(2 if args.smoke else args.seeds))
    pop, iters = (5, 8) if args.smoke else (POP, ITERS)

    jobs = [(rho, p, a, s, pop, iters) for rho in rhos for p in plants
            for a in algs for s in seeds]

    print("=" * 78)
    print("耦合剂量：ρ=%s × %d 对象 × %d 算法 × %d 种子 = %d run"
          % (rhos, len(plants), len(algs), len(seeds), len(jobs)))
    for rho in rhos:
        (m1lo, m1hi), (m2lo, m2hi) = m_box(rho)
        print("  ρ=%.2f  m1∈[%.4g, %.4g]  m2∈[%.4g, %.4g]  （g 框不变）"
              % (rho, m1lo, m1hi, m2lo, m2hi))
    print("  可达增益 A: g1∈[%.4g,%.4g] g2∈[%.4g,%.4g]"
          % (G1[0], G1[1], G2[0], G2[1]))
    print("=" * 78, flush=True)

    jl = os.path.join(HERE, "results", "stage9_rows.jsonl")
    t0 = time.time()
    rows = []
    with open(jl, "w", encoding="utf-8") as fh:
        with Pool(min(args.workers, len(jobs))) as pool:
            for i, r in enumerate(pool.imap_unordered(run_one, jobs), 1):
                if not r.get("err"):
                    J = r["J_ext"]
                    r["logJ"] = (math.log10(J) if (np.isfinite(J) and J > 0) else None)
                rows.append(r)
                fh.write(json.dumps(r, ensure_ascii=False) + "\n")
                fh.flush()
                if i % 4 == 0 or i == len(jobs):
                    el = time.time() - t0
                    print("  %3d/%d  %5.1f min  ETA %.1f min"
                          % (i, len(jobs), el / 60,
                             el / i * (len(jobs) - i) / 60), flush=True)

    summary = {}
    print("\n" + "=" * 78)
    print("各臂汇总（外部 IAE，log10）")
    print("=" * 78)
    for p in plants:
        for rho in rhos:
            sub = [r for r in rows if r["plant"] == p and r["rho"] == rho
                   and not r.get("err") and r.get("logJ") is not None]
            if not sub:
                continue
            lj = np.array([r["logJ"] for r in sub])
            key = "%s|rho=%.2f" % (p, rho)
            summary[key] = dict(n=len(sub), median_log10=float(np.median(lj)),
                                feas_rate=float(sum(1 for r in sub if r["feasible"]) / len(sub)),
                                per_alg={a: float(np.median([r["logJ"] for r in sub
                                                            if r["alg"] == a])) for a in algs})
            print("  %s  n=%2d  中位 log10 IAE=%+.4f  可行率=%5.1f%%"
                  % (key, len(sub), summary[key]["median_log10"],
                     100 * summary[key]["feas_rate"]))

    with open(os.path.join(HERE, args.out), "w", encoding="utf-8") as fh:
        json.dump(dict(rhos=rhos, plants=plants, eps={"A": EPS_A, "B": EPS_B},
                       g_box=dict(g1=G1, g2=G2, k1max=K1MAX, k2min=K2MIN),
                       m_boxes={str(r): [list(m_box(r)[0]), list(m_box(r)[1])] for r in rhos},
                       summary=summary, rows=rows), fh, ensure_ascii=False, indent=1)
    print("\n已写入 %s  （%.1f min）" % (args.out, (time.time() - t0) / 60))


if __name__ == "__main__":
    main()
