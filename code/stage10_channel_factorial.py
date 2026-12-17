# -*- coding: utf-8 -*-
"""
stage10_channel_factorial.py — 2×2 通道因子：效应落在哪条增益通道
=================================================================
背景
----
stage9 把"解耦度"做成标量 ρ（b = m·κ^(−ρ)，g = m·κ^(1−ρ)），补了 ρ=½：
A 只兑现 E(1) 的 26%（p=0.18），B 兑现 45%。效应次线性，与"∝ 耦合度"不符。

本脚本把 ρ 拆成两条通道，各自取 0 或 1：
    ρ1 作用于 b11（控制增益 g11 = b11·κ1）
    ρ2 作用于 b12（g12 = b12·κ2）

    (0,0) = wide       （已有）
    (1,1) = gdr2       （已有）
    (1,0) = 只有控制增益直接参数化      ← 新跑
    (0,1) = 只有 g12 直接参数化         ← 新跑

两条通道的 m 框各自反解，使 g1∈[10,315493]、g2∈[5e-4,100] 的可达矩形在四格中相同；
(a1,a2,δ) 的框四格相同；目标函数不变。

预注册判读（跑之前写死，不许事后改）
------------------------------------
    (1,0) 占 E(1) ≥70% 且 (0,1) ≤30%  → 效应定位到控制通道，机制可写"控制增益 "
    (1,0)、(0,1) 都在 30–70%           → 无定位，机制段撤掉，只留已测效应
    (0,1) > (1,0)                      → 与预测相反，按"控制通道"解释的部分撤回

用法
----
    python stage10_channel_factorial.py --selfcheck
    python stage10_channel_factorial.py --cells 1:0,0:1 --plants A --seeds 12
输出
    results/stage10_rows.jsonl
    results/stage10_channel_factorial.json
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

G1 = (S6.LB_WIDE[3], S6.UB_GDR[3])          # 10, 315493
G2 = (S6.LB_GDR[4], S6.UB_WIDE[4])          # 5e-4, 100
K1MAX = S6.LB_BASE[8] ** (S6.LB_BASE[6] - 1.0)
K2MIN = S6.LB_BASE[8] ** (S6.UB_BASE[7] - 1.0)

_PLANT = {}
_EPS = {}


def box1(r):
    if r == 0.0:
        return S6.LB_WIDE[3], S6.UB_WIDE[3]
    if r == 1.0:
        return S6.LB_GDR[3], S6.UB_GDR[3]
    e = 1.0 - r
    return G1[0], G1[1] / K1MAX ** e


def box2(r):
    if r == 0.0:
        return S6.LB_WIDE[4], S6.UB_WIDE[4]
    if r == 1.0:
        return S6.LB_GDR[4], S6.UB_GDR[4]
    e = 1.0 - r
    return G2[0] / K2MIN ** e, G2[1]


def decode(x, r1, r2):
    x = np.clip(np.asarray(x, dtype=float), 0.0, 1.0)
    th = S6.LB_BASE + x * (S6.UB_BASE - S6.LB_BASE)
    lo1, hi1 = box1(r1)
    lo2, hi2 = box2(r2)
    m1 = lo1 + x[3] * (hi1 - lo1)
    m2 = lo2 + x[4] * (hi2 - lo2)
    k1 = S6.kappa(th[6], th[8])
    k2 = S6.kappa(th[7], th[8])
    th[3] = m1 * k1 ** (-r1)
    th[4] = m2 * k2 ** (-r2)
    return th


def pack(theta, plant):
    r = A1.evaluate(theta, metric="iae", eps=_EPS[plant], mode=FAL, **_PLANT[plant])
    if r.get("diverge"):
        return BIG, dict(J=math.inf, feasible=False, cv=math.inf)
    val = r["J"] if r["feasible"] else r["J"] + 1000.0 * (1.0 + r["cv"]) + 1.0
    return val, dict(J=r["J"], feasible=bool(r["feasible"]), cv=r["cv"])


def run_one(job):
    r1, r2, plant, alg, seed, pop, iters = job
    t0 = time.time()
    _PLANT[plant] = PLANT_A if plant == "A" else PLANT_B
    _EPS[plant] = EPS_A if plant == "A" else EPS_B
    np.random.seed(seed)
    trace = []

    def f(x):
        v, _ = pack(decode(x, r1, r2), plant)
        trace.append(v)
        return v

    try:
        a = S6.build_alg(alg, f, seed, pop, iters)
        xb, fb, _ = a.optimize(return_history=True)
        xb = np.clip(np.asarray(xb, dtype=float), 0.0, 1.0)
    except Exception as e:
        return dict(r1=r1, r2=r2, plant=plant, alg=alg, seed=seed,
                    err="%s: %s" % (type(e).__name__, e), sec=time.time() - t0)

    th = decode(xb, r1, r2)
    ext = A1.evaluate(th, metric="iae", eps=_EPS[plant], mode=FAL, **_PLANT[plant])
    div = bool(ext.get("diverge"))
    J = float("inf") if div else float(ext["J"])
    feas = False if div else bool(ext["feasible"])
    g11 = float(th[3] * S6.kappa(th[6], th[8]))
    g12 = float(th[4] * S6.kappa(th[7], th[8]))
    return dict(r1=r1, r2=r2, plant=plant, alg=alg, seed=seed, f_best=float(fb),
                J_ext=J, feasible=feas, n_eval=len(trace),
                theta=[float(v) for v in th], g11=g11, g12=g12, sec=time.time() - t0)


def refs():
    out = {}
    for plant, fw, fg in (("A", "stage6_gdr.json", "stage6_gdr2.json"),
                          ("B", "stage7_plant2.json", "stage7_plant2.json")):
        for tag, fn, layer in (("wide", fw, "wide"), ("gdr2", fg, "gdr2")):
            d = json.load(open(os.path.join(HERE, "results", fn), encoding="utf-8"))
            for r in d["rows"]:
                if r.get("layer") == layer and not r.get("err") and r.get("logJ") is not None:
                    out[(plant, tag, r["alg"], r["seed"])] = r["J_ext"]
    return out


def selfcheck():
    REF = refs()
    print("自检：(0,0) 应复现 wide，(1,1) 应复现 gdr2（逐位）", flush=True)
    jobs = [(0.0, 0.0, "A", "OCO", 0, POP, ITERS), (1.0, 1.0, "A", "OCO", 0, POP, ITERS)]
    with Pool(2) as pool:
        got = list(pool.imap(run_one, jobs))
    bad = 0
    for job, r in zip(jobs, got):
        tag = "wide" if job[0] == 0.0 else "gdr2"
        exp = REF.get((job[2], tag, job[3], job[4]))
        g = r.get("J_ext")
        same = exp is not None and abs(g - exp) <= 1e-12 * max(1.0, abs(exp))
        bad += 0 if same else 1
        print("  (%.0f,%.0f) %s J=%.12e ref=%.12e %s"
              % (job[0], job[1], tag, g, exp, "OK" if same else "MISMATCH"), flush=True)
    print("自检%s（%d 处不一致）" % ("通过" if bad == 0 else "失败", bad), flush=True)
    return bad


def main():
    ap_ = argparse.ArgumentParser()
    ap_.add_argument("--cells", default="1:0,0:1")
    ap_.add_argument("--plants", default="A")
    ap_.add_argument("--seeds", type=int, default=12)
    ap_.add_argument("--workers", type=int, default=11)
    ap_.add_argument("--selfcheck", action="store_true")
    ap_.add_argument("--smoke", action="store_true")
    ap_.add_argument("--resume", action="store_true")
    ap_.add_argument("--out", default="results/stage10_channel_factorial.json")
    args = ap_.parse_args()

    if args.selfcheck:
        sys.exit(1 if selfcheck() else 0)

    cells = []
    for s in args.cells.split(","):
        s = s.strip()
        if not s:
            continue
        a, b = s.split(":")
        cells.append((float(a), float(b)))
    plants = [s.strip() for s in args.plants.split(",") if s.strip()]
    algs = ["OCO", "PSO"] if args.smoke else ALGS
    seeds = list(range(2 if args.smoke else args.seeds))
    pop, iters = (5, 8) if args.smoke else (POP, ITERS)

    jobs = [(r1, r2, p, a, s, pop, iters) for (r1, r2) in cells
            for p in plants for a in algs for s in seeds]

    jl = os.path.join(HERE, "results", "stage10_rows.jsonl")
    old = []
    if args.resume and os.path.exists(jl):
        old = [json.loads(l) for l in open(jl, encoding="utf-8") if l.strip()]
        done = {(r["r1"], r["r2"], r["plant"], r["alg"], r["seed"])
                for r in old if not r.get("err") and r.get("logJ") is not None}
        jobs = [j for j in jobs if (j[0], j[1], j[2], j[3], j[4]) not in done]
        print("续跑：已有 %d 条，待跑 %d 条" % (len(old), len(jobs)), flush=True)

    print("=" * 78)
    print("通道因子：%s × %d 对象 × %d 算法 × %d 种子 = %d run"
          % (cells, len(plants), len(algs), len(seeds), len(jobs)))
    for r1, r2 in cells:
        lo1, hi1 = box1(r1)
        lo2, hi2 = box2(r2)
        print("  (%g,%g)  m1∈[%.4g,%.4g]  m2∈[%.4g,%.4g]" % (r1, r2, lo1, hi1, lo2, hi2))
    print("  可达 g1∈[%.4g,%.4g]  g2∈[%.4g,%.4g]（四格相同）"
          % (G1[0], G1[1], G2[0], G2[1]))
    print("=" * 78, flush=True)

    t0 = time.time()
    rows = list(old)
    with open(jl, "w" if not args.resume else "a", encoding="utf-8") as fh:
        with Pool(min(args.workers, len(jobs))) as pool:
            for i, r in enumerate(pool.imap_unordered(run_one, jobs), 1):
                if not r.get("err"):
                    J = r["J_ext"]
                    r["logJ"] = math.log10(J) if (np.isfinite(J) and J > 0) else None
                rows.append(r)
                fh.write(json.dumps(r, ensure_ascii=False) + "\n")
                fh.flush()
                if i % 4 == 0 or i == len(jobs):
                    el = time.time() - t0
                    print("  %3d/%d  %5.1f min  ETA %.1f min"
                          % (i, len(jobs), el / 60, el / i * (len(jobs) - i) / 60), flush=True)

    summary = {}
    print("\n" + "=" * 78)
    print("各格汇总（外部 IAE，log10）")
    print("=" * 78)
    for p in plants:
        for (r1, r2) in cells:
            sub = [r for r in rows if r["plant"] == p and r["r1"] == r1 and r["r2"] == r2
                   and not r.get("err") and r.get("logJ") is not None]
            if not sub:
                continue
            lj = np.array([r["logJ"] for r in sub])
            key = "%s|%g:%g" % (p, r1, r2)
            summary[key] = dict(n=len(sub), median_log10=float(np.median(lj)),
                                feas_rate=float(sum(1 for r in sub if r["feasible"]) / len(sub)),
                                g11_med=float(np.median([r["g11"] for r in sub])),
                                g12_med=float(np.median([r["g12"] for r in sub])),
                                per_alg={a: float(np.median([r["logJ"] for r in sub
                                                            if r["alg"] == a])) for a in algs})
            print("  %s  n=%2d  中位 %+.4f  可行率=%5.1f%%  g11=%.3g  g12=%.3g"
                  % (key, len(sub), summary[key]["median_log10"],
                     100 * summary[key]["feas_rate"],
                     summary[key]["g11_med"], summary[key]["g12_med"]))

    with open(os.path.join(HERE, args.out), "w", encoding="utf-8") as fh:
        json.dump(dict(cells=cells, plants=plants, eps={"A": EPS_A, "B": EPS_B},
                       g_box=dict(g1=G1, g2=G2), summary=summary, rows=rows),
                  fh, ensure_ascii=False, indent=1)
    print("\n已写入 %s  （%.1f min）" % (args.out, (time.time() - t0) / 60))


if __name__ == "__main__":
    main()
