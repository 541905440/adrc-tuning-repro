# -*- coding: utf-8 -*-
"""
stage12_scoring_feasibility.py — 2×2：评分函数 × 可行性处理（回应审稿 SYN-2 / R1-M1）
=====================================================================================
问题
----
Table 9 的因子 B 两个水平是两套完整表述：
  (W,P) = 分量归一化加权 J_F0（罚函数/无约束）      ← 已有：stage4 F0 格
  (I,C) = 约束式 A1（IAE + 四约束 + Deb 支配规则）  ← 已有：stage4 A1 格
η²(B)=0.977 是这两个完整表述之间的对比，不能单独归因于“目标函数选择”。

设计
----
补齐 2×2 缺的两格（plant A，同 9 维 base 框、同 5 算法、同 12 种子、同 420 评估预算）：
  (I,P)  只最小化 IAE，无四条硬约束（发散/失稳罚 BIG）
  (W,C)  最小化分量归一化加权指标，但四条硬约束以 Deb 可行优先罚项进入
于是四格 = 评分函数 S∈{W,I} × 可行性处理 F∈{P,C}，各自 60 run，平衡。
响应：同一外部判据 log10(J_ext)，J_ext = A1 口径的归一化 IAE（与 stage4 完全一致）。

用法
----
    python stage12_scoring_feasibility.py --smoke
    python stage12_scoring_feasibility.py --cells IP,WC --seeds 12 --workers 6
输出
    results/stage12_rows.jsonl
    results/stage12_scoring_feasibility.json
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
import adrc_model as m
import adrc_pipeline as ap
from oco import OCO  # noqa: F401

DIM = 9
POP, ITERS = 20, 20
BIG = 1.0e6
ALGS = ["OCO", "PSO", "DE", "GWO", "HHO"]
BOUNDS = (0.0, 1.0)

PLANT_A = dict(a1p=2.0, a2p=3.0, b=1.0 / 15.0)
EPS_A = dict(ss=0.02, os=0.20, tv=0.125, sat=0.05)

A_REF = 1.0
U_REF = abs(m.DEF["a2p"]) * m.DEF["ref_amp"] / m.DEF["b"]
REF = m.DEF["ref_amp"]

_PLANT = {}
_EPS = {}


def weighted_scalar(d):
    """与 stage4_variance.f0_scalar 同式：分量归一化加权指标。"""
    return (0.6 * d["acc"] / A_REF
            + 0.3 * d["err"] / REF
            + 0.1 * d["u"] / U_REF)


def cell_pack(theta, scr, fea):
    """返回 (优化用标量, 外部评价 dict)。

    scr='W': 分量归一化加权指标;  scr='I': 归一化 IAE
    fea='P': 无硬约束（仅失稳/发散罚 BIG）;  fea='C': A1 四约束的 Deb 可行优先罚项
    """
    r = A1.evaluate(theta, metric="iae", eps=_EPS.get("A", EPS_A), mode="std",
                    **_PLANT.get("A", PLANT_A))
    if r.get("diverge"):
        return BIG, dict(J=math.inf, feasible=False, cv=math.inf)
    if scr == "W":
        j = weighted_scalar(r["raw"])
        if not math.isfinite(j):
            return BIG, dict(J=math.inf, feasible=False, cv=math.inf)
    else:
        j = float(r["J"])
    if fea == "C" and not r["feasible"]:
        val = j + 1000.0 * (1.0 + r["cv"]) + 1.0
    else:
        val = j
    return val, dict(J=float(r["J"]), feasible=bool(r["feasible"]), cv=float(r["cv"]))


def build_alg(name, func, seed, pop, iters):
    if name == "OCO":
        a = OCO(func, DIM, BOUNDS, pop_size=pop, iters=iters, seed=seed)
        a.do_ls = False
        return a
    from competitors.algorithms import PSO, DE, GWO, HHO
    return dict(PSO=PSO, DE=DE, GWO=GWO, HHO=HHO)[name](
        func, DIM, BOUNDS, pop_size=pop, iters=iters)


def run_one(job):
    alg, scr, fea, seed, pop, iters = job
    t0 = time.time()
    _PLANT["A"] = PLANT_A
    _EPS["A"] = EPS_A
    np.random.seed(seed)
    trace = []

    def f(x):
        v, _ = cell_pack(ap.decode(np.asarray(x, dtype=float)), scr, fea)
        trace.append(v)
        return v

    try:
        a = build_alg(alg, f, seed, pop, iters)
        xb, fb, _ = a.optimize(return_history=True)
        xb = np.clip(np.asarray(xb, dtype=float), 0.0, 1.0)
    except Exception as e:
        return dict(alg=alg, scr=scr, fea=fea, seed=seed,
                    err="%s: %s" % (type(e).__name__, e), sec=time.time() - t0)

    th = ap.decode(xb)
    ext = A1.evaluate(th, metric="iae", eps=EPS_A, mode="std", **PLANT_A)
    div = bool(ext.get("diverge"))
    J = float("inf") if div else float(ext["J"])
    feas = False if div else bool(ext["feasible"])
    return dict(alg=alg, scr=scr, fea=fea, seed=seed, f_best=float(fb),
                J_ext=J, feasible=feas,
                cv=float("inf") if div else float(ext["cv"]),
                n_eval=len(trace), theta=[float(v) for v in th],
                sec=time.time() - t0)


def main():
    ap_ = argparse.ArgumentParser()
    ap_.add_argument("--cells", default="IP,WC")
    ap_.add_argument("--seeds", type=int, default=12)
    ap_.add_argument("--workers", type=int, default=11)
    ap_.add_argument("--smoke", action="store_true")
    ap_.add_argument("--resume", action="store_true")
    ap_.add_argument("--out", default="results/stage12_scoring_feasibility.json")
    args = ap_.parse_args()

    cells = []
    for c in args.cells.split(","):
        c = c.strip()
        if c:
            cells.append((c[0], c[1]))
    algs = ["OCO", "PSO"] if args.smoke else ALGS
    seeds = list(range(2 if args.smoke else args.seeds))
    pop, iters = (5, 8) if args.smoke else (POP, ITERS)

    jobs = [(a, s, f, sd, pop, iters) for (s, f) in cells for a in algs for sd in seeds]
    jl = os.path.join(HERE, "results", "stage12_rows.jsonl")
    old = []
    if args.resume and os.path.exists(jl):
        old = [json.loads(l) for l in open(jl, encoding="utf-8") if l.strip()]
        done = {(r["alg"], r["scr"], r["fea"], r["seed"]) for r in old
                if not r.get("err") and r.get("logJ") is not None}
        jobs = [j for j in jobs if (j[0], j[1], j[2], j[3]) not in done]
        print("续跑：已有 %d 条，待跑 %d 条" % (len(old), len(jobs)), flush=True)

    print("=" * 78)
    print("2×2 评分×可行性：格 %s × %d 算法 × %d 种子 = %d run（plant A）"
          % (cells, len(algs), len(seeds), len(jobs)))
    print("=" * 78, flush=True)

    t0 = time.time()
    rows = list(old)
    with open(jl, "a" if args.resume else "w", encoding="utf-8") as fh:
        with Pool(min(args.workers, max(1, len(jobs)))) as pool:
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
                          % (i, len(jobs), el / 60, el / i * (len(jobs) - i) / 60),
                          flush=True)

    summary = {}
    for (s, f) in cells:
        sub = [r for r in rows if r["scr"] == s and r["fea"] == f and not r.get("err")
               and r.get("logJ") is not None]
        if not sub:
            continue
        lj = np.array([r["logJ"] for r in sub])
        summary["%s%s" % (s, f)] = dict(
            n=len(sub), median_log10=float(np.median(lj)),
            feas_rate=float(sum(1 for r in sub if r["feasible"]) / len(sub)),
            per_alg={a: float(np.median([r["logJ"] for r in sub if r["alg"] == a]))
                     for a in algs})
        print("  %s%s n=%d 中位 %.4f 可行率 %.0f%%"
              % (s, f, len(sub), summary["%s%s" % (s, f)]["median_log10"],
                 100 * summary["%s%s" % (s, f)]["feas_rate"]))

    with open(os.path.join(HERE, args.out), "w", encoding="utf-8") as fh:
        json.dump(dict(cells=cells, summary=summary, rows=rows), fh,
                  ensure_ascii=False, indent=1)
    print("\n已写入 %s  （%.1f min）" % (args.out, (time.time() - t0) / 60))


if __name__ == "__main__":
    main()
