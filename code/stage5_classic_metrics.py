# -*- coding: utf-8 -*-
"""
stage5_classic_metrics.py
=========================
为「转投中文核心」补一张传统控制指标对比表（改造大纲 §4.3）。

数据来源（不重新优化、不重新采样）
----------------------------------
results/stage4_neutral.json 的 120 行，每行含最终解 theta（9 维物理参数）。
该文件是「留出准则」复跑：同算法、同 seed、同 420 次评估，
其 f_best 与 results/stage4_variance.json 主实验 120 行逐位相同（max |Δ|=0），
故 theta 即主实验 120 个最终解，可直接复用。

指标定义（与 A1 适应度的约束定义保持一致，便于相互核对）
--------------------------------------------------------
参考 r = 0.01 m，t = 1 s 施加阶跃；扰动 d = 0.005，t = 5 s 加入；仿真到 10 s。
  ess  : 稳态误差，100 × |mean(y[t>=8s]) − r| / r，与 A1 约束 g1 同源
  os   : 超调量，100 × max(0, max(y[t>=1s])/r − 1)，与 A1 约束 g2 同源
  ts_s : 阶跃调节时间，从 t=1 s 起进入 ±2% 误差带并维持至 t=5 s 的首次时刻减 1 s；
         若区间内始终未满足，记为截尾值 4.0 s
  ts_d : 扰动恢复时间，从 t=5 s 起重新进入 ±2% 带并维持至 10 s 的首次时刻减 5 s；
         若区间内始终未满足，记为截尾值 5.0 s
  iae  : 归一化 IAE = mean|e| / (r × 10 s)，与主实验外部准则同源
  feas : 是否满足 A1 四条硬约束

输出：转投_中文核心_2026-12-03/classic_metrics.json（逐 run 明细 + 分组统计）
"""
from __future__ import annotations

import json
import os
import sys
from multiprocessing import Pool

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.abspath(os.path.join(HERE, "..", "..", "OCO_官方")))

import adrc_model as m
import adrc_fitness_a1 as A1

ROOT = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
SRC = os.path.join(HERE, "results", "stage4_neutral.json")
OUT = os.path.join(ROOT, "转投_中文核心_2026-12-03", "classic_metrics.json")

REF = m.DEF["ref_amp"]
TS = m.DEF["Ts"]
BAND = 0.02


def _settle(trace, t0, t1):
    """返回 [t0,t1) 内进入 ±2% 带并保持到 t1 所需的时间；不满足则截尾为 t1-t0。"""
    seg = [(t, y) for (t, y, _r, _u, _a) in trace if t0 <= t < t1]
    if not seg:
        return t1 - t0
    bad = [t for (t, y) in seg if abs(y - REF) / REF > BAND]
    if not bad:
        return 0.0
    return (max(bad) - t0) + TS


def one(row):
    th = np.asarray(row["theta"], dtype=float)
    d = m.simulate(th, fal_mode="std", keep=True)
    if d.get("diverge") or d.get("unstable"):
        return dict(alg=row["alg"], fit=row["fit"], seed=row["seed"],
                    diverged=True, ess=None, os=None, ts_s=None, ts_d=None,
                    iae=None, feas=False)
    tr = d["trace"]
    ev = A1.evaluate(th, metric="iae", mode="std")
    return dict(
        alg=row["alg"], fit=row["fit"], seed=row["seed"], diverged=False,
        ess=100.0 * abs(d["yend"] - REF) / REF,
        os=100.0 * max(0.0, d["ymax"] / REF - 1.0),
        ts_s=_settle(tr, 1.0, 5.0),
        ts_d=_settle(tr, 5.0, 10.0),
        iae=ev["J"],
        feas=bool(ev["feasible"]),
    )


def stat(vals):
    v = np.asarray([x for x in vals if x is not None], dtype=float)
    if v.size == 0:
        return None
    return dict(n=int(v.size), median=float(np.median(v)),
                q1=float(np.percentile(v, 25)), q3=float(np.percentile(v, 75)),
                min=float(v.min()), max=float(v.max()))


def main():
    rows = json.load(open(SRC, encoding="utf-8"))["rows"]
    with Pool(8) as pool:
        recs = pool.map(one, rows, chunksize=4)

    algs = ["OCO", "PSO", "DE", "GWO", "HHO"]
    fits = ["F0", "A1"]
    out = {"source": "results/stage4_neutral.json (theta), stage4_variance.json (f_best)",
           "definitions": {"band": "±2% of reference", "ts_s_window": [1.0, 5.0],
                           "ts_d_window": [5.0, 10.0], "ess_window": [8.0, 10.0]},
           "groups": {}, "cells": {}, "rows": recs}

    for fit in fits:
        sub = [r for r in recs if r["fit"] == fit]
        out["cells"][fit] = {k: stat([r[k] for r in sub]) for k in ("ess", "os", "ts_s", "ts_d", "iae")}
        out["cells"][fit]["feasible"] = "%d/%d" % (sum(1 for r in sub if r["feas"]), len(sub))
        for alg in algs:
            g = [r for r in sub if r["alg"] == alg]
            key = "%s_%s" % (fit, alg)
            out["groups"][key] = {k: stat([r[k] for r in g]) for k in ("ess", "os", "ts_s", "ts_d", "iae")}
            out["groups"][key]["feasible"] = "%d/%d" % (sum(1 for r in g if r["feas"]), len(g))
            out["groups"][key]["diverged"] = sum(1 for r in g if r["diverged"])

    with open(OUT, "w", encoding="utf-8") as f:
        json.dump(out, f, ensure_ascii=False, indent=2)

    # 打印成可直接贴进论文的表格
    print("| 适应度 | 算法 | 稳态误差 /% | 超调量 /% | 阶跃调节时间 /s | 扰动恢复时间 /s | 可行率 |")
    print("|---|---|---|---|---|---|---|")
    for fit in fits:
        for alg in algs:
            g = out["groups"]["%s_%s" % (fit, alg)]
            fmt = lambda k: "%.3g [%.3g, %.3g]" % (g[k]["median"], g[k]["q1"], g[k]["q3"])
            print("| %s | %s | %s | %s | %s | %s | %s |" %
                  (fit, alg, fmt("ess"), fmt("os"), fmt("ts_s"), fmt("ts_d"), g["feasible"]))
    print("\n[cell]")
    for fit in fits:
        c = out["cells"][fit]
        print(fit, "ess", "%.3g" % c["ess"]["median"], "os", "%.3g" % c["os"]["median"],
              "ts_s", "%.3g" % c["ts_s"]["median"], "ts_d", "%.3g" % c["ts_d"]["median"],
              "feas", c["feasible"])
    print("\nsaved:", OUT)


if __name__ == "__main__":
    main()
