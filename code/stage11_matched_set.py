# -*- coding: utf-8 -*-
"""
stage11_matched_set.py — 匹配可达集的坐标对照（回应审稿 SYN-1 / R1-M3 / R2-M2 / R3-M3）
=====================================================================================
问题
----
`gdr2` 在增益矩形 [10, 315493]×[5e-4, 100] 上搜索 g11,g12，反解 b = g/κ(a,δ) 时
b 不受系数盒约束，因此 `wide`（系数盒 b11∈[10,12560]）“可及”的解只是 `gdr2`
可达解集的一个子集。S4.6 已承认两臂不共享可达集（97%/88% 的 gdr2_fix 解在
wide_fix 盒外），于是 1.036/1.029 混合了坐标与可达空间扩张。

设计
----
新臂 `gdr_box`：搜索变量与边界完全同 `gdr2`，但在可行性判定里加回系数盒约束

    b11 = g11/κ1 ∈ [10, 12560],  b12 = g12/κ2 ∈ [0.05, 100]

约束违反量按相对偏差计，并入 Deb 式可行性优先罚项（与 A1 四约束同一套规则）。
于是 `gdr_box` 的可行解集与 `wide` 的可行解集在映射 x→theta 下**逐点一一对应**：
同一个闭环控制器，两臂只是用不同坐标表达；搜索空间（9 维、同一 [0,1]^9
超立方体、同一预算、同一算法与种子）相同。`wide` 对应的是已有的 stage6/stage7
`wide` 层（plant A: stage6_gdr.json; plant B: stage7_plant2.json）。

对比
----
  wide      vs gdr_box  : 匹配可达集（含系数盒约束）下的坐标效应
  gdr2      vs gdr_box  : 系数盒约束本身的代价（不约束的 gdr2 高估坐标效应多少）
  wide      vs gdr2     : 原口径（坐标+可达空间扩张）——保留，作为上界

用法
----
    python stage11_matched_set.py --smoke
    python stage11_matched_set.py --plants A,B --seeds 12 --workers 6
输出
    results/stage11_rows.jsonl            逐条追加，可续跑
    results/stage11_matched_set.json      汇总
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

# 系数盒（与 `wide` 层完全一致）
B1_LO, B1_HI = float(S6.LB_WIDE[3]), float(S6.UB_WIDE[3])   # 10, 12560
B2_LO, B2_HI = float(S6.LB_WIDE[4]), float(S6.UB_WIDE[4])   # 0.05, 100

_PLANT = {}
_EPS = {}


def box_violation(b11, b12):
    """相对偏差的约束违反量；0 表示在系数盒内。"""
    v = 0.0
    if b11 <= 0 or not math.isfinite(b11):
        return math.inf
    if b12 <= 0 or not math.isfinite(b12):
        return math.inf
    if b11 > B1_HI:
        v += b11 / B1_HI - 1.0
    elif b11 < B1_LO:
        v += B1_LO / b11 - 1.0
    if b12 > B2_HI:
        v += b12 / B2_HI - 1.0
    elif b12 < B2_LO:
        v += B2_LO / b12 - 1.0
    return v


def decode(x):
    """与 gdr2 完全相同的解码：x∈[0,1]^9 → theta，其中 th[3]=g11/κ1, th[4]=g12/κ2。"""
    return S6.decode(np.clip(np.asarray(x, dtype=float), 0.0, 1.0), "gdr2")


def pack(theta, plant, constrained=True):
    """返回 (优化用标量, 外部评价 dict)。constrained=False 即纯 gdr2（自检用）。"""
    r = A1.evaluate(theta, metric="iae", eps=_EPS[plant], mode=FAL, **_PLANT[plant])
    if r.get("diverge"):
        return BIG, dict(J=math.inf, feasible=False, feasible_box=False,
                         cv=math.inf, cv_box=math.inf)
    vb = box_violation(theta[3], theta[4]) if constrained else 0.0
    cv = r["cv"] + vb
    feas_box = vb <= 0.0
    feas = bool(r["feasible"]) and feas_box
    if feas:
        val = r["J"]
    else:
        val = r["J"] + 1000.0 * (1.0 + cv) + 1.0
    return val, dict(J=r["J"], feasible=bool(r["feasible"]), feasible_box=feas_box,
                     cv=r["cv"], cv_box=vb)


def run_one(job):
    plant, alg, seed, pop, iters, constrained = job
    t0 = time.time()
    _PLANT[plant] = PLANT_A if plant == "A" else PLANT_B
    _EPS[plant] = EPS_A if plant == "A" else EPS_B
    np.random.seed(seed)
    trace = []

    def f(x):
        v, _ = pack(decode(x), plant, constrained)
        trace.append(v)
        return v

    try:
        a = S6.build_alg(alg, f, seed, pop, iters)
        xb, fb, _ = a.optimize(return_history=True)
        xb = np.clip(np.asarray(xb, dtype=float), 0.0, 1.0)
    except Exception as e:
        return dict(plant=plant, alg=alg, seed=seed,
                    err="%s: %s" % (type(e).__name__, e), sec=time.time() - t0)

    th = decode(xb)
    ext = A1.evaluate(th, metric="iae", eps=_EPS[plant], mode=FAL, **_PLANT[plant])
    div = bool(ext.get("diverge"))
    J = float("inf") if div else float(ext["J"])
    feas = False if div else bool(ext["feasible"])
    vb = math.inf if div else box_violation(th[3], th[4])
    return dict(plant=plant, alg=alg, seed=seed, constrained=constrained,
                f_best=float(fb), J_ext=J, feasible=feas,
                feasible_box=bool((not div) and feas and vb <= 0.0),
                cv=float("inf") if div else float(ext["cv"]), cv_box=float(vb),
                n_eval=len(trace), theta=[float(v) for v in th],
                b11=float(th[3]), b12=float(th[4]),
                g11=float(th[3] * S6.kappa(th[6], th[8])),
                g12=float(th[4] * S6.kappa(th[7], th[8])),
                sec=time.time() - t0)


def ref_j(plant, layer, alg, seed):
    f = "stage6_gdr.json" if plant == "A" else "stage7_plant2.json"
    d = json.load(open(os.path.join(HERE, "results", f), encoding="utf-8"))
    for r in d["rows"]:
        if r.get("layer") == layer and r["alg"] == alg and r["seed"] == seed:
            return r["J_ext"]
    return None


def selfcheck():
    print("自检：constrained=False 的 OCO seed 0 必须复现 gdr2 归档 J_ext", flush=True)
    jobs = [("A", "OCO", 0, POP, ITERS, False)]
    with Pool(1) as pool:
        got = list(pool.imap(run_one, jobs))
    r = got[0]
    ref = ref_j("A", "gdr2", "OCO", 0)
    ok = ref is not None and "J_ext" in r and abs(r["J_ext"] - ref) <= 1e-12 * max(1.0, abs(ref))
    print("   J=%.12e ref=%.12e %s" % (r.get("J_ext"), ref if ref else float("nan"),
                                       "OK" if ok else "MISMATCH"), flush=True)
    return 0 if ok else 1


def main():
    ap_ = argparse.ArgumentParser()
    ap_.add_argument("--plants", default="A,B")
    ap_.add_argument("--seeds", type=int, default=12)
    ap_.add_argument("--workers", type=int, default=11)
    ap_.add_argument("--smoke", action="store_true")
    ap_.add_argument("--resume", action="store_true")
    ap_.add_argument("--selfcheck", action="store_true")
    ap_.add_argument("--out", default="results/stage11_matched_set.json")
    args = ap_.parse_args()

    if args.selfcheck:
        sys.exit(selfcheck())

    plants = [s.strip() for s in args.plants.split(",") if s.strip()]
    algs = ["OCO", "PSO"] if args.smoke else ALGS
    seeds = list(range(2 if args.smoke else args.seeds))
    pop, iters = (5, 8) if args.smoke else (POP, ITERS)

    jobs = [(p, a, s, pop, iters, True) for p in plants for a in algs for s in seeds]
    jl = os.path.join(HERE, "results", "stage11_rows.jsonl")
    old = []
    if args.resume and os.path.exists(jl):
        old = [json.loads(l) for l in open(jl, encoding="utf-8") if l.strip()]
        done = {(r["plant"], r["alg"], r["seed"]) for r in old
                if not r.get("err") and r.get("logJ") is not None}
        jobs = [j for j in jobs if (j[0], j[1], j[2]) not in done]
        print("续跑：已有 %d 条，待跑 %d 条" % (len(old), len(jobs)), flush=True)

    print("=" * 78)
    print("匹配可达集：gdr_box（gdr2 框 + 系数盒约束）× %d 对象 × %d 算法 × %d 种子 = %d run"
          % (len(plants), len(algs), len(seeds), len(jobs)))
    print("  系数盒 b11∈[%g, %g], b12∈[%g, %g]" % (B1_LO, B1_HI, B2_LO, B2_HI))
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
    for p in plants:
        sub = [r for r in rows if r["plant"] == p and not r.get("err")
               and r.get("logJ") is not None]
        if sub:
            lj = np.array([r["logJ"] for r in sub])
            summary[p] = dict(n=len(sub), median_log10=float(np.median(lj)),
                              feas_rate=float(sum(1 for r in sub if r["feasible"]) / len(sub)),
                              inchbox_rate=float(sum(1 for r in sub if r["cv_box"] <= 0) / len(sub)),
                              per_alg={a: float(np.median([r["logJ"] for r in sub
                                                           if r["alg"] == a])) for a in algs})
            print("  plant %s: n=%d 中位 %.4f 可行率 %.0f%% 盒内 %.0f%%"
                  % (p, summary[p]["n"], summary[p]["median_log10"],
                     100 * summary[p]["feas_rate"], 100 * summary[p]["inchbox_rate"]))

    with open(os.path.join(HERE, args.out), "w", encoding="utf-8") as fh:
        json.dump(dict(box=dict(b11=[B1_LO, B1_HI], b12=[B2_LO, B2_HI]),
                       summary=summary, rows=rows), fh, ensure_ascii=False, indent=1)
    print("\n已写入 %s  （%.1f min）" % (args.out, (time.time() - t0) / 60))


if __name__ == "__main__":
    main()
