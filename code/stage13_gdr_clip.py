# -*- coding: utf-8 -*-
"""
stage13_gdr_clip.py — 对称对照：箱成员关系改为硬投影（不增加可行性约束、不加罚项）
=================================================================================
回应 R1-M3 / R2-M6（第二轮模拟审稿）：

stage11 的 `gdr_box` 把系数盒写成两条额外 Deb 可行性约束并进入罚项，
而 `wide` 把同一个盒写成变量边界；两臂的差别因此不只有坐标。本臂 `gdr_clip`
保持 `gdr2` 的搜索矩形与解码，把反解得到的 b11 = g11/κ1、b12 = g12/κ2
**硬投影**（clip）到同一个系数盒，于是：

  * 每一次评价都落在盒内（与 `wide` 相同：盒内没有不可行点，没有盒罚项）；
  * 四条 A1 约束的处理与 `wide`/`gdr_box` 完全一致（同一 a1_pack）；
  * 与 `gdr_box` 的差别仅在盒成员关系是投影而非约束。

与 `wide`（stage6_gdr.json `wide` 层 / stage7_plant2.json `wide` 层）配成
配对样本 (alg, seed)，比较同一可达集上的坐标效应。逐次记录被投影的比例。

用法
----
    python stage13_gdr_clip.py --smoke
    python stage13_gdr_clip.py --plants A,B --seeds 12 --workers 11
    python stage13_gdr_clip.py --resume
输出
    results/stage13_rows.jsonl
    results/stage13_matched_clip.json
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

B1_LO, B1_HI = float(S6.LB_WIDE[3]), float(S6.UB_WIDE[3])
B2_LO, B2_HI = float(S6.LB_WIDE[4]), float(S6.UB_WIDE[4])

_PLANT = {}
_EPS = {}


def decode_clip(x):
    """gdr2 解码后把 b11,b12 硬投影到系数盒；返回 (theta, was_clipped)。"""
    th = S6.decode(np.clip(np.asarray(x, dtype=float), 0.0, 1.0), "gdr2")
    b1 = min(max(float(th[3]), B1_LO), B1_HI)
    b2 = min(max(float(th[4]), B2_LO), B2_HI)
    clipped = (b1 != float(th[3])) or (b2 != float(th[4]))
    th[3] = b1
    th[4] = b2
    return th, clipped


def pack(th, plant):
    r = A1.evaluate(th, metric="iae", eps=_EPS[plant], mode=FAL, **_PLANT[plant])
    if r.get("diverge"):
        return BIG, False
    val = r["J"] if r["feasible"] else r["J"] + 1000.0 * (1.0 + r["cv"]) + 1.0
    return val, bool(r["feasible"])


def run_one(job):
    plant, alg, seed, pop, iters = job
    t0 = time.time()
    _PLANT[plant] = PLANT_A if plant == "A" else PLANT_B
    _EPS[plant] = EPS_A if plant == "A" else EPS_B
    np.random.seed(seed)
    n_clip = [0]
    n_eval = [0]

    def f(x):
        th, cl = decode_clip(x)
        v, _ = pack(th, plant)
        n_eval[0] += 1
        if cl:
            n_clip[0] += 1
        return v

    try:
        a = S6.build_alg(alg, f, seed, pop, iters)
        xb, fb, _ = a.optimize(return_history=True)
        xb = np.clip(np.asarray(xb, dtype=float), 0.0, 1.0)
    except Exception as e:
        return dict(plant=plant, alg=alg, seed=seed,
                    err="%s: %s" % (type(e).__name__, e), sec=time.time() - t0)

    th, _ = decode_clip(xb)
    ext = A1.evaluate(th, metric="iae", eps=_EPS[plant], mode=FAL, **_PLANT[plant])
    div = bool(ext.get("diverge"))
    J = float("inf") if div else float(ext["J"])
    return dict(plant=plant, alg=alg, seed=seed, arm="gdr_clip",
                f_best=float(fb), J_ext=J, feasible=bool((not div) and ext["feasible"]),
                cv=float("inf") if div else float(ext["cv"]),
                n_eval=n_eval[0], clip_frac=float(n_clip[0]) / max(1, n_eval[0]),
                theta=[float(v) for v in th],
                b11=float(th[3]), b12=float(th[4]),
                g11=float(th[3] * S6.kappa(th[6], th[8])),
                g12=float(th[4] * S6.kappa(th[7], th[8])),
                sec=time.time() - t0)


def main():
    ap_ = argparse.ArgumentParser()
    ap_.add_argument("--plants", default="A,B")
    ap_.add_argument("--seeds", type=int, default=12)
    ap_.add_argument("--workers", type=int, default=11)
    ap_.add_argument("--smoke", action="store_true")
    ap_.add_argument("--resume", action="store_true")
    ap_.add_argument("--out", default="results/stage13_matched_clip.json")
    args = ap_.parse_args()

    plants = [s.strip() for s in args.plants.split(",") if s.strip()]
    algs = ["OCO", "PSO"] if args.smoke else ALGS
    seeds = list(range(2 if args.smoke else args.seeds))
    pop, iters = (5, 8) if args.smoke else (POP, ITERS)

    jobs = [(p, a, s, pop, iters) for p in plants for a in algs for s in seeds]
    jl = os.path.join(HERE, "results", "stage13_rows.jsonl")
    old = []
    if args.resume and os.path.exists(jl):
        old = [json.loads(l) for l in open(jl, encoding="utf-8") if l.strip()]
        done = {(r["plant"], r["alg"], r["seed"]) for r in old
                if not r.get("err") and r.get("logJ") is not None}
        jobs = [j for j in jobs if (j[0], j[1], j[2]) not in done]
        print("续跑：已有 %d 条，待跑 %d 条" % (len(old), len(jobs)), flush=True)

    print("=" * 78)
    print("对称对照 gdr_clip（gdr2 框 + 系数盒硬投影，无额外约束/罚项）× %d 对象 × %d 算法 × %d 种子 = %d run"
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
                              mean_clip_frac=float(np.mean([r["clip_frac"] for r in sub])),
                              per_alg={a: float(np.median([r["logJ"] for r in sub
                                                           if r["alg"] == a])) for a in algs})
            print("  plant %s: n=%d 中位 %.4f 可行率 %.0f%% 平均投影比例 %.1f%%"
                  % (p, summary[p]["n"], summary[p]["median_log10"],
                     100 * summary[p]["feas_rate"], 100 * summary[p]["mean_clip_frac"]))

    with open(os.path.join(HERE, args.out), "w", encoding="utf-8") as fh:
        json.dump(dict(box=dict(b11=[B1_LO, B1_HI], b12=[B2_LO, B2_HI]),
                       summary=summary, rows=rows), fh, ensure_ascii=False, indent=1)
    print("\n已写入 %s  （%.1f min）" % (args.out, (time.time() - t0) / 60))


if __name__ == "__main__":
    main()
