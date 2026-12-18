# -*- coding: utf-8 -*-
"""Stage 14：以留出场景 IAE 为优化目标重跑 factorial 的一个新 Fit 水平。

回应第七轮 R1-M1 / R2-M2 / R2-M3。设计见 results/stage14_prereg.md（运行前写死）。

用法
    python stage14_neutral_refit.py --smoke
    python stage14_neutral_refit.py --workers 11
"""
from __future__ import annotations

import argparse
import json
import math
import os
import sys
import time
from multiprocessing import Pool

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.abspath(os.path.join(HERE, "..", "..", "OCO_官方")))

import adrc_model as m
import adrc_pipeline as ap
import adrc_fitness_a1 as A1
import neutral_criterion as nc
import stage4_variance as S4

BIG = 1.0e6
EPS = dict(ss=0.02, os=0.20, tv=0.125, sat=0.05)
R_FINAL = nc.REF_TAB[-1][1]


def held_pack(theta):
    """留出场景的目标值 + 四个可行性代理（Deb 支配用）。"""
    d = m.simulate(theta, ref_tab=nc.REF_TAB, dist_tab=nc.DIST_TAB,
                   t_end=nc.T_END, gain=1.0, fal_mode="std")
    if d.get("diverge") or d.get("unstable"):
        return BIG, dict(J=math.inf, feasible=False, cv=math.inf, diverge=True)
    j = float(d["iae"]) / (nc.REF_SCALE * nc.T_END)
    if not math.isfinite(j):
        return BIG, dict(J=math.inf, feasible=False, cv=math.inf, diverge=True)
    yend = d.get("yend", float("nan"))
    ymax = d.get("ymax", float("nan"))
    tv = d.get("tvu_rate", float("nan"))
    g1 = abs(yend - R_FINAL) / R_FINAL if math.isfinite(yend) else math.inf
    g2 = max(0.0, ymax / R_FINAL - 1.0) if math.isfinite(ymax) else math.inf
    g3 = tv if math.isfinite(tv) else math.inf
    g4 = float(d["sat"])
    viol = [max(0.0, g1 - EPS["ss"]), max(0.0, g2 - EPS["os"]),
            max(0.0, g3 - EPS["tv"]), max(0.0, g4 - EPS["sat"])]
    thresh = [EPS["ss"], EPS["os"], EPS["tv"], EPS["sat"]]
    cv = float(sum(v / max(t, 1e-12) for v, t in zip(viol, thresh)))
    feasible = cv <= 0.0
    val = j if feasible else j + BIG * (1.0 + cv) + 1.0
    return float(val), dict(J=j, feasible=feasible, cv=cv, diverge=False,
                            viol=[float(v) for v in viol])


def run_one(job):
    alg_name, seed, pop, iters = job
    t0 = time.time()
    np.random.seed(seed)
    trace = []

    def f(x):
        th = ap.decode(np.asarray(x, dtype=float))
        v, _ = held_pack(th)
        trace.append(v)
        return v

    try:
        alg = S4.build_alg(alg_name, f, seed, pop, iters)
        xb, fb, _hist = alg.optimize(return_history=True)
        xb = np.clip(np.asarray(xb, dtype=float), 0.0, 1.0)
    except Exception as e:
        return dict(alg=alg_name, fit="H", fal="std", seed=seed,
                    err="%s: %s" % (type(e).__name__, e), sec=time.time() - t0)

    th = ap.decode(xb)
    ext = A1.evaluate(th, metric="iae", mode="std")
    div = bool(ext.get("diverge"))
    j_ext = math.inf if div else float(ext["J"])
    return dict(
        alg=alg_name, fit="H", fal="std", seed=seed,
        f_best=float(fb),
        J_ext=j_ext, feasible=False if div else bool(ext["feasible"]),
        cv=math.inf if div else float(ext["cv"]),
        n_eval=len(trace), theta=[float(v) for v in th],
        neutral=nc.evaluate_all(th), sec=time.time() - t0,
    )


def main():
    ap_ = argparse.ArgumentParser()
    ap_.add_argument("--workers", type=int, default=11)
    ap_.add_argument("--seeds", type=int, default=12)
    ap_.add_argument("--smoke", action="store_true")
    args = ap_.parse_args()

    seeds = list(range(2 if args.smoke else args.seeds))
    jobs = [(a, s, 6 if args.smoke else S4.POP, 6 if args.smoke else S4.ITERS)
            for a in S4.ALGS for s in seeds]
    print("Stage14 jobs=%d, pop/iters=%s, workers=%d" %
          (len(jobs), "6/6" if args.smoke else "%d/%d" % (S4.POP, S4.ITERS),
           args.workers), flush=True)

    out_rows = os.path.join(HERE, "..", "results", "stage14_rows.jsonl")
    done = set()
    if os.path.exists(out_rows):
        for line in open(out_rows, encoding="utf-8"):
            try:
                r = json.loads(line)
                done.add((r["alg"], r["seed"]))
            except Exception:
                pass
    todo = [j for j in jobs if (j[0], j[1]) not in done]
    print("待跑 %d / 共 %d" % (len(todo), len(jobs)), flush=True)

    t_start = time.time()
    if todo:
        with Pool(min(args.workers, max(1, len(todo)))) as pool:
            with open(out_rows, "a", encoding="utf-8") as fh:
                for i, r in enumerate(pool.imap_unordered(run_one, todo), 1):
                    fh.write(json.dumps(r, ensure_ascii=False) + "\n")
                    fh.flush()
                    el = (time.time() - t_start) / 60.0
                    print("  %d/%d  %.1f min  %s seed %d  %.1fs" %
                          (i, len(todo), el, r["alg"], r["seed"], r.get("sec", 0.0)),
                          flush=True)

    rows = []
    for line in open(out_rows, encoding="utf-8"):
        try:
            rows.append(json.loads(line))
        except Exception:
            pass
    key = {}
    for r in rows:
        if not r.get("err"):
            key[(r["alg"], r["seed"])] = r
    rows = [key[k] for k in sorted(key)]
    out_json = os.path.join(HERE, "..", "results",
                            "stage14_neutral_refit.json" if not args.smoke
                            else "stage14_smoke.json")
    with open(out_json, "w", encoding="utf-8") as fh:
        json.dump(dict(n=len(rows), rows=rows,
                       elapsed_min=(time.time() - t_start) / 60.0,
                       smoke=args.smoke), fh, ensure_ascii=False, indent=1)
    print("已写入 %s （%.1f min）" % (out_json, (time.time() - t_start) / 60.0))


if __name__ == "__main__":
    main()
