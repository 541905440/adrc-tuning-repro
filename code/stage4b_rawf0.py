# -*- coding: utf-8 -*-
"""
Stage 4b: 效应量分解（F0 用文献原式，未归一化）
=============================
目的
----
回答一个问题，而不是再发现一个问题：

    「在元启发式 + ADRC 参数整定这个问题上，
      算法之间的差异，与两个非算法因素相比，各解释多少方差？」

三因素（全交叉，平衡设计）
    A 算法   : OCO, PSO, DE, GWO, HHO           （5 水平）
    B 适应度 : F0 加权三指标 / A1 约束式        （2 水平）
    C fal    : paper（原文 Eq.35 字面）/ std（连续版）  （2 水平）

外部评价（与优化时用的标量无关，全部用 A1 口径）
    J_ext  = A1 的 IAE（无量纲）
    feas   = 是否满足四条硬约束
    最终解统一用 A1 evaluate 评价——这样 F0 cell 的「错位代价」才可测。

预注册判据（跑之前写死，不许事后改）
    H-A  算法主效应 η²(A) > 0.10        → 算法确实有可区分的作用
    H-B  适应度主效应 η²(B) > η²(A)     → 指标层比算法层更重要
    H-C  fal 主效应 η²(C) > 0.10        → 实现层不可忽略
    H-D  η²(A) + η²(B) + η²(C) < 0.60  → 存在大量交互，单一因素叙事不成立
    以上任一条不成立都照实报告，不改判据。

预算
    pop=20, iters=20 → 每 run 400 次仿真（所有算法严格相同）
    OCO 强制 do_ls=False（否则 NM 会绕过预算，见预注册 §3.3）
"""
import os
import sys
import json
import math
import time
import argparse
import numpy as np
from multiprocessing import Pool

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.abspath(os.path.join(HERE, "..", "..", "OCO_官方")))

import adrc_model as m
import adrc_pipeline as ap
import adrc_fitness_a1 as A1
from oco import OCO

DIM = m.DIM
BOUNDS = (0.0, 1.0)

# ---- F0 的归一化常数（必须让 F0 "看起来合理"，否则批评它量纲就是 trivial）----
A_REF = 1.0                                        # 1cm/0.1s² 的典型跟踪加速度
U_REF = abs(m.DEF["a2p"]) * m.DEF["ref_amp"] / m.DEF["b"]   # 稳态所需控制力
BIG = 1.0e6

ALGS = ["OCO", "PSO", "DE", "GWO", "HHO"]
FITS = ["F0"]            # 只补 F0 cell；A1 cell 复用 stage4_variance.json
FALS = ["paper", "std"]

POP = 20
ITERS = 20
BUDGET = POP * ITERS


def f0_scalar(theta, fal_mode):
    """文献原式：直接作用于物理量的加权三指标，不做分量归一化。

        J_F0 = 0.6*RMS(acc) + 0.3*RMS(err) + 0.1*RMS(u)

    stage4_variance.py 用的是分量归一化版（er 项被放大 100 倍，实际已换成
    err 主导的指标）。本补跑用原式，与文献逐字一致，作为主结果。
    """
    d = m.simulate(theta, fal_mode=fal_mode)
    if d.get("diverge") or d.get("unstable"):
        return BIG
    j = 0.6 * d["acc"] + 0.3 * d["err"] + 0.1 * d["u"]
    return j if math.isfinite(j) else BIG


def a1_pack(theta, fal_mode):
    """返回 (优化用标量, 外部评价 dict)。一次仿真。"""
    r = A1.evaluate(theta, metric="iae", mode=fal_mode)
    if r.get("diverge"):
        return BIG, dict(J=math.inf, feasible=False, cv=math.inf)
    if r["feasible"]:
        val = r["J"]
    else:
        val = r["J"] + 1000.0 * (1.0 + r["cv"]) + 1.0
    return val, dict(J=r["J"], feasible=bool(r["feasible"]), cv=r["cv"])


def make_func(kind, fal_mode, trace):
    """目标函数：x∈[0,1]^DIM → 标量。trace 记录每次评估的标量。"""
    def f(x):
        th = ap.decode(np.asarray(x, dtype=float))
        if kind == "F0":
            v = f0_scalar(th, fal_mode)
        else:
            v, _ = a1_pack(th, fal_mode)
        trace.append(v)
        return v
    return f


def build_alg(name, func, seed, pop, iters):
    if name == "OCO":
        # OCO 在 __init__ 里用 seed 设全局 np.random，且 do_ls 默认 dim<10 为 True
        a = OCO(func, DIM, BOUNDS, pop_size=pop, iters=iters, seed=seed)
        a.do_ls = False           # 强制关闭，否则 NM 绕过预算（预注册 §3.3）
        return a
    from competitors.algorithms import PSO, DE, GWO, HHO
    cls = dict(PSO=PSO, DE=DE, GWO=GWO, HHO=HHO)
    return cls[name](func, DIM, BOUNDS, pop_size=pop, iters=iters)


def run_one(job):
    alg_name, fit, fal, seed, pop, iters = job
    t0 = time.time()
    np.random.seed(seed)
    trace = []
    func = make_func(fit, fal, trace)
    try:
        alg = build_alg(alg_name, func, seed, pop, iters)
        xb, fb, hist = alg.optimize(return_history=True)
        xb = np.clip(np.asarray(xb, dtype=float), 0.0, 1.0)
    except Exception as e:                     # 单点失败不该拖垮整批
        return dict(alg=alg_name, fit=fit, fal=fal, seed=seed,
                    err="%s: %s" % (type(e).__name__, e), sec=time.time() - t0)

    # 统一外部评价：A1 口径
    th = ap.decode(xb)
    ext = A1.evaluate(th, metric="iae", mode=fal)
    _div = bool(ext.get("diverge"))
    J_ext = float("inf") if _div else float(ext["J"])
    feas = False if _div else bool(ext["feasible"])
    _cv = float("inf") if _div else float(ext["cv"])

    tr = np.asarray(trace, dtype=float)
    tr = np.minimum.accumulate(tr)             # 最优值轨迹
    # 按评估数取里程碑（budget 20/50/100/200/400）
    marks = {}
    for k in (20, 50, 100, 200, 400):
        if tr.size >= k:
            marks[str(k)] = float(tr[k - 1])

    return dict(alg=alg_name, fit=fit, fal=fal, seed=seed,
                f_best=float(fb), J_ext=J_ext, feasible=feas, cv=_cv,
                n_eval=len(trace), marks=marks, sec=time.time() - t0)


def eta_squared(rows, key="logJ"):
    """委托给 stage4_variance.eta_squared。

    2026-11-26：原实现和 stage4_variance 里的一样，先对格子取均值再算 ss_tot，
    等于用组间平方和当分母。现在只保留一份实现。
    """
    from stage4_variance import eta_squared as _impl
    return _impl(rows, key)


def main():
    ap_ = argparse.ArgumentParser()
    ap_.add_argument("--smoke", action="store_true")
    ap_.add_argument("--small", action="store_true", help="小预算，仅验证脚本")
    ap_.add_argument("--seeds", type=int, default=12)
    ap_.add_argument("--fals", default="std", help="std / paper / std,paper")
    ap_.add_argument("--workers", type=int, default=11)
    ap_.add_argument("--out", default="results/stage4b_rawf0.json")
    args = ap_.parse_args()

    algs = ["OCO", "PSO"] if args.smoke else ALGS
    seeds = list(range(2 if args.smoke else args.seeds))
    fals = [s.strip() for s in args.fals.split(",") if s.strip()]
    pop, iters = (5, 8) if args.small else (POP, ITERS)
    budget = pop * iters
    jobs = [(a, f, fal, s, pop, iters) for a in algs for f in FITS
            for fal in fals for s in seeds]
    print("=" * 82)
    print("Stage 4 效应量分解：%d cell × %d 种子 = %d 次 run，每 run %d 次仿真"
          % (len(algs) * len(FITS) * len(fals), len(seeds), len(jobs), budget))
    print("  算法 %s | 适应度 %s | fal %s" % (algs, FITS, fals))
    print("=" * 82, flush=True)

    t0 = time.time()
    rows = []
    with Pool(min(args.workers, len(jobs))) as pool:
        for i, r in enumerate(pool.imap_unordered(run_one, jobs), 1):
            rows.append(r)
            if i % 8 == 0 or i == len(jobs):
                el = time.time() - t0
                eta = el / i * (len(jobs) - i) / 60
                print("  %3d/%d  %5.1f min elapsed  ETA %.1f min"
                      % (i, len(jobs), el / 60, eta), flush=True)

    errs = [r for r in rows if r.get("err")]
    if errs:
        print("\n失败 %d 条，前 3 条：" % len(errs))
        for r in errs[:3]:
            print("  ", r["alg"], r["fit"], r["fal"], r["seed"], r["err"])

    # 响应：log10(J_ext)，不可行/发散记为哨兵（比任何可行解差 6 个量级）
    fin = [r["J_ext"] for r in rows if not r.get("err") and np.isfinite(r["J_ext"]) and r["J_ext"] > 0]
    sent = (max(fin) * 1e6) if fin else 1.0
    for r in rows:
        if r.get("err"):
            continue
        J = r["J_ext"]
        r["logJ"] = math.log10(J) if (np.isfinite(J) and J > 0) else math.log10(sent)

    # 排名版：对哨兵取值不敏感，作为 logJ 分析的稳健性对照。
    # 注意：这里的 rank 是**全部 60 run 的全局序**，不是 cell 内秩、也不是 seed 内秩。
    # 做算法间比较时不能直接取均值，需按 seed 重新算。
    valid = [r for r in rows if not r.get("err")]
    if valid:
        vals = np.array([r["logJ"] for r in valid], dtype=float)
        rk = np.argsort(np.argsort(vals)).astype(float) + 1.0
        for r, v in zip(valid, rk):
            r["rank"] = float(v)

    # 实际评估次数（用于核对"同预算"是否真的成立）
    ne = {}
    for r in rows:
        if not r.get("err"):
            ne.setdefault((r["alg"], r["fit"]), []).append(r["n_eval"])
    print("\n实际评估次数（每 run）：")
    for k in sorted(ne):
        v = ne[k]
        print("  %-4s/%-2s  min=%d  max=%d  均值=%.1f" % (k[0], k[1], min(v), max(v), float(np.mean(v))))

    res = dict(n_runs=len(rows), n_fail=len(errs), budget=budget,
               pop=pop, iters=iters, seeds=len(seeds), algs=algs, fals=fals,
               elapsed_min=(time.time() - t0) / 60)

    for key, label in (("logJ", "外部评价 log10(IAE)，A1 口径"),
                       ("rank", "同一响应的秩变换（抗哨兵值）")):
        e = eta_squared(rows, key)
        if e:
            res["eta_" + key] = e
            print("\n" + "=" * 82)
            print("方差分解 —— 响应：%s" % label)
            print("=" * 82)
            for k, v in sorted(e["eta"].items(), key=lambda x: -x[1]):
                print("  %-10s η² = %6.3f  %s" % (k, v, "█" * int(v * 60)))
            print("\n  各水平中位数（log10 IAE，越小越好）：")
            for fac in ("alg", "fit", "fal"):
                s = "  ".join("%s=%+.3f" % (k, v) for k, v in e["med"][fac].items())
                print("    %-4s %s" % (fac, s))

    # 可行率
    print("\n" + "=" * 82)
    print("可行率（A1 四条硬约束全部满足的比例）")
    print("=" * 82)
    from collections import defaultdict
    fr = defaultdict(lambda: [0, 0])
    for r in rows:
        if r.get("err"):
            continue
        for fac, lv in (("alg", r["alg"]), ("fit", r["fit"]), ("fal", r["fal"]),
                        ("alg×fit", r["alg"] + "/" + r["fit"])):
            fr[(fac, lv)][1] += 1
            fr[(fac, lv)][0] += 1 if r["feasible"] else 0
    for fac in ("alg", "fit", "fal", "alg×fit"):
        cells = [(lv, a, b) for (f2, lv), (a, b) in fr.items() if f2 == fac]
        cells.sort()
        line = "  ".join("%s:%3.0f%%" % (lv, 100.0 * a / b) for lv, a, b in cells)
        print("  %-8s %s" % (fac, line))
    res["feas_rate"] = {"%s|%s" % (f2, lv): [a, b] for (f2, lv), (a, b) in fr.items()}

    # 预算-效应量敏感性（同一批 run 截断，零额外成本）
    print("\n" + "=" * 82)
    print("预算敏感性：截断同一批 run，看 η²(A_alg) 是否随预算变化")
    print("=" * 82)
    sens = {}
    for k in ("20", "50", "100", "200", "400"):
        sub = [dict(r) for r in rows if not r.get("err") and k in r.get("marks", {})]
        for r in sub:
            r["logJ@"] = r["marks"][k]
        if len(sub) < 10:
            continue
        e = eta_squared(sub, "logJ@")
        if not e:
            continue
        sens[k] = {kk: float(vv) for kk, vv in e["eta"].items()}
        print("  budget=%-4s η²(A)=%.3f  η²(B)=%.3f  η²(C)=%.3f  η²(AB)=%.3f  η²(resid)=%.3f"
              % (k, e["eta"]["A_alg"], e["eta"]["B_fit"], e["eta"]["C_fal"],
                 e["eta"]["AB"], e["eta"]["resid"]))
    res["budget_sensitivity"] = sens

    os.makedirs(os.path.dirname(args.out) or ".", exist_ok=True)
    with open(args.out, "w", encoding="utf-8") as fh:
        json.dump(dict(summary=res, rows=rows), fh, ensure_ascii=False, indent=1)
    print("\n已写入 %s  （%.1f min）" % (args.out, res["elapsed_min"]))


if __name__ == "__main__":
    main()
