# -*- coding: utf-8 -*-
"""
reg_interaction_check.py — 交互项稳健性检查（回应 R1-M4：t 值塌缩是否来自遗漏 a·lnδ 交互）

背景
----
恒等式 ln g = ln b + (a−1)·ln δ。增益坐标的线性模型
    ln J ~ ln g11 + ln g12 + a1 + a2 + ln δ
代回 b 坐标后自然产生两个交互项 a1·lnδ、a2·lnδ，而系数坐标的基准模型不含它们。
审稿人问：|t| 从 4.11/5.15 掉到 0.25/0.37 是否只是模型设定造成的。

检查
----
在同一批 200 个 LHS 点（Plant A: stage3_fal.json std 段；Plant B: probe_gdr_plant2.json）上，
对两个坐标各加 a1·(lnδ−mean)、a2·(lnδ−mean) 交互项（中心化，主效应解释在 lnδ 均值处），
报告 a1、a2 的 |t| 与 R²。中心化与不中心化给出同一拟合，只改变主效应的解释点。

用法
----
    python reg_interaction_check.py
输出
    results/reg_interaction_check.json
"""
import json
import math
import os

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
NAMES = ["r", "h0", "w0", "b11", "b12", "b13", "a1", "a2", "sigma"]


def ols(X, y):
    X = np.column_stack([np.ones(len(y))] + [np.asarray(c, float) for c in X])
    beta, *_ = np.linalg.lstsq(X, y, rcond=None)
    resid = y - X @ beta
    n, k = X.shape
    cov = (resid @ resid / (n - k)) * np.linalg.pinv(X.T @ X)
    t = beta / np.sqrt(np.diag(cov))
    r2 = 1 - (resid @ resid) / ((y - y.mean()) @ (y - y.mean()))
    return beta, t, r2


def load_rows():
    d = json.load(open(os.path.join(HERE, "results", "stage3_fal.json"),
                       encoding="utf-8"))["std"]
    A = []
    for p in d["points"]:
        J = p["J"]
        if not (isinstance(J, (int, float)) and math.isfinite(J) and J > 0):
            continue
        th = dict(zip(NAMES, p["theta"]))
        if th["sigma"] <= 0 or th["b11"] <= 0 or th["b12"] <= 0:
            continue
        A.append((th, J))
    d = json.load(open(os.path.join(HERE, "results", "probe_gdr_plant2.json"),
                       encoding="utf-8"))
    B = [(p["theta"], p["J"]) for p in d["points"]]
    return A, B


def stats(rows):
    col = lambda k: np.array([r[0][k] for r in rows], float)
    b11, b12, a1, a2, sd = col("b11"), col("b12"), col("a1"), col("a2"), col("sigma")
    y = np.log(np.array([r[1] for r in rows], float))
    ln = np.log
    g11, g12 = b11 * sd ** (a1 - 1.0), b12 * sd ** (a2 - 1.0)
    lc = ln(sd) - ln(sd).mean()
    out = {}
    for tag, base in (("coef", [ln(b11), ln(b12)]), ("gain", [ln(g11), ln(g12)])):
        _, t0, r20 = ols(base + [a1, a2, ln(sd)], y)
        _, t1, r21 = ols(base + [a1, a2, ln(sd), a1 * lc, a2 * lc], y)
        out[tag] = dict(
            t_noint=dict(a1=float(abs(t0[3])), a2=float(abs(t0[4])), r2=float(r20)),
            t_inter_centered=dict(a1=float(abs(t1[3])), a2=float(abs(t1[4])),
                                  r2=float(r21),
                                  ia1=float(abs(t1[5])), ia2=float(abs(t1[6]))),
        )
    out["n"] = len(rows)
    return out


def main():
    A, B = load_rows()
    res = dict(plantA=stats(A), plantB=stats(B))
    with open(os.path.join(HERE, "results", "reg_interaction_check.json"), "w",
              encoding="utf-8") as fh:
        json.dump(res, fh, ensure_ascii=False, indent=1)
    for plant in ("plantA", "plantB"):
        r = res[plant]
        print("== %s (n=%d)" % (plant, r["n"]))
        for tag in ("coef", "gain"):
            x = r[tag]
            print("   %-4s no-int |t| a1=%.2f a2=%.2f R2=%.3f | +centered a*lnDelta |t| a1=%.2f a2=%.2f "
                  "(ia1=%.2f ia2=%.2f) R2=%.3f"
                  % (tag, x["t_noint"]["a1"], x["t_noint"]["a2"], x["t_noint"]["r2"],
                     x["t_inter_centered"]["a1"], x["t_inter_centered"]["a2"],
                     x["t_inter_centered"]["ia1"], x["t_inter_centered"]["ia2"],
                     x["t_inter_centered"]["r2"]))


if __name__ == "__main__":
    main()
