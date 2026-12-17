# -*- coding: utf-8 -*-
"""
regression_two_plants.py — §5.3 的两对象回归对照，一次算清并落盘
================================================================
Plant A 的 J 直接取自 stage3_fal.json 的 std 段（200 个 LHS 点，已有仿真结果）；
Plant B 的 J 取自 probe_gdr_plant2.json（同一批 theta，重算的 J）。

两组回归完全同构（与 _probe_gdr.py / _probe_gdr_plant2.py 相同）：
    V1  lnJ ~ ln b11 + ln b12 + a1 + a2 + ln δ      （系数坐标）
    V2  lnJ ~ ln g11 + ln g12 + a1 + a2 + ln δ      （增益坐标，g = b·δ^(a−1)）
    成对  lnJ ~ 两个增益变量，报告解释方差

用法
    python regression_two_plants.py
输出
    results/regression_two_plants.json   正文 §5.3 表格的全部数字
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
    s2 = resid @ resid / (n - k)
    cov = s2 * np.linalg.pinv(X.T @ X)
    t = beta / np.sqrt(np.diag(cov))
    r2 = 1 - (resid @ resid) / ((y - y.mean()) @ (y - y.mean()))
    return beta, t, r2


def from_stage3():
    """Plant A：stage3_fal.json 的 std 段。"""
    d = json.load(open(os.path.join(HERE, "results", "stage3_fal.json"),
                       encoding="utf-8"))["std"]
    rows = []
    for p in d["points"]:
        J = p["J"]
        if not (isinstance(J, (int, float)) and math.isfinite(J) and J > 0):
            continue
        th = dict(zip(NAMES, p["theta"]))
        if th["sigma"] <= 0 or th["b11"] <= 0 or th["b12"] <= 0:
            continue
        rows.append((th, J))
    return rows


def from_probe_plant2():
    """Plant B：probe_gdr_plant2.json 存下的 theta 与 J。"""
    d = json.load(open(os.path.join(HERE, "results", "probe_gdr_plant2.json"),
                       encoding="utf-8"))
    return [(p["theta"], p["J"]) for p in d["points"]], d


def stats(rows):
    col = lambda k: np.array([r[0][k] for r in rows], float)
    b11, b12, a1, a2, sd = col("b11"), col("b12"), col("a1"), col("a2"), col("sigma")
    J = np.array([r[1] for r in rows], float)
    k1, k2 = sd ** (a1 - 1.0), sd ** (a2 - 1.0)
    g11, g12 = b11 * k1, b12 * k2
    y = np.log(J)
    ln = np.log

    coef_b, t_b, r2_b = ols([ln(b11), ln(b12), a1, a2, ln(sd)], y)
    coef_g, t_g, r2_g = ols([ln(g11), ln(g12), a1, a2, ln(sd)], y)
    _, _, r2_pair_b = ols([ln(b11), ln(b12)], y)
    _, _, r2_pair_g = ols([ln(g11), ln(g12)], y)
    return dict(
        n=len(rows),
        t_b=dict(a1=float(t_b[3]), a2=float(t_b[4]), delta=float(t_b[5])),
        t_g=dict(a1=float(t_g[3]), a2=float(t_g[4]), delta=float(t_g[5])),
        coef_b=dict(a1=float(coef_b[3]), a2=float(coef_b[4])),
        coef_g=dict(a1=float(coef_g[3]), a2=float(coef_g[4])),
        r2=dict(full_b=float(r2_b), full_g=float(r2_g),
                pair_b=float(r2_pair_b), pair_g=float(r2_pair_g)),
        kappa=dict(min=float(k1.min()), max=float(k1.max())),
    )


def main():
    A = from_stage3()
    Brows, Braw = from_probe_plant2()
    sa = stats(A)
    sb = stats(Brows)
    # 系数（V1 中 a1/a2 的斜率）单独取，供正文"系数"对照
    out = dict(plantA=sa, plantB=sb)
    with open(os.path.join(HERE, "results", "regression_two_plants.json"),
              "w", encoding="utf-8") as fh:
        json.dump(out, fh, ensure_ascii=False, indent=1)

    hdr = "%-22s %14s %14s" % ("", "Plant A", "Plant B")
    print(hdr)
    print("-" * len(hdr))
    for lab, ka, kb in [
        ("n", sa["n"], sb["n"]),
        ("|t| a1 (coefficient)", abs(sa["t_b"]["a1"]), abs(sb["t_b"]["a1"])),
        ("|t| a1 (gain)", abs(sa["t_g"]["a1"]), abs(sb["t_g"]["a1"])),
        ("|t| a2 (coefficient)", abs(sa["t_b"]["a2"]), abs(sb["t_b"]["a2"])),
        ("|t| a2 (gain)", abs(sa["t_g"]["a2"]), abs(sb["t_g"]["a2"])),
        ("R2 pair (b,b)", sa["r2"]["pair_b"], sb["r2"]["pair_b"]),
        ("R2 pair (g,g)", sa["r2"]["pair_g"], sb["r2"]["pair_g"]),
        ("R2 full (b)", sa["r2"]["full_b"], sb["r2"]["full_b"]),
        ("R2 full (g)", sa["r2"]["full_g"], sb["r2"]["full_g"]),
        ("kappa1 min", sa["kappa"]["min"], sb["kappa"]["min"]),
        ("kappa1 max", sa["kappa"]["max"], sb["kappa"]["max"]),
    ]:
        if isinstance(ka, int):
            print("%-22s %14d %14d" % (lab, ka, kb))
        else:
            print("%-22s %14.4f %14.4f" % (lab, ka, kb))
    print("\n已写入 results/regression_two_plants.json")


if __name__ == "__main__":
    main()
