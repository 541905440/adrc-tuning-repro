# -*- coding: utf-8 -*-
"""
cv_coordinate_models.py — 两坐标线性模型的样本外验证（回应 R1-M4/R2-M4 的后半句：
|t| 塌缩是否只是线性可加设定的产物）

同一批 200 个 LHS 点（Plant A: stage3_fal.json 的 std 段；Plant B: probe_gdr_plant2.json）上，
对系数坐标（ln b11, ln b12, a1, a2, lnδ）与增益坐标（ln g11, ln g12, a1, a2, lnδ），
分别在两个模型规格下做重复 5 折交叉验证：
  base   : 5 个主效应
  inter  : 5 个主效应 + 中心化交互项 a1·(lnδ−mean), a2·(lnδ−mean)
响应为 ln J。指标为池化样本外 R²（1 − 折外平方误差和 / 总平方和）与 RMSE。
折划分固定种子，两个坐标与两个规格共用同一组折。

用法
----
    python cv_coordinate_models.py
输出
    results/coordinate_cv.json
"""
import json
import math
import os

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
NAMES = ["r", "h0", "w0", "b11", "b12", "b13", "a1", "a2", "sigma"]
REPEATS = 20
FOLDS = 5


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


def design(rows, coord, inter):
    col = lambda k: np.array([r[0][k] for r in rows], float)
    b11, b12, a1, a2, sd = col("b11"), col("b12"), col("a1"), col("a2"), col("sigma")
    ln = np.log
    if coord == "coef":
        base = [ln(b11), ln(b12)]
    else:
        base = [ln(b11 * sd ** (a1 - 1.0)), ln(b12 * sd ** (a2 - 1.0))]
    X = base + [a1, a2, ln(sd)]
    if inter:
        lc = ln(sd) - ln(sd).mean()
        X = X + [a1 * lc, a2 * lc]
    return np.column_stack([np.ones(len(rows))] + X)


def cv(rows, coord, inter):
    y = np.log(np.array([r[1] for r in rows], float))
    X = design(rows, coord, inter)
    n = len(y)
    rng = np.random.default_rng(20261216)
    se_tot, sst_tot, n_tot = 0.0, 0.0, 0
    r2_rep, rmse_rep = [], []
    for _ in range(REPEATS):
        idx = rng.permutation(n)
        se, sst, cnt = 0.0, 0.0, 0
        for k in range(FOLDS):
            te = idx[k::FOLDS]
            tr = np.setdiff1d(idx, te)
            beta, *_ = np.linalg.lstsq(X[tr], y[tr], rcond=None)
            pred = X[te] @ beta
            se += float(((y[te] - pred) ** 2).sum())
            sst += float(((y[te] - y[tr].mean()) ** 2).sum())
            cnt += len(te)
        r2_rep.append(1.0 - se / sst)
        rmse_rep.append(math.sqrt(se / cnt))
        se_tot += se
        sst_tot += sst
        n_tot += cnt
    return dict(r2_oof=1.0 - se_tot / sst_tot,
                r2_mean=float(np.mean(r2_rep)), r2_sd=float(np.std(r2_rep)),
                rmse_lnJ=float(np.mean(rmse_rep)),
                rmse_lnJ_sd=float(np.std(rmse_rep)), n=n,
                repeats=REPEATS, folds=FOLDS)


def main():
    A, B = load_rows()
    res = {}
    for tag, rows in (("plantA", A), ("plantB", B)):
        res[tag] = {f"{coord}_{spec}": cv(rows, coord, spec == "inter")
                    for coord in ("coef", "gain") for spec in ("base", "inter")}
        print("== %s (n=%d)" % (tag, res[tag]["coef_base"]["n"]))
        for k, v in res[tag].items():
            print("   %-11s R2_oof=%.3f (rep %.3f±%.3f)  RMSE(lnJ)=%.3f"
                  % (k, v["r2_oof"], v["r2_mean"], v["r2_sd"], v["rmse_lnJ"]))
    with open(os.path.join(HERE, "results", "coordinate_cv.json"), "w",
              encoding="utf-8") as fh:
        json.dump(res, fh, ensure_ascii=False, indent=1)


if __name__ == "__main__":
    main()
