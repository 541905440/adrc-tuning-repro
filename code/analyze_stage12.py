# -*- coding: utf-8 -*-
"""
analyze_stage12.py — 2×2 评分×可行性（回应 SYN-2 / R1-M1：η²(B)=0.977 不能单独归因于目标函数）
=========================================================================================
四格（plant A，base 9 维框，5 算法 × 12 种子 = 60 run/格，420 评估预算）：
  (W, P)  分量归一化加权指标，无硬约束（仅罚函数）   <- 已有：stage4_variance.json fit=F0
  (I, C)  归一化 IAE + A1 四约束（Deb 可行优先）      <- 已有：stage4_variance.json fit=A1
  (I, P)  仅归一化 IAE，无四条硬约束（stage12 新跑）
  (W, C)  加权指标 + 四条硬约束以 Deb 罚项进入（stage12 新跑）
响应：log10(外部判据 J_ext)（A1 口径的归一化 IAE，与 stage4 完全相同）。

设计：2(S) × 2(F) × 5(alg) 平衡，每格 12 种子，n=240。
ANOVA：对 log10 J_ext 做全交互模型（1 + S + F + alg + SxF + Sxalg + Fxalg + SxFxalg，
df = 19，残差 df = 220），各项 marginal SS = 从全模型剔除该项后的 RSS 增量。
同法在秩变换 y 上重复一遍（秩 ANOVA 作为非参数稳健性检查）。

输出
  results/stage12_analysis.json
  results/stage12_analysis.md
"""
import json
import math
import os

import numpy as np
from scipy.stats import rankdata

HERE = os.path.dirname(os.path.abspath(__file__))
R = os.path.join(HERE, "results")
ALGS = ["OCO", "PSO", "DE", "GWO", "HHO"]
TAGS = {"WP": ("W", "P"), "WC": ("W", "C"), "IP": ("I", "P"), "IC": ("I", "C")}


def load():
    d = json.load(open(os.path.join(R, "stage4_variance.json"), encoding="utf-8"))["rows"]
    cells = {"WP": [], "IC": []}
    for r in d:
        if r.get("err"):
            continue
        J = r.get("J_ext")
        if not (isinstance(J, (int, float)) and math.isfinite(J) and J > 0):
            continue
        rec = dict(alg=r["alg"], seed=r["seed"], J=float(J), feas=bool(r["feasible"]))
        if r["fit"] == "F0":
            cells["WP"].append(rec)
        elif r["fit"] == "A1":
            cells["IC"].append(rec)
    d2 = json.load(open(os.path.join(R, "stage12_scoring_feasibility.json"), encoding="utf-8"))["rows"]
    for r in d2:
        if r.get("err"):
            continue
        J = r.get("J_ext")
        if not (isinstance(J, (int, float)) and math.isfinite(J) and J > 0):
            continue
        key = r["scr"] + r["fea"]
        cells.setdefault(key, []).append(dict(alg=r["alg"], seed=r["seed"], J=float(J),
                                              feas=bool(r["feasible"])))
    return cells


def design(cells):
    rows = []
    for key, (s, f) in TAGS.items():
        for r in cells.get(key, []):
            rows.append(dict(cell=key, S=1.0 if s == "I" else -1.0, F=1.0 if f == "C" else -1.0,
                             alg=r["alg"], y=math.log10(r["J"]), J=r["J"], feas=r["feas"]))
    return rows


def build_X(rows, terms):
    """返回设计矩阵与列名；terms 是项的列表，例 ['S','F','alg','SxF']。"""
    n = len(rows)
    cols, names = [np.ones(n)], ["const"]
    S = np.array([r["S"] for r in rows])
    F = np.array([r["F"] for r in rows])
    # 效应编码（最后一个算法取 -1），平衡设计下各项正交，Type III SS 可加
    ind = {}
    for a in ALGS[:-1]:
        ind[a] = np.array([1.0 if r["alg"] == a else (-1.0 if r["alg"] == ALGS[-1] else 0.0)
                           for r in rows])
    ind[ALGS[-1]] = None
    for t in terms:
        if t == "S":
            cols.append(S); names.append("S")
        elif t == "F":
            cols.append(F); names.append("F")
        elif t == "alg":
            for a in ALGS[:-1]:
                cols.append(ind[a]); names.append("alg:" + a)
        elif t == "SxF":
            cols.append(S * F); names.append("SxF")
        elif t == "Sxalg":
            for a in ALGS[:-1]:
                cols.append(S * ind[a]); names.append("Sxalg:" + a)
        elif t == "Fxalg":
            for a in ALGS[:-1]:
                cols.append(F * ind[a]); names.append("Fxalg:" + a)
        elif t == "SxFxalg":
            for a in ALGS[:-1]:
                cols.append(S * F * ind[a]); names.append("SxFxalg:" + a)
        elif t == "alg|cell":
            # 每格单独的算法截距（等价于完整 20 参数单元均值模型）
            for k in TAGS:
                for a in ALGS:
                    m = np.array([1.0 if (r["cell"] == k and r["alg"] == a) else 0.0 for r in rows])
                    cols.append(m); names.append("%s:%s" % (k, a))
    return np.column_stack(cols)


def rss(X, y):
    b, *_ = np.linalg.lstsq(X, y, rcond=None)
    resid = y - X @ b
    return float(resid @ resid)


FULL = ["S", "F", "alg", "SxF", "Sxalg", "Fxalg", "SxFxalg"]
LABELS = {"S": "S (scoring: I vs W)", "F": "F (feasibility: C vs P)", "alg": "alg",
          "SxF": "SxF", "Sxalg": "Sxalg", "Fxalg": "Fxalg", "SxFxalg": "SxFxalg"}


def anova(rows, y):
    n = len(y)
    ss_tot = float(((y - y.mean()) ** 2).sum())
    Xf = build_X(rows, FULL)
    rss_f = rss(Xf, y)
    df_err = n - Xf.shape[1]
    s2 = rss_f / df_err
    out = {}
    for t in FULL:
        red = [c for c in FULL if c != t]
        Xr = build_X(rows, red)
        ss = rss(Xr, y) - rss_f
        df = Xf.shape[1] - Xr.shape[1]
        out[t] = dict(label=LABELS[t], SS=ss, df=int(df), MS=ss / df,
                      F=(ss / df) / s2, eta2=ss / ss_tot)
    out["residual"] = dict(SS=rss_f, df=int(df_err), MS=s2, eta2=rss_f / ss_tot)
    out["total"] = dict(SS=ss_tot, df=n - 1)
    return out


def summarize(cells):
    out = {}
    for key in ("WP", "WC", "IP", "IC"):
        rows = cells.get(key, [])
        if not rows:
            out[key] = None
            continue
        labs = np.array([math.log10(r["J"]) for r in rows])
        out[key] = dict(
            n=len(rows),
            median_log10=float(np.median(labs)),
            mean_log10=float(labs.mean()),
            iqr_log10=float(np.percentile(labs, 75) - np.percentile(labs, 25)),
            span_ratio=float(10 ** (labs.max() - labs.min())),
            feas_rate=float(np.mean([r["feas"] for r in rows])),
            by_alg_log10={a: float(np.median([math.log10(r["J"]) for r in rows if r["alg"] == a]))
                          for a in ALGS},
            by_alg_feas={a: float(np.mean([r["feas"] for r in rows if r["alg"] == a]))
                         for a in ALGS},
        )
    return out


def alg_friedman(cells):
    """每格内 5 算法 × 12 种子块的 Friedman 检验（对 log10 秩）。"""
    from scipy.stats import friedmanchisquare
    out = {}
    for key in ("WP", "WC", "IP", "IC"):
        rows = cells.get(key, [])
        if len(rows) != 60:
            continue
        by = {a: {} for a in ALGS}
        for r in rows:
            by[r["alg"]][r["seed"]] = math.log10(r["J"])
        seeds = sorted(set(r["seed"] for r in rows))
        mat = [[by[a][s] for s in seeds] for a in ALGS]
        try:
            st, p = friedmanchisquare(*mat)
            out[key] = dict(stat=float(st), p=float(p))
        except Exception as e:  # noqa
            out[key] = dict(err=str(e))
    return out


def main():
    cells = load()
    summ = summarize(cells)
    rows = design(cells)
    y = np.array([r["y"] for r in rows])
    res = dict(cells_used={k: len(v) for k, v in cells.items()}, cells=summ)

    if len(rows) == 240:
        a = anova(rows, y)
        res["anova_log10"] = a
        yr = rankdata(y)
        a_r = anova(rows, yr)
        res["anova_rank"] = a_r
        # 等价写法：总体单元均值模型 SS_cells = 20 参数模型 RSS 差
        Xc = build_X(rows, ["alg|cell"])
        rss_cells = rss(Xc, y)
        res["check_cells_SS"] = dict(between_cells_SS=float(((y - y.mean()) ** 2).sum()) - rss_cells,
                                     df_between=len(rows) - 0 * 1 - (len(rows) - Xc.shape[1]) - 0,
                                     sum_of_terms_SS=sum(a[k]["SS"] for k in FULL))
        res["friedman"] = alg_friedman(cells)

    with open(os.path.join(R, "stage12_analysis.json"), "w", encoding="utf-8") as fh:
        json.dump(res, fh, ensure_ascii=False, indent=1)

    L = ["# Stage 12 — 2x2 scoring x feasibility (plant A, 240 runs)", ""]
    for key in ("WP", "WC", "IP", "IC"):
        c = summ.get(key)
        if c:
            L.append("%s: n=%d median log10=%.4f mean=%.4f IQR=%.3f span=%.2fx feas=%.0f%%"
                     % (key, c["n"], c["median_log10"], c["mean_log10"], c["iqr_log10"],
                        c["span_ratio"], 100 * c["feas_rate"]))
            L.append("    by alg median log10: " + "  ".join(
                "%s=%.3f(feas %.0f%%)" % (a, c["by_alg_log10"][a], 100 * c["by_alg_feas"][a])
                for a in ALGS))
    if "anova_log10" in res:
        for tag, title in (("anova_log10", "ANOVA on log10 J_ext"),
                           ("anova_rank", "ANOVA on rank(log10 J_ext)")):
            L.append("")
            L.append(title + " (balanced 2x2x5, 12 seeds, n=240):")
            for k in FULL + ["residual", "total"]:
                v = res[tag][k]
                if k in FULL:
                    L.append("  %-10s SS=%8.4f df=%3d MS=%8.4f F=%8.2f eta2=%.4f"
                             % (k, v["SS"], v["df"], v.get("MS", 0), v.get("F", 0), v["eta2"]))
                else:
                    L.append("  %-10s SS=%8.4f df=%3d eta2=%.4f"
                             % (k, v["SS"], v["df"], v.get("eta2", float("nan"))))
        L.append("")
        L.append("check: sum term SS = %.4f  between-cells SS = %.4f"
                 % (res["check_cells_SS"]["sum_of_terms_SS"],
                    res["check_cells_SS"]["between_cells_SS"]))
        if "friedman" in res:
            L.append("Friedman within cell: " + "; ".join(
                "%s chi2=%.2f p=%.2g" % (k, v["stat"], v["p"]) for k, v in res["friedman"].items()))
    md = "\n".join(L) + "\n"
    with open(os.path.join(R, "stage12_analysis.md"), "w", encoding="utf-8") as fh:
        fh.write(md)
    print(md)


if __name__ == "__main__":
    main()
