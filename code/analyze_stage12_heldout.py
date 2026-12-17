# -*- coding: utf-8 -*-
"""
analyze_stage12_heldout.py — 2×2 设计（S 评分 × F 可行性）的留出判据复评
=========================================================================
回应 R1-M4 / R2-M5：0.966 只在原始外部判据（A1 口径归一化 IAE）上报告，
且 (I, P) 格 100% 不可行却给出最低 IAE。这里把 240 个终解用 neutral_criterion
（N0/N+/N- 三变体，均不是任何一格的优化目标）重新打分，重复同一平衡设计 ANOVA。

输入：stage4_variance.json（WP、IC 两格终解 theta）与 stage12_scoring_feasibility.json
     （WC、IP 两格终解 theta）。输出：results/stage12_heldout.json
"""
import json
import math
import os
import sys

import numpy as np
from scipy.stats import rankdata

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
R = os.path.join(HERE, "results")

import neutral_criterion as NC  # noqa: E402
import analyze_stage12 as A12  # noqa: E402

TAGS = {"WP": ("W", "P"), "WC": ("W", "C"), "IP": ("I", "P"), "IC": ("I", "C")}


def load_thetas():
    out = {k: [] for k in TAGS}
    d4 = json.load(open(os.path.join(R, "stage4_neutral.json"), encoding="utf-8"))["rows"]
    for r in d4:
        if r.get("err") or r.get("theta") is None:
            continue
        key = "WP" if r["fit"] == "F0" else ("IC" if r["fit"] == "A1" else None)
        if key:
            out[key].append((r["alg"], r["seed"], r["theta"]))
    d12 = json.load(open(os.path.join(R, "stage12_scoring_feasibility.json"), encoding="utf-8"))["rows"]
    for r in d12:
        if r.get("err") or r.get("theta") is None:
            continue
        out[r["scr"] + r["fea"]].append((r["alg"], r["seed"], r["theta"]))
    return {k: sorted(v) for k, v in out.items()}


def main():
    th = load_thetas()
    res = {}
    n_variants = [n for n, _ in NC.VARIANTS]
    for vname, gain in NC.VARIANTS:
        cells = {}
        for key, (s, f) in TAGS.items():
            for alg, seed, theta in th[key]:
                ev = NC.evaluate(theta, gain)
                cells.setdefault(key, []).append(dict(alg=alg, seed=seed, J=float(ev["j"])))
        rows = []
        for key, (s, f) in TAGS.items():
            for r in cells[key]:
                rows.append(dict(cell=key, S=1.0 if s == "I" else -1.0,
                                 F=1.0 if f == "C" else -1.0, alg=r["alg"],
                                 y=math.log10(r["J"]), J=r["J"]))
        y = np.array([r["y"] for r in rows])
        a = A12.anova(rows, y)
        ar = A12.anova(rows, rankdata(y))
        med = {k: float(np.median([math.log10(r["J"]) for r in cells[k]])) for k in TAGS}
        medJ = {k: float(np.median([r["J"] for r in cells[k]])) for k in TAGS}
        res[vname] = dict(gain=gain, n=len(rows),
                          eta2_log={k: a[k]["eta2"] for k in A12.FULL + ["residual"]},
                          F_log={k: a[k]["F"] for k in A12.FULL},
                          eta2_rank={k: ar[k]["eta2"] for k in A12.FULL + ["residual"]},
                          cell_median_log10=med, cell_median_J=medJ)
        print(vname, "n=%d" % len(rows), " ".join("%s eta2=%.4f(F=%.1f)" %
              (k, a[k]["eta2"], a[k]["F"]) for k in A12.FULL))
        print("   rank:", " ".join("%s=%.4f" % (k, ar[k]["eta2"]) for k in A12.FULL),
              "| cell med log10:", {k: round(v, 3) for k, v in med.items()})
    with open(os.path.join(R, "stage12_heldout.json"), "w", encoding="utf-8") as fh:
        json.dump(res, fh, ensure_ascii=False, indent=1)
    print("saved")


if __name__ == "__main__":
    main()
