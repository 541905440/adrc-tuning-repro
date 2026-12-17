# -*- coding: utf-8 -*-
"""
analyze_stage11.py — 匹配可达集上的坐标效应（回应 SYN-1 / R1-M3 / R2-M2 / R3-M3）
================================================================================
读入
  results/stage11_matched_set.json   gdr_box 新臂（系数盒约束并入可行性，12 seeds × 5 alg × 2 plants）
  results/stage6_gdr.json            plant A: layer `wide`（系数盒 b11∈[10,12560], b12∈[0.05,100]）
  results/stage6_gdr2.json           plant A: layer `gdr2`（增益盒 [10,315493]×[5e-4,100]，无系数盒）
  results/stage7_plant2.json         plant B: layer `wide` / `gdr2`
输出
  results/stage11_analysis.json
  results/stage11_analysis.md
配对单位 (alg, seed)。paired(a,b) 返回的比值 = J(a)/J(b)：>1 表示 b 臂的 IAE 更低（b 更好）。
因此 wide_vs_box 即 gdr_box 相对 wide 的改进倍数，gdr2_vs_box 即 box 相对 gdr2 的改进，
gdr2_vs_wide 即 wide 相对 gdr2 的改进。
"""
import json
import os

import numpy as np
from scipy.stats import wilcoxon

HERE = os.path.dirname(os.path.abspath(__file__))
R = os.path.join(HERE, "results")


def load_rows(f):
    d = json.load(open(os.path.join(R, f), encoding="utf-8"))
    return d["rows"] if isinstance(d, dict) and "rows" in d else d


def keyed(rows, layer):
    out = {}
    for r in rows:
        if r.get("layer") != layer:
            continue
        if r.get("err") or r.get("logJ") is None:
            continue
        out[(r["alg"], r["seed"])] = r["J_ext"]
    return out


def row_stats(vals_by_key):
    """与 Table 6 行一致：log10 中位、IQR 宽度、算法中位跨度(倍数)、eta2(A)。"""
    lg = []
    by = {}
    for (alg, seed), v in vals_by_key.items():
        x = float(np.log10(v))
        lg.append(x)
        by.setdefault(alg, []).append(x)
    if not lg:
        return None
    lg = np.array(lg)
    grand = lg.mean()
    ssb = sum(len(v) * (np.mean(v) - grand) ** 2 for v in by.values())
    sst = float(((lg - grand) ** 2).sum())
    meds = {a: float(np.median(v)) for a, v in by.items()}
    return dict(n=len(lg), median_log10=float(np.median(lg)),
                iqr=float(np.percentile(lg, 75) - np.percentile(lg, 25)),
                span_ratio=float(10 ** (max(meds.values()) - min(meds.values()))),
                eta2_alg=float(ssb / sst) if sst > 0 else 0.0)


ALGS = ("OCO", "PSO", "DE", "GWO", "HHO")


def _wilcoxon(d):
    d = np.asarray(d, float)
    if len(d) < 6 or np.all(np.abs(d) < 1e-15):
        return float("nan"), float("nan")
    res = wilcoxon(d, zero_method="wilcox")
    return float(res.pvalue), float(res.statistic)


def paired(a, b):
    """a / b per (alg, seed); a, b dicts.

    零假设是两臂中位 log10(J) 相同，故检验作用在 log10(a/b) 上（等价于 a/b-1
    的符号秩检验）。早先对全为正的比值本身调用 wilcoxon，使各对照一律返回
    n=60 的全正近似 p=1.63e-11（第二轮模拟审稿审计确认，2026-12-16 修正）。
    另给出分算法（n=12，精确 p）与按种子汇合（12 个种子的均值 log 差）。
    """
    ks = sorted(set(a) & set(b))
    rat = np.array([a[k] / b[k] for k in ks], float)
    lg = np.log10(rat)
    p, W = _wilcoxon(lg)
    per_alg = {}
    for alg in ALGS:
        idx = [i for i, k in enumerate(ks) if k[0] == alg]
        if not idx:
            continue
        dd = lg[idx]
        pa, _ = _wilcoxon(dd)
        per_alg[alg] = dict(n=len(idx), n_better=int(np.sum(dd > 0)),
                            median_ratio=float(np.median(rat[idx])), p_wilcoxon=pa)
    seeds = sorted({k[1] for k in ks})
    sd = np.array([np.mean([np.log10(a[(al, s)] / b[(al, s)]) for al in ALGS
                            if (al, s) in a and (al, s) in b]) for s in seeds])
    ps, _ = _wilcoxon(sd)
    return dict(n=len(rat), median_ratio=float(np.median(rat)),
                median_log10=float(np.median(lg)),
                n_better=int(np.sum(rat > 1.0)),
                p_wilcoxon=p, W_stat=W,
                per_alg=per_alg,
                per_seed=dict(n=len(sd), n_better=int(np.sum(sd > 0)), p_wilcoxon=ps))


def main():
    s11 = json.load(open(os.path.join(R, "stage11_matched_set.json"), encoding="utf-8"))
    box_rows = {}
    for r in s11["rows"]:
        if r.get("err") or r.get("logJ") is None:
            continue
        box_rows.setdefault(r["plant"], {})[(r["alg"], r["seed"])] = r["J_ext"]

    A6 = load_rows("stage6_gdr.json")
    A62 = load_rows("stage6_gdr2.json")
    B7 = load_rows("stage7_plant2.json")
    arms = {
        "A": dict(wide=keyed(A6, "wide"), gdr2=keyed(A62, "gdr2"), gdr_box=box_rows.get("A", {})),
        "B": dict(wide=keyed(B7, "wide"), gdr2=keyed(B7, "gdr2"), gdr_box=box_rows.get("B", {})),
    }

    out = {}
    lines = ["# Stage 11 — coordinate effect on the matched attainable set", ""]
    for p in ("A", "B"):
        a = arms[p]
        med = {k: (float(np.median([np.log10(v) for v in d.values()])) if d else None)
               for k, d in a.items()}
        res = dict(
            n={k: len(d) for k, d in a.items()},
            median_log10=med,
            wide_vs_box=paired(a["wide"], a["gdr_box"]),
            gdr2_vs_box=paired(a["gdr2"], a["gdr_box"]),
            gdr2_vs_wide=paired(a["gdr2"], a["wide"]),
            by_alg={alg: dict(
                wide=float(np.median([v for (al, s), v in a["wide"].items() if al == alg])),
                box=float(np.median([v for (al, s), v in a["gdr_box"].items() if al == alg]))
                if a["gdr_box"] else None,
            ) for alg in ("OCO", "PSO", "DE", "GWO", "HHO")},
        )
        out[p] = res
        res["box_stats"] = row_stats(a["gdr_box"])
        res["wide_stats"] = row_stats(a["wide"])
        lines.append("## Plant %s" % p)
        lines.append("")
        lines.append("n: %s" % res["n"])
        lines.append("median log10 J: wide %.4f | gdr_box %.4f | gdr2 %.4f"
                     % (med["wide"], med["gdr_box"], med["gdr2"]))
        for tag in ("wide_vs_box", "gdr2_vs_box", "gdr2_vs_wide"):
            x = res[tag]
            lines.append("- %-12s n=%d med ratio %.4f (%.4f dex), better %d/%d, Wilcoxon p=%.3g"
                         % (tag, x["n"], x["median_ratio"], x["median_log10"],
                            x["n_better"], x["n"], x["p_wilcoxon"]))
        lines.append("")

    with open(os.path.join(R, "stage11_analysis.json"), "w", encoding="utf-8") as fh:
        json.dump(out, fh, ensure_ascii=False, indent=1)
    with open(os.path.join(R, "stage11_analysis.md"), "w", encoding="utf-8") as fh:
        fh.write("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
