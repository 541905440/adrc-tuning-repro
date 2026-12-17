# -*- coding: utf-8 -*-
"""
stage4_merged.py
================
把两次运行拼成完整的 5×2 平衡设计，作论文主结果：

  F0 cell  ← results/stage4b_rawf0.json   （文献原式，未归一化）
  A1 cell  ← results/stage4_variance.json （约束式；该文件的 F0 cell 不用）

两次运行的 A1 cell 是同一套脚本、同一预算、同一批种子，只是 f0_scalar 不同，
所以拼接不引入批次效应（A1 cell 的代码路径完全一致）。

输出：
  1. 三因素 η²（外部评价 log10 IAE）：A / B / AB
  2. 四条预注册判据
  3. 排序、可行率、A1 内 Friedman
  4. cell 内预算敏感性
  5. 与归一化版 F0（stage4_variance 的 F0 cell）的对照
"""
import os
import json
import math
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
RES = os.path.join(HERE, "results")
ALGS = ["OCO", "PSO", "DE", "GWO", "HHO"]


def eta_two_way(rows, key="logJ"):
    """2 因素平衡设计：A（5 水平）× B（2 水平）。返回 η²(A), η²(B), η²(AB)。"""
    cells = {}
    for r in rows:
        if not np.isfinite(r[key]):
            continue
        cells.setdefault((r["alg"], r["fit"]), []).append(r[key])
    keys = list(cells.keys())
    n = min(len(cells[k]) for k in keys)
    y = np.array([np.mean(cells[k][:n]) for k in keys], float)
    A = np.array([k[0] for k in keys])
    B = np.array([k[1] for k in keys])
    sst = ((y - y.mean()) ** 2).sum()
    if sst <= 0:
        return None

    def ss_main(arr):
        s = 0.0
        for lv in set(arr):
            m = arr == lv
            s += m.sum() * (y[m].mean() - y.mean()) ** 2
        return float(s)

    ssA, ssB = ss_main(A), ss_main(B)
    # AB 交互 = 单元均值的残差
    ssAB = 0.0
    for a in set(A):
        for b in set(B):
            m = (A == a) & (B == b)
            if m.sum() == 0:
                continue
            mu = y[m].mean()
            pred = y[A == a].mean() + y[B == b].mean() - y.mean()
            ssAB += m.sum() * (mu - pred) ** 2
    return dict(eta=dict(A=ssA / sst, B=ssB / sst, AB=ssAB / sst,
                         resid=max(0.0, 1 - (ssA + ssB + ssAB) / sst)),
                n_per_cell=n, ss_tot=float(sst))


def eta_one(vals, gs):
    vals = np.asarray(vals, float)
    gs = np.asarray(gs)
    mu = vals.mean()
    sst = ((vals - mu) ** 2).sum()
    if sst <= 0:
        return 0.0
    ssb = sum(len(vals[gs == g]) * (vals[gs == g].mean() - mu) ** 2
              for g in set(gs.tolist()))
    return float(ssb / sst)


def main():
    raw = json.load(open(os.path.join(RES, "stage4b_rawf0.json"), encoding="utf-8"))
    old = json.load(open(os.path.join(RES, "stage4_variance.json"), encoding="utf-8"))

    f0_rows = [r for r in raw["rows"] if r["fit"] == "F0" and not r.get("err")]
    a1_rows = [r for r in old["rows"] if r["fit"] == "A1" and not r.get("err")]
    rows = f0_rows + a1_rows

    for r in rows:
        r["logJ"] = (math.log10(r["J_ext"]) if np.isfinite(r["J_ext"]) and r["J_ext"] > 0
                     else float("nan"))

    print("=" * 80)
    print("Stage 4 合并判定 —— F0 = 文献原式（未归一化），A1 = 约束式")
    print("=" * 80)
    print("  F0 cell: %d run（%.1f min）   A1 cell: %d run（来自 stage4_variance）"
          % (len(f0_rows), raw["summary"]["elapsed_min"], len(a1_rows)))

    finite = [r for r in rows if np.isfinite(r["logJ"])]
    print("  外部评价有限：%d/%d" % (len(finite), len(rows)))

    e = eta_two_way(finite)
    # 秩变换
    allv = np.array([r["logJ"] for r in finite])
    order = allv.argsort().argsort() + 1
    for r, rk in zip(finite, order):
        r["rank2"] = float(rk)
    er = eta_two_way(finite, key="rank2")

    A, B, AB = e["eta"]["A"], e["eta"]["B"], e["eta"]["AB"]
    print("\n【一】三因素（两因素）方差分解，响应 log10(外部 IAE)")
    print("-" * 80)
    print("  A 算法      η² = %.4f" % A)
    print("  B 适应度    η² = %.4f" % B)
    print("  A×B 交互    η² = %.4f" % AB)
    print("  resid       η² = %.4f" % e["eta"]["resid"])
    print("  秩变换口径：A=%.4f  B=%.4f  AB=%.4f"
          % (er["eta"]["A"], er["eta"]["B"], er["eta"]["AB"]))

    print("\n【二】预注册判据")
    print("-" * 80)
    verdicts = []
    v = "PASS" if A > 0.10 else "FAIL"
    verdicts.append(("H-A", "η²(A) > 0.10", "%.4f" % A, v))
    v = "PASS" if B > A else "FAIL"
    verdicts.append(("H-B", "η²(B) > η²(A)", "%.4f vs %.4f" % (B, A), v))
    verdicts.append(("H-C", "η²(C) > 0.10", "—", "N/A（C 仅 1 水平）"))
    tot = A + B
    v = "PASS" if tot < 0.60 else "FAIL"
    verdicts.append(("H-D", "Ση² < 0.60", "%.4f" % tot, v))
    for h, cr, ob, vv in verdicts:
        print("  %-4s %-22s %-16s → %s" % (h, cr, ob, vv))

    print("\n【三】B 的方向")
    print("-" * 80)
    med = {f: float(np.median([r["logJ"] for r in finite if r["fit"] == f]))
           for f in ("F0", "A1")}
    print("  中位 log10(IAE)：F0=%.4f  A1=%.4f  → A1 好 %.1f×"
          % (med["F0"], med["A1"], 10 ** (med["F0"] - med["A1"])))
    for f in ("F0", "A1"):
        ok = sum(1 for r in rows if r["fit"] == f and r["feasible"])
        tot_ = sum(1 for r in rows if r["fit"] == f)
        print("  %s 可行率：%d/%d = %.0f%%" % (f, ok, tot_, 100 * ok / tot_))

    print("\n【四】排序与显著性")
    print("-" * 80)
    rk = {}
    for al in ALGS:
        rk[al] = {}
        for f in ("F0", "A1"):
            v_ = [r["rank2"] for r in finite if r["alg"] == al and r["fit"] == f]
            rk[al][f] = float(np.mean(v_)) if v_ else float("nan")
    print("    %-6s %10s %10s" % ("alg", "F0 cell", "A1 cell"))
    for al in ALGS:
        print("    %-6s %10.2f %10.2f" % (al, rk[al]["F0"], rk[al]["A1"]))
    print("  F0 最优 %s / 最差 %s；A1 最优 %s / 最差 %s"
          % (min(rk, key=lambda a: rk[a]["F0"]), max(rk, key=lambda a: rk[a]["F0"]),
             min(rk, key=lambda a: rk[a]["A1"]), max(rk, key=lambda a: rk[a]["A1"])))
    try:
        from scipy import stats as st
        for f in ("F0", "A1"):
            mat = [[r["logJ"] for r in finite if r["alg"] == al and r["fit"] == f]
                   for al in ALGS]
            if all(len(m) >= 3 for m in mat):
                chi, p = st.friedmanchisquare(*mat)
                print("  %s 内 Friedman: chi2=%.2f  p=%.4f" % (f, chi, p))
    except Exception as ex:
        print("  Friedman 跳过:", ex)

    print("\n【五】cell 内预算敏感性（有效口径）")
    print("-" * 80)
    print("    %8s %12s %12s" % ("budget", "A1 cell", "F0 cell"))
    bs = {}
    for k in (20, 50, 100, 200, 400):
        vals = {}
        for f in ("A1", "F0"):
            sub = [r for r in rows if r["fit"] == f and str(k) in r.get("marks", {})]
            vals[f] = (eta_one([r["marks"][str(k)] for r in sub],
                               [r["alg"] for r in sub]) if len(sub) >= 5 else float("nan"))
        bs[str(k)] = vals
        print("    %8d %12.4f %12.4f" % (k, vals["A1"], vals["F0"]))

    print("\n【六】归一化 F0 对照（stage4_variance 的 F0 cell，仅作敏感性）")
    print("-" * 80)
    nf0 = [r for r in old["rows"] if r["fit"] == "F0" and not r.get("err")]
    for r in nf0:
        r["logJ"] = (math.log10(r["J_ext"]) if np.isfinite(r["J_ext"]) and r["J_ext"] > 0
                     else float("nan"))
    nf0 = [r for r in nf0 if np.isfinite(r["logJ"])]
    print("  归一化 F0 中位 log10(IAE) = %.4f（原式 %.4f）"
          % (float(np.median([r["logJ"] for r in nf0])), med["F0"]))
    mixed = nf0 + a1_rows
    for r in mixed:
        r["logJ"] = (math.log10(r["J_ext"]) if np.isfinite(r["J_ext"]) and r["J_ext"] > 0
                     else float("nan"))
    em = eta_two_way([r for r in mixed if np.isfinite(r["logJ"])])
    print("  归一化 F0 vs A1：η²(A)=%.4f  η²(B)=%.4f  （原式 η²(A)=%.4f  η²(B)=%.4f）"
          % (em["eta"]["A"], em["eta"]["B"], A, B))

    out = dict(eta_main=dict(A=A, B=B, AB=AB, resid=e["eta"]["resid"]),
               eta_rank=er["eta"], verdicts=[dict(id=h, crit=c, obs=o, verdict=v)
                                             for h, c, o, v in verdicts],
               median_logJ=med, ranks=rk, budget_within_cell=bs,
               eta_normF0_vs_A1=em["eta"],
               n_f0=len(f0_rows), n_a1=len(a1_rows))
    with open(os.path.join(RES, "stage4_merged.json"), "w", encoding="utf-8") as f:
        json.dump(out, f, ensure_ascii=False, indent=2)
    print("\n已写入 results/stage4_merged.json")


if __name__ == "__main__":
    main()
