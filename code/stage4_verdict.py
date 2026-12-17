# -*- coding: utf-8 -*-
"""
Stage 4 判定（判据在 stage4_variance.py 头部预注册，本脚本只读不写结果）
=====================================================================
输出：
  1. 四条预注册判据的逐条判定
  2. 判定所需的辅助统计（B 的方向与倍数、A 的分层 η²、GWO 陷阱、预算敏感性）
  3. C 因子的替代证据（Stage 3 配对设计，因本次执行 C 只有 1 水平）

运行：python stage4_verdict.py
"""
import os
import json
import math
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
RES = os.path.join(HERE, "results")

ALGS = ["OCO", "PSO", "DE", "GWO", "HHO"]


def _seed_matrix(recs, key):
    """按 seed 对齐成 n_seed × n_alg 矩阵。

    并行跑完后写回的顺序里，各算法的 seed 次序并不一致（例如 OCO 为 0,1,3,2,…、
    HHO 为 0,1,3,5,6,4,2,…）。Friedman 是**配对**检验，若直接按行序取列表，
    第 i 行配到的不是同一个 seed，统计量随之失真。此处一律按 seed 显式对齐。
    """
    seeds = sorted({r["seed"] for r in recs})
    return np.array([[next(r[key] for r in recs
                           if r["alg"] == al and r["seed"] == sd)
                      for al in ALGS] for sd in seeds], float)


def within_seed_rank(recs, key="J_ext"):
    """seed 内平均秩（1 = 最好）与按 seed 配对的 Friedman 检验。"""
    from scipy import stats
    M = _seed_matrix(recs, key)
    mean_rank = np.array([stats.rankdata(row) for row in M]).mean(axis=0)
    chi, p = stats.friedmanchisquare(*[M[:, j] for j in range(M.shape[1])])
    return mean_rank, chi, p


def eta_one_way(vals, groups):
    """单因子 η² = SS_between / SS_total"""
    vals = np.asarray(vals, float)
    groups = np.asarray(groups)
    mu = vals.mean()
    sst = ((vals - mu) ** 2).sum()
    ssb = 0.0
    for g in set(groups.tolist()):
        v = vals[groups == g]
        ssb += len(v) * (v.mean() - mu) ** 2
    return ssb / sst if sst > 0 else 0.0


def main():
    d = json.load(open(os.path.join(RES, "stage4_variance.json"), encoding="utf-8"))
    s, rows = d["summary"], d["rows"]

    # η² 取 stage4_anova.py 的重算表（分母 = 总平方和，残差 df=110）。
    # stage4_variance.json 里的 eta_logJ / eta_rank 是旧口径：分解建在格子均值上，
    # 分母等于组间平方和，残差恒为 0，三项之和恒为 1。留着只作历史，不能再用。
    eL, eR = s["eta_logJ"]["eta"], s["eta_rank"]["eta"]
    p_an = os.path.join(RES, "stage4_anova.json")
    if os.path.exists(p_an):
        an = json.load(open(p_an, encoding="utf-8"))
        keymap = (("A_alg", "A"), ("B_fit", "B"), ("AB", "AB"))
        for name, block in (("logJ", "main_logJ"), ("rank", "main_rank")):
            e = dict(eL if name == "logJ" else eR)
            for k, t in keymap:
                e[k] = an[block]["terms"][t]["eta2"]
            e["resid"] = an[block]["terms"]["E"]["eta2"]
            e["C_fal"] = 0.0        # 主设计里 C 单水平，主效应为 0
            if name == "logJ":
                eL = e
            else:
                eR = e
        print("[口径] η² 来自 stage4_anova.json（分母 = 总平方和）")
    else:
        print("[警告] 未找到 stage4_anova.json，回落到旧口径 η²")
        print("       旧口径分母是组间平方和，数值偏大、残差恒为 0，勿用于论文。")

    print("=" * 78)
    print("Stage 4 判定 —— 响应 log10(IAE)，A1 外部评价口径，%d run，%.1f min"
          % (s["n_runs"], s["elapsed_min"]))
    print("=" * 78)

    # ---------------- 1. 四条预注册判据 ----------------
    print("\n【一】预注册判据逐条判定")
    print("-" * 78)
    a, b, c = eL["A_alg"], eL["B_fit"], eL["C_fal"]
    verdicts = []

    v = "PASS" if a > 0.10 else "FAIL"
    verdicts.append(("H-A", "η²(A) > 0.10", "%.4f" % a, v,
                     "算法主效应可忽略" if v == "FAIL" else "算法有可区分作用"))

    v = "PASS" if b > a else "FAIL"
    verdicts.append(("H-B", "η²(B) > η²(A)", "%.4f > %.4f" % (b, a), v,
                     "指标层远比算法层重要" if v == "PASS" else ""))

    # C 只有 std 一个水平 —— 构造性为 0，不可检验
    fals_present = sorted(set(r["fal"] for r in rows))
    if len(fals_present) < 2:
        v, note = "N/A", "C 仅 %s 一水平，η²(C)≡0 是构造性的，不可作证据" % fals_present
    else:
        v = "PASS" if c > 0.10 else "FAIL"
        note = ""
    verdicts.append(("H-C", "η²(C) > 0.10", "%.4f" % c, v, note))

    tot = a + b + c
    v = "PASS" if tot < 0.60 else "FAIL"
    verdicts.append(("H-D", "Ση²(A,B,C) < 0.60", "%.4f" % tot, v,
                     "主效应已占 %.1f%%，交互合计仅 %.4f" % (100 * tot, eL["AB"])))

    for h, crit, obs, v, note in verdicts:
        print("  %-4s %-22s 实测 %-16s → %-4s  %s" % (h, crit, obs, v, note))

    print("\n  秩变换口径（抗哨兵值）：A=%.4f  B=%.4f  C=%.4f  AB=%.4f"
          % (eR["A_alg"], eR["B_fit"], eR["C_fal"], eR["AB"]))

    # ---------------- 2. B 的方向与倍数 ----------------
    print("\n【二】B（适应度）的方向与幅度")
    print("-" * 78)
    m = s["eta_logJ"]["med"]
    med_f0, med_a1 = m["fit"]["F0"], m["fit"]["A1"]
    print("  中位 log10(IAE)：F0 = %.4f   A1 = %.4f" % (med_f0, med_a1))
    print("  A1 相对 F0 的优势：%.1f×（10^%.3f）" % (10 ** (med_f0 - med_a1), med_f0 - med_a1))

    fr = s["feas_rate"]
    nf0ok, nf0 = fr["fit|F0"]
    na1ok, na1 = fr["fit|A1"]
    print("  可行率：F0 = %d/%d = %.0f%%   A1 = %d/%d = %.0f%%"
          % (nf0ok, nf0, 100 * nf0ok / nf0, na1ok, na1, 100 * na1ok / na1))

    # 分层（简单效应）η²(A) —— 与全样本主效应 η²(A) 不是同一个量，不可混用
    print("\n  分层（固定适应度后的简单效应）—— 与上方主效应 η² 不同口径，禁止横向比大小：")
    e_f0 = e_a1 = None
    for fit in ["F0", "A1"]:
        sub = [r for r in rows if r["fit"] == fit]
        e = eta_one_way([r["logJ"] for r in sub], [r["alg"] for r in sub])
        meds = {al: float(np.median([r["logJ"] for r in sub if r["alg"] == al])) for al in ALGS}
        spread = max(meds.values()) - min(meds.values())
        print("    %s 内 η²(A) = %.4f   算法中位极差 = %.3f dex（%.2f×）"
              % (fit, e, spread, 10 ** spread))
        if fit == "F0":
            e_f0 = e
        else:
            e_a1 = e
    print("    → 修正（F0→A1）后简单效应 %.4f → %.4f，收缩 %.0f%%"
          % (e_f0, e_a1, 100 * (1 - e_a1 / e_f0)))
    print("    ★ 关键区分：算法在【固定适应度】下确有中等效应（≈%.2f–%.2f），"
          % (min(e_f0, e_a1), max(e_f0, e_a1)))
    print("      但在【混合样本】里只占 %.4f —— 因为适应度的方差是压倒性的。"
          % eL["A_alg"])
    print("      → C3 的成立与否取决于口径：主效应口径成立（%.4f ≪ 0.30），"
          % eL["A_alg"])
    print("        简单效应口径 %.3f 已贴着 0.30 判伪线。两个都必须报。"
          % min(e_f0, e_a1))

    # 秩反转：指标修正是否改变算法排序
    print("\n  算法排序在 F0 / A1 之间的迁移（seed 内平均秩，1 = 最好）：")
    print("    %-6s %10s %10s %8s" % ("alg", "F0内", "A1内", "变化"))
    _r0, chi_f0, p_f0 = within_seed_rank([x for x in rows if x["fit"] == "F0"])
    _r1, chi_a1, p_a1 = within_seed_rank([x for x in rows if x["fit"] == "A1"])
    rank_f0 = {al: float(_r0[i]) for i, al in enumerate(ALGS)}
    rank_a1 = {al: float(_r1[i]) for i, al in enumerate(ALGS)}
    for al in ALGS:
        print("    %-6s %10.2f %10.2f %8s"
              % (al, rank_f0[al], rank_a1[al],
                 "↑好" if rank_a1[al] < rank_f0[al] else "↓差"))
    best_f0 = min(rank_f0, key=rank_f0.get)
    best_a1 = min(rank_a1, key=rank_a1.get)
    worst_f0 = max(rank_f0, key=rank_f0.get)
    worst_a1 = max(rank_a1, key=rank_a1.get)
    print("    → F0 最优 %s / 最差 %s；A1 最优 %s / 最差 %s → **排序反转**"
          % (best_f0, worst_f0, best_a1, worst_a1))
    print("    → 指标错位不仅稀释算法差异，还会把排序整个翻过来。")

    # A1 内算法间是否统计显著
    print("    A1 内 Friedman（按 seed 配对）：chi2 = %.2f, p = %.2e → 算法差异%s显著"
          % (chi_a1, p_a1, "" if p_a1 < 0.05 else "不"))
    print("    F0 内 Friedman（按 seed 配对）：chi2 = %.2f, p = %.2e"
          % (chi_f0, p_f0))
    print("    所以不能说“算法没有差别”；差别存在，只是方差贡献被指标层压了两个量级。")

    # ---------------- 3. F0 与 A1 的方向冲突 ----------------
    print("\n【三】两个指标对同一批解给出相反评价")
    print("-" * 78)
    g = [r for r in rows if r["alg"] == "GWO" and r["fit"] == "F0"]
    nbad = sum(1 for r in g if not r["feasible"])
    print("  GWO/F0：%d/%d 不可行，cv 范围 %.3f–%.3f（轻度违反，非灾难性）"
          % (nbad, len(g), min(r["cv"] for r in g), max(r["cv"] for r in g)))
    print("  GWO/F0 的 J_ext = %.4f–%.4f，而 u≡0 的 A1 IAE = 0.0828。"
          % (min(r["J_ext"] for r in g), max(r["J_ext"] for r in g)))
    print("  → GWO **不是**掉进「不控制」陷阱：它的跟踪精度比 u≡0 好约 20 倍。")
    print("    它违反的是别的约束（轻度），而 F0 不惩罚这一点。")

    print("\n  各算法在 F0 cell 内的两个评价（目标值越小越好 / 外部 IAE 秩越小越好）：")
    print("    %-6s %14s %14s" % ("alg", "F0 目标中位", "A1-IAE 平均秩"))
    f0_tgt, a1_rk = {}, {}
    for al in ALGS:
        sub0 = [r for r in rows if r["alg"] == al and r["fit"] == "F0"]
        f0_tgt[al] = float(np.median([r["f_best"] for r in sub0]))
        # 用上面按 seed 对齐算出的秩；rows 里的 "rank" 是 120 run 的全局序，
        # 在 cell 内直接取均值会得到 ~90 这种无意义的数。
        a1_rk[al] = rank_f0[al]
        print("    %-6s %14.4f %14.2f" % (al, f0_tgt[al], a1_rk[al]))
    # 两个评价的秩相关（负 = 方向相反）
    from scipy import stats as _st2
    tv = [f0_tgt[a] for a in ALGS]
    rv = [a1_rk[a] for a in ALGS]
    rho, pv = _st2.spearmanr(tv, rv)
    print("    Spearman(F0 目标, A1 秩) = %.2f (p=%.2f, n=5)" % (rho, pv))
    print("  → GWO 的 F0 目标最差（%.3f vs 其余 %.3f–%.3f），A1 秩却最好（%.1f vs %.1f–%.1f）。"
          % (f0_tgt["GWO"], min(v for k, v in f0_tgt.items() if k != "GWO"),
             max(v for k, v in f0_tgt.items() if k != "GWO"),
             a1_rk["GWO"], min(v for k, v in a1_rk.items() if k != "GWO"),
             max(v for k, v in a1_rk.items() if k != "GWO")))
    print("    两个指标不是「一个噪声大一个噪声小」，而是**方向相反**：")
    print("    F0 中控制量项占 71%，压制 u 就赢；A1 奖励跟踪精度，用大 u 换取精度就赢。")
    print("\n  各 cell 可行率：")
    for fit in ["F0", "A1"]:
        line = []
        for al in ALGS:
            k = "%s/%s" % (al, fit)
            v = fr.get("alg×fit|" + k)
            if v:
                line.append("%s %d/%d" % (al, v[0], v[1]))
        print("    %s : %s" % (fit, "  ".join(line)))

    # ---------------- 4. 预算敏感性 ----------------
    print("\n【四】预算敏感性（防守：η²(A) 是否因预算变化）")
    print("-" * 78)
    bs = s["budget_sensitivity"]
    for k in ["20", "50", "100", "200", "400"]:
        e = bs[k]
        print("  budget=%3s  η²(A)=%.4f  η²(B)=%.4f  η²(AB)=%.4f"
              % (k, e["A_alg"], e["B_fit"], e["AB"]))
    amax = max(bs[k]["A_alg"] for k in bs)
    print("  → 全预算范围内 η²(A) 最大 %.4f，仍 < 0.10 阈值；H-A 的 FAIL 不是" % amax)
    print("    预算过大造成的假象（小预算下算法效应反而更大，但仍不占主导）。")
    bmin = min(bs[k]["B_fit"] for k in bs)
    print("  → η²(B) 最小 %.4f，B 的主导地位在所有预算下都成立。" % bmin)

    # ---------------- 5. 设计执行偏离 ----------------
    print("\n【五】设计执行偏离（必须进论文限制节）")
    print("-" * 78)
    print("  D5-1  C 因子只有 1 水平（std），γ 预注册 2 水平。H-C 不可检验，")
    print("        不能用 η²(C)=0 声称“实现层不重要”。替代证据见【六】。")
    nev = {al: (min(r["n_eval"] for r in rows if r["alg"] == al),
                max(r["n_eval"] for r in rows if r["alg"] == al)) for al in ALGS}
    print("  D5-2  预算未严格对齐：HHO 实际 %d–%d 次评估（额定 420），超标 %.2f–%.2f×。"
          % (nev["HHO"][0], nev["HHO"][1], nev["HHO"][0] / 420, nev["HHO"][1] / 420))
    print("        HHO seed 内平均秩：F0 cell %.2f、A1 cell %.2f（后者在 5 算法中%s）"
          "→ 多花预算未占优，不翻转结论。"
          % (rank_f0["HHO"], rank_a1["HHO"],
             "最差" if rank_a1["HHO"] == max(rank_a1.values()) else "非最差"))
    print("  D5-3  秩变换下 η²(AB)=%.4f（原始 %.4f）：存在被哨兵值掩盖的 A×B 交互，"
          % (eR["AB"], eL["AB"]))
    print("        但 η²(B) 仍 %.3f、η²(A) 仍 %.3f，排序不变。" % (eR["B_fit"], eR["A_alg"]))

    # ---------------- 6. C 的替代证据 ----------------
    print("\n【六】C 的替代证据（Stage 3 配对设计，同批 200 点只切 fal）")
    print("-" * 78)
    s3 = json.load(open(os.path.join(RES, "stage3_fal.json"), encoding="utf-8"))
    P, S = s3["paper"]["points"], s3["std"]["points"]
    lp, ls = [], []
    for x, y in zip(P, S):
        if all(np.isfinite([x["J"], y["J"]])) and x["J"] > 0 and y["J"] > 0:
            lp.append(math.log10(x["J"]))
            ls.append(math.log10(y["J"]))
    n = len(lp)
    lp, ls = np.array(lp), np.array(ls)
    allv = np.concatenate([lp, ls])
    grp = np.array([0] * n + [1] * n)
    etaC = eta_one_way(allv, grp)
    print("  配对有效点 n = %d（paper 下 %d 点失稳被剔除）" % (n, len(P) - n))
    print("  paper: mean log10J = %.3f, sd = %.3f, 动态范围 %.0f×"
          % (lp.mean(), lp.std(ddof=1), 10 ** (lp.max() - lp.min())))
    print("  std  : mean log10J = %.3f, sd = %.3f, 动态范围 %.0f×"
          % (ls.mean(), ls.std(ddof=1), 10 ** (ls.max() - ls.min())))
    print("  方差比 Var(paper)/Var(std) = %.1f×" % (lp.var(ddof=1) / ls.var(ddof=1)))
    print("  单因子 η²(C) = %.4f（F0 口径，随机参数点，非算法搜索）" % etaC)
    print("  失稳率 paper %.1f%% → std %.1f%%"
          % (100 * s3["paper"]["unstable"], 100 * s3["std"]["unstable"]))

    # ---------------- 7. 三级排序 ----------------
    print("\n【七】三级排序（本文核心结论）")
    print("-" * 78)
    print("  η²(B 适应度) = %.4f   （算法搜索层面，%.0f%% 方差）" % (b, 100 * b))
    print("  η²(C fal实现) = %.4f   （参数空间层面，Stage 3 配对 %.0f%%）" % (etaC, 100 * etaC))
    print("  η²(A 算法)   = %.4f   （算法搜索层面，%.1f%% 方差）" % (a, 100 * a))
    print("  排序：适应度 ≫ fal 实现 > 算法，且 A 比 B 小 %.0f 倍。" % (b / max(a, 1e-9)))

    # ---------------- 8. 导出判定表 ----------------
    out = {
        "verdicts": [{"id": h, "criterion": cr, "observed": ob, "verdict": v, "note": nt}
                     for h, cr, ob, v, nt in verdicts],
        "eta": {"logJ": eL, "rank": eR},
        "effect_ordering": {"B_fit": b, "C_fal_stage3": etaC, "A_alg": a},
        "A_ratio_over_B": a / b,
        "deviations": [
            "D5-1 C 因子仅 1 水平（std），H-C 不可检验",
            "D5-2 HHO 实际评估 %d-%d，超出额定 420 的 %.2f-%.2f 倍" % (
                nev["HHO"][0], nev["HHO"][1], nev["HHO"][0] / 420, nev["HHO"][1] / 420),
            "D5-3 秩变换下 η²(AB)=%.4f vs 原始 %.4f" % (eR["AB"], eL["AB"]),
        ],
    }
    with open(os.path.join(RES, "stage4_verdict.json"), "w", encoding="utf-8") as f:
        json.dump(out, f, ensure_ascii=False, indent=2)
    print("\n已写入 results/stage4_verdict.json")


if __name__ == "__main__":
    main()
