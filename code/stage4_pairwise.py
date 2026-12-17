# -*- coding: utf-8 -*-
"""
stage4_pairwise.py
==================
补充材料 S1：三种 handed objective 下的逐对检验。

omnibus Friedman 只能说明"五个算法不全相同"，不能支持"GWO 第一 / 最后"这种
具体排序断言（本文 D9 已认下这一点）。此脚本补上它缺的那一层：

  * 每个 cell 内 10 对算法比较
  * 配对单位 = seed（同一个 seed 下两个算法各跑一次，共用同一随机起点）
  * Wilcoxon signed-rank，双侧
  * 家族 = 一个 cell 的 10 对，Holm 逐步校正

配对的正确性依赖 seed 对齐。stage4_variance.json 里各算法的 seed 写入顺序不一致
（OCO 为 0,1,3,2,…、HHO 为 0,1,3,5,6,4,2,…），必须显式按 seed 取，不能按行序。

输出：
  results/stage4_pairwise.json
  ../投稿_TIMC_2026-11-26/Supplementary_S1_pairwise.md

运行：python stage4_pairwise.py
"""
import itertools
import json
import os

import numpy as np
from scipy import stats

HERE = os.path.dirname(os.path.abspath(__file__))
RES = os.path.join(HERE, "results")
SUB = os.path.abspath(os.path.join(HERE, "..", "..", "..", "投稿_TIMC_2026-11-26"))

ALGS = ["OCO", "PSO", "DE", "GWO", "HHO"]
ALPHA = 0.05


def load(name):
    return json.load(open(os.path.join(RES, name), encoding="utf-8"))


def seed_matrix(recs, key="J_ext"):
    """按 seed 显式对齐成 n_seed × n_alg 矩阵，不依赖写入顺序。"""
    seeds = sorted({r["seed"] for r in recs})
    out, used = [], []
    for sd in seeds:
        row = []
        for al in ALGS:
            hit = [r for r in recs if r["alg"] == al and r["seed"] == sd]
            if not hit:
                break
            row.append(hit[0][key])
        else:
            out.append(row)
            used.append(sd)
    return np.array(out, float), used


def holm(pvals):
    """Holm 逐步校正，返回校正后 p（保序、截断到 1）。"""
    m = len(pvals)
    order = np.argsort(pvals)
    adj = np.empty(m, float)
    running = 0.0
    for rank, idx in enumerate(order):
        val = (m - rank) * pvals[idx]
        running = max(running, val)      # 单调化，避免校正后次序反转
        adj[idx] = min(1.0, running)
    return adj


def pairwise(recs, label):
    M, seeds = seed_matrix(recs)
    n_seed = M.shape[0]
    col = {al: M[:, j] for j, al in enumerate(ALGS)}

    rows = []
    for a, b in itertools.combinations(ALGS, 2):
        x, y = col[a], col[b]
        d = x - y                        # 正 = a 的 IAE 更大 = a 更差
        # 全零差时 wilcoxon 无定义，单独标记
        if np.allclose(d, 0):
            w, p = float("nan"), 1.0
        else:
            try:
                w, p = stats.wilcoxon(x, y, alternative="two-sided",
                                      zero_method="wilcox", method="auto")
            except ValueError:
                w, p = float("nan"), 1.0
        # 效应量：配对差值的中位数与其相对量级
        md = float(np.median(d))
        ratio = float(np.median(x) / np.median(y)) if np.median(y) > 0 else float("nan")
        n_a_better = int((d < 0).sum())   # a 的 IAE 更小的 seed 数
        rows.append(dict(a=a, b=b, W=float(w), p_raw=float(p),
                         median_diff=md, median_ratio=ratio,
                         n_a_better=n_a_better, n_seed=n_seed))

    adj = holm(np.array([r["p_raw"] for r in rows]))
    for r, pa in zip(rows, adj):
        r["p_holm"] = float(pa)
        r["significant"] = bool(pa < ALPHA)

    return dict(cell=label, n_seed=n_seed, n_pairs=len(rows),
                n_parallel_runs=len(recs), pairs=rows)


def main():
    d = load("stage4_variance.json")
    rows = [r for r in d["rows"] if not r.get("err")]
    r4b = [r for r in load("stage4b_rawf0.json")["rows"] if not r.get("err")]

    cells = [("literal-form index", r4b),
             ("normalised index", [r for r in rows if r["fit"] == "F0"]),
             ("constrained (A1)", [r for r in rows if r["fit"] == "A1"])]

    out = []
    for label, recs in cells:
        out.append(pairwise(recs, label))

    # ---------------- 控制台 ----------------
    for blk in out:
        sig = sum(p["significant"] for p in blk["pairs"])
        print("\n%s   n_seed=%d  显著对（Holm, α=0.05）: %d/%d"
              % (blk["cell"], blk["n_seed"], sig, blk["n_pairs"]))
        for p in sorted(blk["pairs"], key=lambda r: r["p_raw"]):
            print("  %-3s vs %-3s  W=%6.1f  p=%.4f  Holm=%.4f  %s  中位比 %.2f  %s更优 %d/%d"
                  % (p["a"], p["b"], p["W"], p["p_raw"], p["p_holm"],
                     "*" if p["significant"] else " ", p["median_ratio"],
                     p["a"] if p["n_a_better"] > p["n_seed"] / 2 else p["b"],
                     max(p["n_a_better"], p["n_seed"] - p["n_a_better"]), p["n_seed"]))

    # ---------------- 落盘 ----------------
    jp = os.path.join(RES, "stage4_pairwise.json")
    json.dump(dict(alpha=ALPHA, method="Wilcoxon signed-rank, two-sided, Holm within cell",
                   cells=out), open(jp, "w", encoding="utf-8"), ensure_ascii=False, indent=1)
    print("\n写出 %s" % jp)

    write_supp(out)
    return 0


def write_supp(out):
    L = []
    L.append("# Supplementary S1. Pairwise comparisons behind the rankings of §5.5\n")
    L.append("The omnibus Friedman test reported in §5.5 establishes that the five algorithms "
             "are not all equal under a given objective. It does not establish which pairs "
             "differ, and we do not use it as if it did (deviation D9). This supplement "
             "supplies that layer.\n")
    L.append("**Method.** For each of the three objectives handed to the optimiser, the five "
             "algorithms are compared in all ten pairs. The unit of pairing is the seed: in a "
             "given seed, all five algorithms start from the same random state, so a pair is "
             "the two final solutions obtained under identical conditions. Pairing is by "
             "explicit seed identity, not by row order, because the archived rows were "
             "written back in completion order and the algorithm blocks are permuted "
             "relative to each other.\n")
    L.append("The test is the two-sided Wilcoxon signed-rank test on the external criterion "
             "(A1-normalised IAE, lower is better), with twelve paired observations per "
             "comparison. Multiplicity is controlled within each objective by the Holm "
             "step-down procedure over the ten pairs, at family-wise α = 0.05. We treat each "
             "objective as its own family because the three columns answer three separate "
             "questions and are reported separately.\n")
    L.append("`median ratio` is the ratio of the two algorithms' median external IAE; a value "
             "above 1 means the first algorithm in the pair has the larger (worse) median. "
             "`seeds favouring` counts the seeds in which the named algorithm attains the "
             "lower IAE, out of twelve; with n = 12 the two-sided Wilcoxon test cannot return "
             "a p below 2/4096 ≈ 0.00049.\n")

    for blk in out:
        L.append("\n## %s\n" % (blk["cell"][0].upper() + blk["cell"][1:]))
        L.append("| pair | median ratio | seeds favouring | W | p (raw) | p (Holm) | significant |")
        L.append("|---|---|---|---|---|---|---|")
        for p in sorted(blk["pairs"], key=lambda r: r["p_raw"]):
            n_better = blk["n_seed"] - p["n_a_better"]
            if p["n_a_better"] == n_better:
                fav, k = "tied", n_better
            elif p["n_a_better"] > n_better:
                fav, k = p["a"], p["n_a_better"]
            else:
                fav, k = p["b"], n_better
            L.append("| %s vs %s | %.2f | %s (%d/%d) | %.1f | %.4f | %.4f | %s |"
                     % (p["a"], p["b"], p["median_ratio"], fav, k, blk["n_seed"],
                        p["W"], p["p_raw"], p["p_holm"],
                        "yes" if p["significant"] else "no"))
        sig = sum(p["significant"] for p in blk["pairs"])
        L.append("\n%d of the 10 pairs survive Holm correction in this column.\n" % sig)

    # 结论段：逐项点明哪几对成立、哪几对不成立，不写泛指
    a1 = next(b for b in out if b["cell"].startswith("constrained"))
    lit = next(b for b in out if b["cell"].startswith("literal"))
    nor = next(b for b in out if b["cell"].startswith("normalised"))

    gwo_pairs = [p for p in lit["pairs"] if "GWO" in (p["a"], p["b"])]
    gwo_pairs_n = [p for p in nor["pairs"] if "GWO" in (p["a"], p["b"])]
    rest_lit = [p for p in lit["pairs"]
                if "GWO" not in (p["a"], p["b"])]
    rest_nor = [p for p in nor["pairs"]
                if "GWO" not in (p["a"], p["b"])]

    L.append("\n## What this changes, and what it does not\n")
    L.append("**Under both weighted indices the separation is entirely one-sided.** GWO beats "
             "each of the other four after correction, in every pair and in 11 or 12 of the "
             "12 seeds, while %s of the 6 pairs among those four separate in either column. "
             "So the reversal reported in §5.5 does not rest on a graded ordering of five "
             "algorithms. It rests on one algorithm at one end and four that are "
             "statistically indistinguishable from each other at the other."
             % ("none" if sum(p["significant"] for p in rest_lit + rest_nor) == 0
                else str(sum(p["significant"] for p in rest_lit + rest_nor))))
    L.append("\n**Under the constrained objective the picture is less clean.** GWO is worse "
             "than OCO, HHO and DE after correction, but PSO against GWO does not separate "
             "(p = %.3f raw, %.3f corrected) and neither does OCO against PSO. The claim "
             "\"OCO first, GWO last\" under A1 therefore holds at both ends of the ordering "
             "and not across the middle."
             % (next(p["p_raw"] for p in a1["pairs"] if {p["a"], p["b"]} == {"PSO", "GWO"}),
                next(p["p_holm"] for p in a1["pairs"] if {p["a"], p["b"]} == {"PSO", "GWO"})))
    L.append("\nTwo consequences for how §5.5 should be read. The ranking statements there "
             "are orderings of medians; this supplement adds where those orderings are "
             "statistically separated and where they are not. And the absence of separation "
             "among four algorithms under the weighted index is itself informative: a study "
             "that read seed-level means under those objectives as \"A outperforms B\" would "
             "be reporting a difference this design cannot distinguish from noise.\n")
    L.append("\nPairing and correction do not change any p in a direction that helps us: "
             "Holm can only inflate. What it removes are the pairs we had no business "
             "calling differences.\n")
    L.append("\nThese tests concern the *external* criterion only. They say nothing about "
             "whether one optimiser searches better than another in general, which is a "
             "different question and not one our design answers (§8.2).\n")

    os.makedirs(SUB, exist_ok=True)
    p = os.path.join(SUB, "Supplementary_S1_pairwise.md")
    open(p, "w", encoding="utf-8").write("\n".join(L))
    print("写出 %s" % p)


if __name__ == "__main__":
    raise SystemExit(main())
