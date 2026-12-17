# -*- coding: utf-8 -*-
"""在中立（留出）准则上重做效应量分解。

输入  results/stage4_neutral.json   2026-12-02 的重跑（同设计、同种子，另存 theta）
      results/stage4_variance.json  原归档，仅用于复现性核对
输出  results/stage4_neutral_anova.json

三件事：
  1. **复现性闸门**：新跑的 J_ext 必须与归档逐 run 相同。不同就停，说明代码或环境变了，
     后续数一个都不能用。
  2. 对 N0 / N+ / N- 三个留出变体各做一次 A×B 方差分解。响应取 log10(归一化 IAE)，
     只在有限值上做分解；发散按缺失处理并单独报计数（不塞进 log 里当离群值）。
  3. 秩变换版作为稳健性，全部 120 个 run 参与，发散者并列最差。

分解用 OLS 的 drop-one（Type III）平方和，平衡设计与经典公式一致，删格后仍然成立。
"""
import json
import os

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
RES = os.path.join(HERE, "results")

VARIANTS = ("N0", "N+", "N-")


def _dummies(vals, levels):
    """和为零（sum-to-zero）对比编码，返回 k-1 列。

    必须用这种编码，不能用「指示矩阵去掉第一列」：后者的交互列会混进主效应方向，
    删项法（Type III）算出来的就不是该因素的平方和。用和为零编码时，列在平衡设计下
    与截距和彼此正交，删项法与经典公式一致。这一条已经被归档数据核对过：
    A=0.001339、B=0.977217、AB=0.007865。
    """
    k = len(levels)
    if k < 2:
        return np.zeros((len(vals), 0))
    base = np.array([[1.0 if v == lv else 0.0 for v in vals] for lv in levels])
    return (base[:-1] - base[-1]).T


def rss(X, y):
    beta, *_ = np.linalg.lstsq(X, y, rcond=None)
    r = y - X @ beta
    return float(r @ r)


def anova2(algs, fits, y):
    """A×B 双因素 Type III 分解。返回 ss/df/eta2/F/p。"""
    from scipy import stats
    algs, fits = np.asarray(algs), np.asarray(fits)
    la, lb = sorted(set(algs.tolist())), sorted(set(fits.tolist()))
    Xa = _dummies(algs, la)
    Xb = _dummies(fits, lb)
    Xab = np.column_stack([Xa[:, [i]] * Xb[:, [j]]
                           for i in range(Xa.shape[1]) for j in range(Xb.shape[1])])
    one = np.ones((len(y), 1))
    Xf = np.hstack([one, Xa, Xb, Xab])

    sst = float(((y - y.mean()) ** 2).sum())
    ss = dict(
        A=rss(np.hstack([one, Xb, Xab]), y) - rss(Xf, y),
        B=rss(np.hstack([one, Xa, Xab]), y) - rss(Xf, y),
        AB=rss(np.hstack([one, Xa, Xb]), y) - rss(Xf, y),
    )
    ss["E"] = rss(Xf, y)
    df = dict(A=Xa.shape[1], B=Xb.shape[1], AB=Xab.shape[1],
              E=len(y) - Xf.shape[1])
    mse = ss["E"] / df["E"]
    out = {}
    for t in ("A", "B", "AB"):
        F = (ss[t] / df[t]) / mse if mse > 0 else float("nan")
        p = float(stats.f.sf(F, df[t], df["E"])) if mse > 0 else float("nan")
        out[t] = dict(ss=ss[t], df=df[t], eta2=ss[t] / sst, F=float(F), p=p)
    out["E"] = dict(ss=ss["E"], df=df["E"], eta2=ss["E"] / sst)
    out["total"] = dict(ss=sst, df=len(y) - 1)
    out["closure"] = (ss["A"] + ss["B"] + ss["AB"] + ss["E"]) / sst - 1.0
    return out


def load(path):
    with open(path, encoding="utf-8") as fh:
        return json.load(fh)


def within_seed_ranks(rows, key):
    """按 seed 配对的平均秩（1 = 最好），与图 4(c) / 判定记录同口径。"""
    algs = sorted({r["alg"] for r in rows})
    seeds = sorted({r["seed"] for r in rows})
    acc = {a: [] for a in algs}
    for s in seeds:
        sub = [r for r in rows if r["seed"] == s and not r[key].get("diverged")]
        if len(sub) < len(algs):
            continue
        order = sorted(sub, key=lambda r: r[key]["j"])
        for i, r in enumerate(order):
            acc[r["alg"]].append(i + 1)
    return {a: (float(np.mean(v)) if v else float("nan")) for a, v in acc.items()}, acc


def friedman(acc):
    """Friedman 检验：无并列时用经典式。"""
    from scipy import stats
    blocks = [v for v in zip(*[acc[a] for a in acc if acc[a]]) if len(v) == len(acc)]
    if not blocks:
        return float("nan"), float("nan")
    k = len(blocks[0])
    n = len(blocks)
    ranks = np.array([stats.rankdata(b) for b in blocks])
    chi2 = 12.0 / (n * k * (k + 1)) * float((ranks.sum(axis=0) ** 2).sum()) - 3 * n * (k + 1)
    return float(chi2), float(stats.chi2.sf(chi2, k - 1))


def main():
    new = load(os.path.join(RES, "stage4_neutral.json"))
    old = load(os.path.join(RES, "stage4_variance.json"))
    rows = [r for r in new["rows"] if not r.get("err")]

    # ---------- 1. 复现性闸门 ----------
    ref = {(r["alg"], r["fit"], r["seed"]): r["J_ext"]
           for r in old["rows"] if not r.get("err")}
    worst = 0.0
    miss = 0
    for r in rows:
        k = (r["alg"], r["fit"], r["seed"])
        if k not in ref:
            miss += 1
            continue
        worst = max(worst, abs(r["J_ext"] - ref[k]))
    print("复现性核对：%d 个 run 对位，%d 个找不到，J_ext 最大绝对差 %.3e"
          % (len(rows) - miss, miss, worst))
    if miss or worst > 1e-12:
        print("  ✗ 未复现。停止：后续分解不可用。")
        return 1
    print("  ✓ 逐 run 与归档一致（差值 0 表示同码同种子同结果）")

    # ---------- 2. 三个变体 ----------
    print("\n%-4s %-6s %6s %8s %8s %8s %8s %8s" %
          ("var", "scale", "n", "eta2(A)", "eta2(B)", "eta2(AB)", "resid", "closure"))
    summary = dict(n_runs=len(rows), reproduction=dict(max_abs_diff=worst))
    for v in VARIANTS:
        fin = [r for r in rows
               if not r["neutral"][v]["diverged"] and r["neutral"][v]["j"] > 0]
        y = np.log10([r["neutral"][v]["j"] for r in fin])
        a = anova2([r["alg"] for r in fin], [r["fit"] for r in fin], y)
        summary[v] = dict(log10=a, n_finite=len(fin),
                          n_diverged=len(rows) - len(fin))
        print("%-4s %-6s %6d %8.4f %8.4f %8.4f %8.4f %8.1e" %
              (v, "log10", len(fin), a["A"]["eta2"], a["B"]["eta2"],
               a["AB"]["eta2"], a["E"]["eta2"], a["closure"]))

        # 秩变换（全部 run 参与，发散并列最差）
        j = np.array([r["neutral"][v]["j"] for r in rows], float)
        rk = np.empty(len(j))
        rk[np.argsort(j, kind="mergesort")] = np.arange(1, len(j) + 1)
        ar = anova2([r["alg"] for r in rows], [r["fit"] for r in rows], rk)
        summary[v]["rank"] = ar
        print("%-4s %-6s %6d %8.4f %8.4f %8.4f %8.4f %8.1e" %
              ("", "rank", len(rows), ar["A"]["eta2"], ar["B"]["eta2"],
               ar["AB"]["eta2"], ar["E"]["eta2"], ar["closure"]))

    # ---------- 3. 发散率的分布 ----------
    print("\n各格发散计数（留出场景，说明鲁棒性本身是否与格相关）：")
    for v in VARIANTS:
        cells = {}
        for r in rows:
            k = (r["alg"], r["fit"])
            cells.setdefault(k, [0, 0])
            cells[k][1] += 1
            cells[k][0] += 1 if r["neutral"][v]["diverged"] else 0
        line = "  ".join("%s/%s:%d" % (k[0], k[1], c[0]) for k, c in sorted(cells.items()))
        print("  %-4s %s" % (v, line))

    # ---------- 3b. 留出准则下的算法排序与格子内简单效应 ----------
    print("\n留出准则下的 within-seed 平均秩（1 = 最好；按 cell 分别排，与 §5.4 表同口径）：")
    for v in VARIANTS:
        for fit in ("F0", "A1"):
            proj = [dict(alg=r["alg"], seed=r["seed"], x=r["neutral"][v])
                    for r in rows if r["fit"] == fit]
            mean, acc = within_seed_ranks(proj, "x")
            chi2, p = friedman(acc)
            line = "  ".join("%s:%.2f" % (a, mean[a]) for a in sorted(mean))
            print("  %-3s %-2s %s   chi2=%.2f p=%.4f" % (v, fit, line, chi2, p))
            summary[v].setdefault("within_seed_rank", {})[fit] = dict(
                mean=mean, chi2=chi2, p=p,
                n_blocks=len(next(iter(acc.values()), [])))

    print("\n留出准则下的格子内简单效应 η²(A)（固定适应度后）：")
    for v in VARIANTS:
        line = []
        for fit in ("F0", "A1"):
            fin = [r for r in rows if r["fit"] == fit and not r["neutral"][v]["diverged"]]
            if len(fin) < 6:
                line.append("%s: n/a" % fit)
                continue
            y = np.log10([r["neutral"][v]["j"] for r in fin])
            g = [r["alg"] for r in fin]
            la = sorted(set(g))
            sst = float(((y - y.mean()) ** 2).sum())
            ssb = sum(sum(1 for x in g if x == a) * (y[[i for i, x in enumerate(g) if x == a]].mean() - y.mean()) ** 2
                      for a in la)
            line.append("%s: %.4f" % (fit, ssb / sst))
            summary[v].setdefault("within_cell", {})[fit] = dict(eta2_A=ssb / sst, n=len(fin))
        print("  %-3s %s" % (v, "   ".join(line)))

    # ---------- 4. 与原（被污染的）准则并排 ----------
    an = load(os.path.join(RES, "stage4_anova.json"))["main_logJ"]["terms"]
    print("\n对照：原准则（A1 归一化 IAE，与 A1 格目标同源）")
    print("  eta2(A)=%.4f  eta2(B)=%.4f  eta2(AB)=%.4f  resid=%.4f"
          % (an["A"]["eta2"], an["B"]["eta2"], an["AB"]["eta2"], an["E"]["eta2"]))
    summary["original"] = {k: an[k]["eta2"] for k in ("A", "B", "AB", "E")}

    with open(os.path.join(RES, "stage4_neutral_anova.json"), "w", encoding="utf-8") as fh:
        json.dump(summary, fh, ensure_ascii=False, indent=1, default=float)
    print("\n已写入 results/stage4_neutral_anova.json")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
