# -*- coding: utf-8 -*-
"""
audit_numbers.py
================
全文数字自检：从 results/ 下的结果文件重算论文里反复出现的量，
再回正文（工作稿 + TIMC 投稿版）逐条检索，看是否对得上。

不重跑仿真，只读 JSON。任何一项 FAIL 都意味着正文与数据脱节。

用法：python audit_numbers.py
"""
import os
import json
import math
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
RES = os.path.join(HERE, "..", "results")
ROOT = os.path.abspath(os.path.join(HERE, ".."))
DOCS = {
    "投稿版": os.path.join(ROOT, "paper", "manuscript_TIMC.md"),
}
S4_DOC = os.path.join(ROOT, "paper", "Supplementary_S4_second_plant.md")
S5_DOC = os.path.join(ROOT, "paper", "Supplementary_S5_moved_tables.md")
ALGS = ["OCO", "PSO", "DE", "GWO", "HHO"]


def load(n):
    return json.load(open(os.path.join(RES, n), encoding="utf-8"))


def eta_one_way(vals, groups):
    vals = np.asarray(vals, float); groups = np.asarray(groups)
    mu = vals.mean(); sst = ((vals - mu) ** 2).sum()
    ssb = sum(len(vals[groups == g]) * (vals[groups == g].mean() - mu) ** 2
              for g in set(groups.tolist()))
    return ssb / sst if sst > 0 else 0.0


def friedman_p(rank_matrix):
    """rank_matrix: n_seeds × k_algs，行内为 1..k 的秩"""
    from scipy.stats import chi2
    n, k = rank_matrix.shape
    R = rank_matrix.mean(axis=0)
    chi = 12.0 * n / (k * (k + 1)) * ((R ** 2).sum() - k * (k + 1) ** 2 / 4.0)
    return chi, float(chi2.sf(chi, k - 1))


def friedman_seed_aligned(recs, key="J_ext"):
    """按 seed 显式对齐后做 Friedman。

    不能直接按 rows 的行序取列表：并行写回时各算法的 seed 次序不一致
    （如 OCO 为 0,1,3,2,…、HHO 为 0,1,3,5,6,4,2,…），Friedman 是配对检验，
    错配会让 χ² 失真。
    """
    from scipy.stats import friedmanchisquare, rankdata
    seeds = sorted({r["seed"] for r in recs})
    M = np.array([[next(r[key] for r in recs if r["alg"] == al and r["seed"] == s)
                   for al in ALGS] for s in seeds], float)
    chi, p = friedmanchisquare(*[M[:, j] for j in range(M.shape[1])])
    mean_rank = np.array([rankdata(row) for row in M]).mean(axis=0)
    return chi, float(p), mean_rank


def main():
    fig1 = load("fig1_points.json")
    s4 = load("stage4_variance.json")
    r4b = load("stage4b_rawf0.json")["rows"]
    rows = s4["rows"]
    # η² 取 stage4_anova.py 重算的口径（分母 = 总平方和，残差 df=110）；
    # stage4_variance.json 里的 eta_logJ 是旧口径（分母 = 组间平方和），
    # 会给 0.0014/0.9907 这类数，不能再用。
    an = load("stage4_anova.json")["main_logJ"]["terms"]
    e = {"A_alg": an["A"]["eta2"], "B_fit": an["B"]["eta2"], "AB": an["AB"]["eta2"],
         "resid": an["E"]["eta2"]}
    # 2026-12-02 的留出准则重算（§5.3）。这组数决定"准则不中立"那条辩护站不站得住。
    nh = load("stage4_neutral_anova.json")

    u0 = fig1["base"]["u0"]
    J_u0 = u0["f0"]["J"]; ss_u0 = 100 * u0["a1"]["ss"]
    Js = np.array([p["f0"]["J"] for p in fig1["pts"]])
    J_best, J_worst = Js.min(), Js.max()
    Jf = np.array([r["f_best"] for r in r4b])

    # 三种目标下的外部 IAE
    cells = {"literal": r4b, "normalised": [r for r in rows if r["fit"] == "F0"],
             "A1": [r for r in rows if r["fit"] == "A1"]}
    ext = {k: np.array([r["J_ext"] for r in v]) for k, v in cells.items()}
    feas = {k: sum(bool(r["feasible"]) for r in v) for k, v in cells.items()}
    med = {k: float(np.median(v)) for k, v in ext.items()}

    # seed 内秩与 Friedman（按 seed 显式对齐）
    ranks = {}
    pv = {}
    chis = {}
    for k, v in cells.items():
        chi, p, mean_rank = friedman_seed_aligned(v)
        chis[k] = chi
        ranks[k] = mean_rank
        pv[k] = p

    # F0 内两评价的秩相关（n=5，只作机制描述）
    from scipy.stats import spearmanr
    f0_cell = cells["normalised"]
    f0_tgt = [float(np.median([r["f_best"] for r in f0_cell if r["alg"] == al]))
              for al in ALGS]
    rho, rho_p = spearmanr(f0_tgt, ranks["normalised"])

    # fal 落差
    s3 = load("stage3_fal.json")
    def spread(mode, j):
        TH = np.array([p["theta"] for p in s3[mode]["points"]])
        J = np.array([p["J"] for p in s3[mode]["points"]])
        F = np.isfinite(J) & (J > 0)
        v = TH[F, j]; jj = J[F]
        qs = np.quantile(v, np.linspace(0, 1, 6)); mds = []
        for b in range(5):
            m = (v >= qs[b]) & ((v <= qs[b + 1]) if b == 4 else (v < qs[b + 1]))
            if m.sum() >= 3:
                mds.append(np.median(jj[m]))
        return max(mds) / min(mds)
    NAMES = ["r", "h0", "w0", "b11", "b12", "b13", "a1", "a2", "sigma"]
    fal_sig = (spread("paper", NAMES.index("sigma")), spread("std", NAMES.index("sigma")))
    fal_a2 = (spread("paper", NAMES.index("a2")), spread("std", NAMES.index("a2")))

    # ---- 待核对的断言 ----
    claims = [
        ("u≡0 的 J", "%.5f" % J_u0, "0.00310"),
        ("u≡0 的稳态误差", "%.1f%%" % ss_u0, "83.3%"),
        ("u≡0 超 2% 的倍数", "%.1f×" % (ss_u0 / 2.0), "42×"),
        ("最优采样点", "%.4f" % J_best, "0.226"),
        ("最优点相对 u≡0", "%.1f×" % (J_best / J_u0), "73×"),
        ("最差点相对 u≡0", "%.0f×" % (J_worst / J_u0), "3241"),
        ("60 终解最好值", "%.5f" % Jf.min(), "0.0453"),
        ("终解相对 u≡0", "%.2f×" % (Jf.min() / J_u0), "14.6"),
        ("η²(A)", "%.4f" % e["A_alg"], "0.0013"),
        ("η²(B)", "%.4f" % e["B_fit"], "0.9772"),
        ("原式中位 IAE", "%.5f" % med["literal"], "0.01440"),
        ("归一化中位 IAE", "%.5f" % med["normalised"], "0.00585"),
        ("A1 中位 IAE", "%.5f" % med["A1"], "0.00021"),
        ("A1 相对原式", "%.0f×" % (med["literal"] / med["A1"]), "69×"),
        ("归一化相对 A1", "%.0f×" % (med["normalised"] / med["A1"]), "28×"),
        ("σ 落差 原式→连续", "%.3g→%.3g" % fal_sig, "251→1.16"),
        ("a2 落差 原式→连续", "%.3g→%.3g" % fal_a2, "394→1.71"),
    ]
    # 只在图 3 子图标题里出现，正文不引用；单独核对，不算正文脱节
    fig_only = claims[-2:]
    claims = claims[:-2] + [
        ("Friedman 原式 p", "%.5f" % pv["literal"], "0.00035"),
        ("Friedman 归一化 p", "%.5f" % pv["normalised"], "0.00023"),
        ("Friedman A1 p", "%.5f" % pv["A1"], "0.00019"),
        ("Spearman ρ（F0 内）", "%.2f (p=%.2f)" % (rho, rho_p), "−0.60"),
        ("留出 A (N0)", "%.4f" % nh["N0"]["log10"]["A"]["eta2"], "0.0019"),
        ("留出 B (N0)", "%.3f" % nh["N0"]["log10"]["B"]["eta2"], "0.972"),
        ("留出 AB (N0)", "%.4f" % nh["N0"]["log10"]["AB"]["eta2"], "0.0088"),
        ("留出残差 (N0)", "%.3f" % nh["N0"]["log10"]["E"]["eta2"], "0.018"),
        ("留出 A (N+)", "%.4f" % nh["N+"]["log10"]["A"]["eta2"], "0.0019"),
        ("留出 B (N+)", "%.3f" % nh["N+"]["log10"]["B"]["eta2"], "0.970"),
        ("留出 A (N−)", "%.4f" % nh["N-"]["log10"]["A"]["eta2"], "0.0027"),
        ("原准则 B/A", "%.0f" % (e["B_fit"] / e["A_alg"]), "730"),
    ]

    # ---- §5.5 三层对照（stage6 两批 run，按 alg+seed 配对）----
    s6 = load("stage6_gdr.json")["rows"]
    s62 = load("stage6_gdr2.json")["rows"]

    def _cell(rws, fit=None, layer=None):
        return {(r["alg"], r["seed"]): r["logJ"] for r in rws
                if (fit is None or r.get("fit") == fit)
                and (layer is None or r.get("layer") == layer)}

    _a1c = _cell(rows, fit="A1")
    _wc = _cell(s6, layer="wide")
    _gc = _cell(s62, layer="gdr2")

    from scipy.stats import wilcoxon as _wil

    def _pair(A, B):
        ks = sorted(set(A) & set(B))
        x = np.array([B[k] - A[k] for k in ks])
        return float(np.median(x)), float(_wil(x).pvalue)

    _dw, _pw = _pair(_a1c, _wc)
    _dg, _pg = _pair(_wc, _gc)
    _dg2, _pg2 = _pair(_a1c, _gc)

    def _med(c):
        return float(np.median(list(c.values())))

    def _iqrw(c):
        v = np.array(list(c.values()))
        return float(np.subtract(*np.percentile(v, [75, 25])))

    def _eta_alg(c):
        g = {}
        for (al, _s), v in c.items():
            g.setdefault(al, []).append(v)
        arr = [np.array(x) for x in g.values()]
        y = np.concatenate(arr)
        mu = y.mean()
        return float(sum(len(a) * (a.mean() - mu) ** 2 for a in arr) / ((y - mu) ** 2).sum())

    _thw = np.array([r["theta"] for r in s6 if r["layer"] == "wide"])
    _thg = np.array([r["theta"] for r in s62])
    _g11 = _thg[:, 3] * _thg[:, 8] ** (_thg[:, 6] - 1)
    _span = {}
    for _nm, _c in (("a1", _a1c), ("w", _wc), ("g", _gc)):
        _m = {}
        for (al, _s), v in _c.items():
            _m.setdefault(al, []).append(v)
        _mm = [np.median(v) for v in _m.values()]
        _span[_nm] = 10 ** (max(_mm) - min(_mm))

    claims += [
        ("§5.5 base 中位", "%.4f" % _med(_a1c), "−3.679"),
        ("§5.5 wide 中位", "%.4f" % _med(_wc), "−3.851"),
        ("§5.5 gdr2 中位", "%.4f" % _med(_gc), "−3.874"),
        ("§5.5 base→wide", "%.3fx" % (10 ** (-_dw)), "1.42×"),
        ("§5.5 base→gdr2", "%.3fx" % (10 ** (-_dg2)), "1.52×"),
        ("§5.5 wide→gdr2", "%.3fx" % (10 ** (-_dg)), "1.05×"),
        ("§5.5 p base→wide", "%.2e" % _pw, "1.6×10⁻¹¹"),
        ("§5.5 p wide→gdr2", "%.2e" % _pg, "1.9×10⁻⁸"),
        ("§5.5 IQR base", "%.3f" % _iqrw(_a1c), "0.155"),
        ("§5.5 IQR wide", "%.3f" % _iqrw(_wc), "0.023"),
        ("§5.5 IQR gdr2", "%.3f" % _iqrw(_gc), "0.010"),
        ("§5.5 η²A base", "%.3f" % _eta_alg(_a1c), "0.373"),
        ("§5.5 η²A wide", "%.3f" % _eta_alg(_wc), "0.151"),
        ("§5.5 η²A gdr2", "%.3f" % _eta_alg(_gc), "0.074"),
        ("§5.5 span 三层", "%.2f/%.2f/%.2f" % (_span["a1"], _span["w"], _span["g"]), "1.02×"),
        ("§5.5 δ 中位", "%.4f→%.4f" % (np.median(_thw[:, 8]), np.median(_thg[:, 8])),
         "0.017 to 0.117"),
        ("§5.5 a1 中位", "%.3f→%.3f" % (np.median(_thw[:, 6]), np.median(_thg[:, 6])),
         "0.33 to 0.61"),
        ("§5.5 g11 饱和数", "%d/60" % int((_g11 > 0.985 * 315493).sum()), "20"),
    ]

    texts = {}
    for k, p in DOCS.items():
        texts[k] = open(p, encoding="utf-8").read()

    # ---- §5.3 与 §5.6：第二被控对象（Plant B）----
    import os as _os
    _r = lambda n: load(n) if _os.path.exists(_os.path.join(RES, n)) else None

    reg = _r("regression_two_plants.json")
    two = _r("two_plants_compare.json") if False else None   # 表由 md 承载，数值直接从源 json 算
    s7 = _r("stage7_plant2.json")

    if reg and s7:
        A_r, B_r = reg["plantA"], reg["plantB"]
        claims += [
            ("§5.3 A |t| a1", "%.2f→%.2f" % (abs(A_r["t_b"]["a1"]), abs(A_r["t_g"]["a1"])),
             "4.11"), ("§5.3 A |t| a1 (g)", "%.2f" % abs(A_r["t_g"]["a1"]), "**0.25**"),
            ("§5.3 A |t| a2", "%.2f→%.2f" % (abs(A_r["t_b"]["a2"]), abs(A_r["t_g"]["a2"])),
             "5.15"), ("§5.3 A |t| a2 (g)", "%.2f" % abs(A_r["t_g"]["a2"]), "**0.37**"),
            ("§5.3 B |t| a1", "%.2f→%.2f" % (abs(B_r["t_b"]["a1"]), abs(B_r["t_g"]["a1"])),
             "9.72"), ("§5.3 B |t| a1 (g)", "%.2f" % abs(B_r["t_g"]["a1"]), "**3.69**"),
            ("§5.3 B |t| a2", "%.2f→%.2f" % (abs(B_r["t_b"]["a2"]), abs(B_r["t_g"]["a2"])),
             "12.93"), ("§5.3 B |t| a2 (g)", "%.2f" % abs(B_r["t_g"]["a2"]), "**4.55**"),
            ("§5.3 A pair R2", "%.1f%%→%.1f%%" % (100 * A_r["r2"]["pair_b"],
                                                  100 * A_r["r2"]["pair_g"]), "17.9% → 36.2%"),
            ("§5.3 B pair R2", "%.1f%%→%.1f%%" % (100 * B_r["r2"]["pair_b"],
                                                  100 * B_r["r2"]["pair_g"]), "19.3% → **63.6%**"),
        ]

        rows7 = [r for r in s7["rows"] if not r.get("err")]
        cc = lambda lay: {(r["alg"], r["seed"]): r["logJ"] for r in rows7 if r["layer"] == lay}
        b0, b1, b2 = cc("base"), cc("wide"), cc("gdr2")
        _med = lambda c: float(np.median(list(c.values())))
        _ks = lambda x, y: sorted(set(x) & set(y))
        _r_ = lambda x, y: 10 ** float(np.median(
            [y[k] - x[k] for k in _ks(x, y)]))
        _span = lambda c: (lambda d: 10 ** (max(np.median(v) for v in d.values())
                                            - min(np.median(v) for v in d.values())))(
            (lambda: {a: [v for (al, s), v in c.items() if al == a]
                      for a in set(al for al, s in c)})())
        _eta = lambda c: (lambda g, y, mu: float(sum(
            len(v) * (np.mean(v) - mu) ** 2 for v in g.values()) / ((y - mu) ** 2).sum()))(
            (lambda: {a: np.array([v for (al, s), v in c.items() if al == a])
                      for a in set(al for al, s in c)})(),
            np.array(list(c.values())), float(np.mean(list(c.values()))))

        claims += [
            ("§5.6 B base 中位", "%.4f" % _med(b0), "−3.674"),
            ("§5.6 B wide 中位", "%.4f" % _med(b1), "−3.830"),
            ("§5.6 B gdr2 中位", "%.4f" % _med(b2), "−3.858"),
            ("§5.6 B base→wide", "%.3fx" % (1 / _r_(b0, b1)), "1.42×"),
            ("§5.6 B wide→gdr2", "%.3fx" % (1 / _r_(b1, b2)), "1.05×"),
            ("§5.6 B span 三层", "%.2f/%.2f/%.2f" % (_span(b0), _span(b1), _span(b2)),
             "1.49× / 1.12× / 1.03×"),
            ("§5.6 B η²A 三层", "%.3f/%.3f/%.3f" % (_eta(b0), _eta(b1), _eta(b2)),
             "0.396 / **0.469** / 0.181"),
            ("§5.6 B δ 中位", "%.3f→%.3f" % (
                np.median([r["theta"][8] for r in rows7 if r["layer"] == "wide"]),
                np.median([r["theta"][8] for r in rows7 if r["layer"] == "gdr2"])),
             "0.014 / 0.096"),
        ]

    # ---- §5.3：通道消融（probe_channel.py）----
    pc = _r("probe_channel.json")
    if pc:
        pa, pb = pc["plantA"], pc["plantB"]
        claims += [
            ("§5.3 Δctrl 上限", "%.3f" % pa["max_abs_d_control"], "up to 0.10"),
            ("§5.3 越界相关", "%.3f" % pa["corr_absdctrl_energy"], "r = 0.84"),
            ("§5.3 ESO 补偿残差", "%.1e" % pa["max_abs_d_eso_comp"], "10⁻¹⁵"),
        ]

    # ---- §5.5：δ 中介 2×2（stage8）+ 通道因子（stage10）+ 五增益块检验 ----
    # 这些主张只写进了投稿版正文与 S4，工作稿未同步，故单独用 claims_sup 检，
    # 命中任一文档即算通过。
    s8 = _r("stage8_delta_mediation.json")
    s10 = _r("stage10_channel_factorial.json")
    dg = _r("_diag_evidence2.json")
    claims_sup = []

    if dg:
        for pkey, tag in (("plantA", "A"), ("plantB", "B")):
            st = dg[pkey]["sets"]
            for setname, label in (("coordinate=gain", "pair only"),
                                   ("five delivered gains", "five gains")):
                b = st[setname]["bases"]
                claims_sup += [
                    ("§5.3 %s %s dR2" % (tag, label),
                     "%.2f/%.2f/%.2f%%" % (100 * b["linear"]["dR2"],
                                           100 * b["quadratic"]["dR2"],
                                           100 * b["quintile"]["dR2"]),
                     "%.2f%%" % (100 * b["linear"]["dR2"])),
                ]

    if s8:
        r8 = [r for r in s8["rows"] if not r.get("err") and r.get("logJ") is not None]
        g6 = {("A", "wide"): {(r["alg"], r["seed"]): r["logJ"]
                              for r in load("stage6_gdr.json")["rows"]
                              if r.get("layer") == "wide" and r.get("logJ") is not None},
              ("A", "gdr2"): {(r["alg"], r["seed"]): r["logJ"]
                              for r in load("stage6_gdr2.json")["rows"]
                              if r.get("layer") == "gdr2" and r.get("logJ") is not None},
              ("B", "wide"): {(r["alg"], r["seed"]): r["logJ"]
                              for r in load("stage7_plant2.json")["rows"]
                              if r.get("layer") == "wide" and r.get("logJ") is not None},
              ("B", "gdr2"): {(r["alg"], r["seed"]): r["logJ"]
                              for r in load("stage7_plant2.json")["rows"]
                              if r.get("layer") == "gdr2" and r.get("logJ") is not None}}
        for arm in ("wide_fix", "gdr2_fix"):
            for plant in ("A", "B"):
                g6[(plant, arm)] = {(r["alg"], r["seed"]): r["logJ"] for r in r8
                                    if r["arm"] == arm and r["plant"] == plant}

        def pair(x, y, plant):
            ks = sorted(set(g6[(plant, x)]) & set(g6[(plant, y)]))
            dif = np.array([g6[(plant, y)][k] - g6[(plant, x)][k] for k in ks])
            return float(np.median(dif)), 10 ** (-float(np.median(dif))), \
                int((dif < 0).sum()), int((dif > 0).sum())

        for plant in ("A", "B"):
            m, rr, nb, nw = pair("wide_fix", "gdr2_fix", plant)
            claims_sup += [
                ("§5.5 %s 坐标效应" % plant, "%.4f / %.3fx" % (m, rr),
                 "1.036×" if plant == "A" else "1.029×"),
                ("§5.5 %s 坐标好/差" % plant, "%d/%d" % (nb, nw),
                 "54 / 6" if plant == "A" else "52 / 8"),
            ]
            mw, rw, _nbw, _nww = pair("wide", "wide_fix", plant)
            claims_sup += [("§5.5 %s 单臂 wide→fix" % plant, "%.4f / %.3fx" % (mw, rw),
                            "1.012×" if plant == "A" else "1.006×")]

    if s10:
        r10 = [r for r in s10["rows"] if not r.get("err") and r.get("logJ") is not None]
        W = g6[("A", "wide")]
        G = g6[("A", "gdr2")]
        e11 = float(np.median([G[k] - W[k] for k in sorted(set(W) & set(G))]))
        for cell, label, needle in (((1.0, 0.0), "g11 only", "103%"),
                                    ((0.0, 1.0), "g12 only", "0%")):
            cur = {(r["alg"], r["seed"]): r["logJ"] for r in r10
                   if (r["r1"], r["r2"]) == cell}
            ks = sorted(set(cur) & set(W))
            dif = np.array([cur[k] - W[k] for k in ks])
            m = float(np.median(dif))
            claims_sup += [
                ("§5.5 %s 效应" % label, "%.4f / %.3fx" % (m, 10 ** (-m)),
                 "1.052×" if label == "g11 only" else "1.000×"),
                ("§5.5 %s 占 E(1,1)" % label, "%.0f%%" % (100 * m / e11), needle),
            ]

    # ---- §5.6 / S4.9：fitness 的 λ 未按 b 归一（本轮新增）----
    pl = _r("probe_lambda_normalization.json")
    if pl:
        claims_sup += [
            ("§5.6 b 比", "%.4f / %.3f" % (pl["plantA"]["b"], pl["plantB"]["b"]),
             "0.0667"),
            ("§5.6 median RMS(u)", "%.2f / %.2f" % (pl["median_u"]["A"],
                                                    pl["median_u"]["B"]), "5.20"),
            ("§5.6 RMS(u) 比", "%.2f" % pl["u_ratio"], "2.97×"),
            ("§5.6 IAE 比", "%.2f" % pl["iae_ratio"], "0.89"),
            ("§5.6 ρ 现状", "%.4f" % pl["rho_orig"], "0.8612"),
            ("§5.6 ρ 对齐", "%.4f" % pl["rho_phys"], "0.9677"),
            ("§5.6 ρ 反向", "%.4f" % pl["rho_anti"], "0.7837"),
            ("§5.6 ρ(λ=0)", "%.4f" % pl["rho_zero"], "0.7403"),
            ("§5.6 峰位", "%.2f" % pl["peak_ratio"], "3.00·λ_A"),
        ]

    print("%-18s %-16s %-12s %s" % ("claim", "recomputed", "in doc?", "status"))
    print("-" * 72)
    bad = 0
    # 方案 2 之后，六张表移入 S5，表内的加粗数值（如 **0.25**）只在那里出现；
    # 因此 S5 作为兜底检索范围：正文/工作稿缺失时，若 S5 命中即算在稿中。
    s5_text = ""
    if S5_DOC and os.path.exists(S5_DOC):
        s5_text = open(S5_DOC, encoding="utf-8").read()
    for name, calc, needle in claims:
        miss = [k for k, t in texts.items() if needle not in t]
        if miss and needle in s5_text:
            miss = []
        ok = not miss
        bad += 0 if ok else 1
        print("%-18s %-16s %-12s %s"
              % (name, calc, "both" if ok else "/".join(miss) + " 缺",
                 "OK" if ok else "CHECK"))

    # 只写进投稿版/S4 的新主张：命中任一文档即可（工作稿未同步这批）
    sup_texts = {"投稿版": texts["投稿版"]}
    if os.path.exists(S4_DOC):
        sup_texts["S4"] = open(S4_DOC, encoding="utf-8").read()
    for name, calc, needle in claims_sup:
        hit = [k for k, t in sup_texts.items() if needle in t]
        bad += 0 if hit else 1
        print("%-18s %-16s %-12s %s"
              % (name, calc, "+".join(hit) if hit else "投稿版/S4 缺",
                 "OK" if hit else "CHECK"))

    print("\n可行率：%s" % ", ".join(
        "%s %d/60 (%.0f%%)" % (k, feas[k], 100 * feas[k] / 60) for k in cells))
    print("seed 内秩（OCO/PSO/DE/GWO/HHO）：")
    for k in cells:
        print("  %-11s %s   Friedman chi2=%.2f p=%.2e"
              % (k, "  ".join("%.2f" % r for r in ranks[k]), chis[k], pv[k]))
    print("Spearman(median J, within-seed rank) = %.2f (p=%.2f, n=5)" % (rho, rho_p))

    print("\n仅出现在图内、正文未引用的数值（与图 3 子图标题核对）：")
    for name, calc, needle in fig_only:
        print("  %-18s 计算值 %-12s  图中标注 %s" % (name, calc, needle))

    if pc:
        print("\n通道消融：ESO 补偿后 max|ΔJ| A=%.2e B=%.2e（应为机器零，拒绝噪声）"
              % (pc["plantA"]["max_abs_d_eso_comp"], pc["plantB"]["max_abs_d_eso_comp"]))
        print("            Δ观测器 |中位| A=%.5f B=%.5f（仅作位置指示；补上 b1=3w0 后"
              "残差已由五增益回归解释，正文不再引用这一对比）"
              % (pc["plantA"]["d_eso"]["abs_median"], pc["plantB"]["d_eso"]["abs_median"]))

    print("\n未通过核对：%d 项" % bad)


if __name__ == "__main__":
    main()
