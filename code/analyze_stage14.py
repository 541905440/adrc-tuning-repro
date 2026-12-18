# -*- coding: utf-8 -*-
"""Stage 14 analysis. 预注册判据见 results/stage14_prereg.md.

Effect shares follow the same Type I decomposition as stage4_variance.py,
with blocks entered in the order Alg, Fit, Alg x Fit. This makes them
comparable with Table 9 of the manuscript. A drop-one-term (Type III)
decomposition is NOT used here: with a treatment-coded interaction block it
does not partition the total sum of squares, and the four terms sum to 0.257
instead of 1. That error is corrected here and disclosed as D17.
"""
from __future__ import annotations

import json
import math
import os

import numpy as np
from scipy import stats

HERE = os.path.dirname(os.path.abspath(__file__))
R = os.path.join(HERE, "..", "results")
ALGS = ["OCO", "PSO", "DE", "GWO", "HHO"]
FITS = ["F0", "A1", "H"]


def load():
    old = json.load(open(os.path.join(R, "stage4_variance.json"), encoding="utf-8"))["rows"]
    old = [r for r in old if r.get("fal") == "std" and r.get("fit") in ("F0", "A1")
           and not r.get("err") and "logJ" in r]
    new = []
    for line in open(os.path.join(R, "stage14_rows.jsonl"), encoding="utf-8"):
        r = json.loads(line)
        if r.get("err"):
            continue
        j = r.get("J_ext", math.inf)
        r["logJ"] = math.log10(j) if math.isfinite(j) and j > 0 else math.nan
        new.append(r)
    return old, new


def eta_one(vals, groups):
    v = np.asarray(vals, float)
    g = np.asarray(groups)
    ok = np.isfinite(v)
    v, g = v[ok], g[ok]
    grand = v.mean()
    sst = float(((v - grand) ** 2).sum())
    ssb = sum(int((g == k).sum()) * (v[g == k].mean() - grand) ** 2
              for k in set(g.tolist()))
    return ssb / sst if sst > 0 else 0.0


def _design(fits, algs):
    cols = [np.ones(len(fits))]
    blocks = {}
    for name, levels, vals in (("fit", sorted(set(fits)), fits),
                               ("alg", sorted(set(algs)), algs)):
        idx = []
        for lv in levels[1:]:
            idx.append(len(cols))
            cols.append((np.asarray(vals) == lv).astype(float))
        blocks[name] = idx
    idx = []
    for f in sorted(set(fits))[1:]:
        for a in sorted(set(algs))[1:]:
            idx.append(len(cols))
            cols.append(((np.asarray(fits) == f) & (np.asarray(algs) == a)).astype(float))
    blocks["interaction"] = idx
    return np.column_stack(cols), blocks


def _sse(X, y):
    beta, *_ = np.linalg.lstsq(X, y, rcond=None)
    r = y - X @ beta
    return float(r @ r)


def two_way(rows, response="logJ"):
    """Type I Alg -> Fit -> interaction, matching stage4_variance.py and Table 9."""
    fits, algs, y = [], [], []
    for r in rows:
        v = r.get(response, math.nan)
        if not math.isfinite(v):
            continue
        fits.append(r["fit"]); algs.append(r["alg"]); y.append(float(v))
    fits = np.asarray(fits); algs = np.asarray(algs); y = np.asarray(y)
    X, blocks = _design(fits, algs)
    sst = float(((y - y.mean()) ** 2).sum())

    def sse(cols):
        return _sse(np.column_stack(cols), y)

    base = [X[:, 0]]
    s_alg = sse(base) - sse(base + [X[:, i] for i in blocks["alg"]])
    after_alg = base + [X[:, i] for i in blocks["alg"]]
    s_fit = sse(after_alg) - sse(after_alg + [X[:, i] for i in blocks["fit"]])
    after_fit = after_alg + [X[:, i] for i in blocks["fit"]]
    s_int = sse(after_fit) - sse([X])
    s_e = sse([X])
    df_alg, df_fit = len(blocks["alg"]), len(blocks["fit"])
    df_int = len(blocks["interaction"])
    df_e = len(y) - X.shape[1]
    ms_e = s_e / df_e
    out = dict(n_runs=len(y), n_params=X.shape[1], df_error=df_e,
               n_cells=int(len(set(zip(fits.tolist(), algs.tolist())))),
               ss_total=sst, ss_alg=s_alg, ss_fit=s_fit,
               ss_interaction=s_int, ss_error=s_e, ms_error=ms_e)
    for name, ss, df in (("alg", s_alg, df_alg), ("fit", s_fit, df_fit),
                         ("interaction", s_int, df_int)):
        F = (ss / df) / ms_e if df else float("nan")
        out["eta_" + name] = ss / sst
        out["F_" + name] = F
        out["p_" + name] = float(stats.f.sf(F, df, df_e)) if df else float("nan")
    out["eta_error"] = s_e / sst
    out["eta_sum"] = (s_alg + s_fit + s_int + s_e) / sst
    return out


def within(rows, response="logJ"):
    by = {}
    for r in rows:
        v = r.get(response, math.nan)
        if not math.isfinite(v):
            continue
        by.setdefault(r["alg"], []).append(float(v))
    return eta_one([x for v in by.values() for x in v],
                   [a for a, v in by.items() for _ in v])


def main():
    old, new = load()
    allrows = old + new
    out = dict(n_old=len(old), n_new=len(new))
    out["factorial_3x5"] = two_way(allrows)
    out["factorial_2x5_reasonable"] = two_way(
        [r for r in allrows if r["fit"] in ("A1", "H")])
    out["within_cell_eta_alg"] = {f: within([r for r in allrows if r["fit"] == f])
                                  for f in FITS}

    hrows = new
    out["H_on_neutral"] = {}
    for variant in ("N0", "N+", "N-"):
        vals = []
        for r in hrows:
            j = r.get("neutral", {}).get(variant, {}).get("j", math.nan)
            if math.isfinite(j) and j > 0:
                vals.append((math.log10(j), r["alg"]))
        out["H_on_neutral"][variant] = dict(
            n=len(vals),
            eta_alg=eta_one([v for v, _ in vals], [a for _, a in vals]))

    base = out["within_cell_eta_alg"]["H"]
    f3 = out["factorial_3x5"]
    f2 = out["factorial_2x5_reasonable"]
    out["checks"] = dict(
        H1=bool(f3["eta_fit"] > f3["eta_alg"] and f3["eta_fit"] >= 0.5),
        H2=bool(base > 0.10),
        H3=bool(all(0.5 <= out["H_on_neutral"][v]["eta_alg"] / max(base, 1e-12) <= 2.0
                    for v in ("N0", "N+", "N-"))))
    out["secondary_reasonable_only"] = dict(
        eta_fit=f2["eta_fit"], eta_alg=f2["eta_alg"],
        fit_over_alg=f2["eta_fit"] / max(f2["eta_alg"], 1e-12),
        reversal=bool(f2["eta_alg"] > f2["eta_fit"]))
    out["correction_D17"] = dict(
        error="first analysis used non-partitioning Type III drop-one-term SS",
        withdrawn=dict(eta_fit=0.2306439204904297, eta_alg=0.00506863658117932,
                       fit_over_alg=45.5, H1=False),
        reason="treatment-coded interaction block prevents the four Type III terms from summing to the total SS (they sum to 0.257)")
    path = os.path.join(R, "stage14_analysis.json")
    with open(path, "w", encoding="utf-8") as fh:
        json.dump(out, fh, ensure_ascii=False, indent=1)
    print("written", path)
    print(json.dumps({k: out[k] for k in ("factorial_3x5", "factorial_2x5_reasonable",
                                          "within_cell_eta_alg", "H_on_neutral",
                                          "checks", "secondary_reasonable_only")}, indent=1))


if __name__ == "__main__":
    main()
