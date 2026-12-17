"""Rebuild the variance decomposition of manuscript section 5 from saved per-run results.

Reads results/stage4_variance.json (120 runs) and writes results/stage4_anova.json.
No re-simulation: everything is recomputed from the stored final solutions.

Why this script exists
----------------------
stage4_variance.eta_squared() averaged each cell before decomposing, so its
"total sum of squares" was the BETWEEN-CELL sum of squares. Three consequences:

  1. the within-cell (residual) term was identically zero by construction;
  2. A + B + AB summed to exactly 1.000;
  3. the reported eta^2 were shares of the between-cell variance, not of the
     total variance. That is why A+B+AB came out as 1.0004 in the manuscript.

This script runs the balanced two-way ANOVA on the 120 runs instead, so the
residual has df = 5*2*(12-1) = 110 and the four terms close to 1.

Usage
-----
    python stage4_anova.py
    python stage4_anova.py --json results/stage4_variance.json --out results/stage4_anova.json
"""
from __future__ import annotations

import argparse
import json
from collections import defaultdict

import numpy as np
from scipy import stats

ALGS = ("OCO", "PSO", "DE", "GWO", "HHO")
FITS = ("F0", "A1")
BUDGETS = ("20", "50", "100", "200", "400")


def load_rows(path):
    with open(path, encoding="utf-8") as fh:
        payload = json.load(fh)
    rows = payload["rows"] if isinstance(payload, dict) else payload
    return [r for r in rows if not r.get("err")]


def cell_table(rows, key):
    """Return {(alg, fit): np.array} on a balanced subset, plus n per cell."""
    cells = defaultdict(list)
    for r in rows:
        cells[(r["alg"], r["fit"])].append(r[key])
    n = min(len(v) for v in cells.values())
    return {k: np.array(sorted(v)[:n], dtype=float) for k, v in cells.items()}, n


def two_way(rows, key):
    """Balanced two-way fixed-effects ANOVA, A = algorithm, B = fitness."""
    cells, n = cell_table(rows, key)
    a, b = len(ALGS), len(FITS)

    y = np.concatenate([cells[(al, f)] for al in ALGS for f in FITS])
    grand = y.mean()
    ss_tot = float(((y - grand) ** 2).sum())

    cell_mean = {k: v.mean() for k, v in cells.items()}
    alg_mean = {al: np.mean([cell_mean[(al, f)] for f in FITS]) for al in ALGS}
    fit_mean = {f: np.mean([cell_mean[(al, f)] for al in ALGS]) for f in FITS}

    ss_a = n * b * sum((alg_mean[al] - grand) ** 2 for al in ALGS)
    ss_b = n * a * sum((fit_mean[f] - grand) ** 2 for f in FITS)
    ss_cell = n * sum((cell_mean[k] - grand) ** 2 for k in cells)
    ss_ab = ss_cell - ss_a - ss_b
    ss_e = ss_tot - ss_cell

    df_a, df_b, df_ab = a - 1, b - 1, (a - 1) * (b - 1)
    df_e = a * b * (n - 1)
    ms_e = ss_e / df_e

    out = {"n_per_cell": n, "ss_tot": ss_tot, "ss_e": ss_e, "df_e": df_e, "ms_e": ms_e}
    terms = {}
    for name, ss, df in (("A", ss_a, df_a), ("B", ss_b, df_b), ("AB", ss_ab, df_ab), ("E", ss_e, df_e)):
        f_stat = (ss / df) / ms_e if df > 0 and ms_e > 0 and name != "E" else None
        p = float(stats.f.sf(f_stat, df, df_e)) if f_stat is not None else None
        terms[name] = {
            "ss": float(ss),
            "df": int(df),
            "ms": float(ss / df) if df > 0 else float("nan"),
            "F": float(f_stat) if f_stat is not None else None,
            "p": p,
            "eta2": float(ss / ss_tot),
            "eta2_partial": float(ss / (ss + ss_e)) if name != "E" else None,
            "eta2_between_cell": float(ss / ss_cell) if name != "E" else None,
        }
    out["terms"] = terms
    out["eta2_sum"] = float(sum(terms[k]["eta2"] for k in ("A", "B", "AB", "E")))
    return out


def within_cell(rows, key, fit):
    """One-way ANOVA of A inside one fitness cell, with a real residual."""
    groups = defaultdict(list)
    for r in rows:
        if r["fit"] == fit:
            groups[r["alg"]].append(r[key])
    arrays = [np.array(groups[al], dtype=float) for al in ALGS if al in groups]
    y = np.concatenate(arrays)
    grand = y.mean()
    ss_tot = float(((y - grand) ** 2).sum())
    ss_a = float(sum(len(v) * (v.mean() - grand) ** 2 for v in arrays))
    ss_e = ss_tot - ss_a
    df_a, df_e = len(arrays) - 1, len(y) - len(arrays)
    f_stat = (ss_a / df_a) / (ss_e / df_e)
    return {
        "eta2_A": float(ss_a / ss_tot),
        "F": float(f_stat),
        "df": [int(df_a), int(df_e)],
        "p": float(stats.f.sf(f_stat, df_a, df_e)),
        "resid_sd_log10": float(np.sqrt(ss_e / df_e)),
        "alg_median": {al: float(np.median(groups[al])) for al in groups},
    }


def budget_tables(rows):
    """Per-cell one-way ANOVA on the optimiser's own objective at each truncation."""
    out = {}
    for budget in BUDGETS:
        out[budget] = {}
        for fit in FITS:
            groups = defaultdict(list)
            for r in rows:
                if r["fit"] == fit and budget in r.get("marks", {}):
                    groups[r["alg"]].append(float(np.log10(max(r["marks"][budget], 1e-30))))
            arrays = [np.array(groups[al]) for al in ALGS if al in groups]
            y = np.concatenate(arrays)
            grand = y.mean()
            ss_tot = float(((y - grand) ** 2).sum())
            ss_a = float(sum(len(v) * (v.mean() - grand) ** 2 for v in arrays))
            ss_e = ss_tot - ss_a
            df_a, df_e = len(arrays) - 1, len(y) - len(arrays)
            if df_a <= 0 or df_e <= 0 or ss_e <= 0:
                out[budget][fit] = {"eta2_A": 0.0, "F": 0.0, "p": 1.0}
                continue
            f_stat = (ss_a / df_a) / (ss_e / df_e)
            out[budget][fit] = {
                "eta2_A": float(ss_a / ss_tot),
                "F": float(f_stat),
                "p": float(stats.f.sf(f_stat, df_a, df_e)),
            }
    return out


def fmt(x, nd=4):
    return "  n/a " if x is None else f"{x:.{nd}f}"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--json", default="results/stage4_variance.json")
    ap.add_argument("--out", default="results/stage4_anova.json")
    args = ap.parse_args()

    rows = load_rows(args.json)
    for r in rows:
        r["logJ"] = float(np.log10(max(r["J_ext"], 1e-30)))
        r["lgJ"] = r["logJ"]

    report = {"source": args.json, "n_runs": len(rows)}

    print("=" * 78)
    print("Two-way balanced ANOVA, response = log10 external IAE")
    print("=" * 78)
    main_tab = two_way(rows, "logJ")
    report["main_logJ"] = main_tab
    print(f"  n per cell {main_tab['n_per_cell']}, df_E = {main_tab['df_e']}, MS_E = {main_tab['ms_e']:.6g}")
    print(f"  {'term':<4}{'SS':>12}{'df':>5}{'MS':>12}{'F':>10}{'p':>12}{'eta2':>8}{'p.eta2':>8}{'btw':>8}")
    for k in ("A", "B", "AB", "E"):
        t = main_tab["terms"][k]
        print(f"  {k:<4}{t['ss']:>12.5g}{t['df']:>5}{t['ms']:>12.5g}"
              f"{fmt(t['F'],2):>10}{(f'{t[chr(112)]:.2e}' if t['p'] is not None else '   -'):>12}"
              f"{t['eta2']:>8.4f}{fmt(t['eta2_partial']):>8}{fmt(t['eta2_between_cell']):>8}")
    print(f"  sum of four eta^2 = {main_tab['eta2_sum']:.6f}")

    rank_tab = two_way(rows, "rank")
    report["main_rank"] = rank_tab
    print("\n  same on the global rank transform (1..120):")
    for k in ("A", "B", "AB", "E"):
        t = rank_tab["terms"][k]
        print(f"    {k:<3} eta2={t['eta2']:.4f}  eta2_partial={fmt(t['eta2_partial'])}  "
              f"eta2_between_cell={fmt(t['eta2_between_cell'])}")

    print("\n" + "=" * 78)
    print("Within-cell simple effect of the algorithm")
    print("=" * 78)
    for fit in ("A1", "F0"):
        w = within_cell(rows, "logJ", fit)
        report["within_" + fit] = w
        print(f"  {fit}: eta2(A)={w['eta2_A']:.4f}  F({w['df'][0]},{w['df'][1]})={w['F']:.2f}"
              f"  p={w['p']:.3g}  resid SD={w['resid_sd_log10']:.4f} dex")
        print("      median log10 IAE: " + "  ".join(f"{k}={v:+.3f}" for k, v in w["alg_median"].items()))

    print("\n" + "=" * 78)
    print("Budget sensitivity, per cell (optimiser's own objective)")
    print("=" * 78)
    bt = budget_tables(rows)
    report["budget"] = bt
    print(f"  {'budget':>7}{'A1 eta2':>10}{'A1 p':>10}{'F0 eta2':>10}{'F0 p':>10}")
    for budget in BUDGETS:
        a1, f0 = bt[budget]["A1"], bt[budget]["F0"]
        print(f"  {budget:>7}{a1['eta2_A']:>10.3f}{a1['p']:>10.4g}{f0['eta2_A']:>10.3f}{f0['p']:>10.4g}")

    with open(args.out, "w", encoding="utf-8") as fh:
        json.dump(report, fh, ensure_ascii=False, indent=1)
    print(f"\nwritten {args.out}")


if __name__ == "__main__":
    main()
