# -*- coding: utf-8 -*-
"""Stage 8: delta mediation analysis.

Compares, per plant:
  (a) original arms   wide -> gdr2   (delta free)
  (b) stage8 arms     wide_fix -> gdr2_fix (delta pinned at sigma*)
Pairs by (alg, seed).  Reports paired median diff, Wilcoxon, and the
fraction of the original effect that survives when delta is pinned.
"""
import json
import numpy as np
from scipy.stats import wilcoxon

R = "results"


def rows(path, layers):
    d = json.load(open(path, encoding="utf-8"))
    out = {}
    for r in d["rows"]:
        if r.get("layer") not in layers:
            continue
        if r.get("logJ") is None or r.get("err"):
            continue
        out[(r["alg"], r["seed"])] = r
    return out


def paired(a, b, label):
    keys = sorted(set(a) & set(b))
    da = np.array([a[k]["logJ"] for k in keys])
    db = np.array([b[k]["logJ"] for k in keys])
    diff = db - da                      # negative = b better (lower log10 IAE)
    med = float(np.median(diff))
    try:
        stat, p = wilcoxon(db, da)
        p = float(p)
    except Exception:
        stat, p = float("nan"), float("nan")
    return dict(label=label, n=len(keys), med_diff=med, ratio=10 ** (-med),
                stat=float(stat), p=p,
                n_better=int((diff < 0).sum()), n_worse=int((diff > 0).sum()),
                keys=keys, diff=diff)


def load_all():
    A_old = rows(f"{R}/stage6_gdr.json", {"wide"})
    B_old = rows(f"{R}/stage7_plant2.json", {"wide"})
    A_g2 = rows(f"{R}/stage6_gdr2.json", {"gdr2"})
    B_g2 = rows(f"{R}/stage7_plant2.json", {"gdr2"})
    s8 = {}
    for r in json.load(open(f"{R}/stage8_delta_mediation.json", encoding="utf-8"))["rows"]:
        if r.get("logJ") is None or r.get("err"):
            continue
        s8.setdefault((r["plant"], r["arm"]), {})[(r["alg"], r["seed"])] = r
    return dict(A_old=A_old, B_old=B_old, A_g2=A_g2, B_g2=B_g2, s8=s8)


def main():
    D = load_all()
    L = []
    print("=" * 78)
    print("Stage 8  delta mediation")
    print("=" * 78)

    res = {}
    for plant in ("A", "B"):
        old_w = D[f"{plant}_old"]
        old_g = D[f"{plant}_g2"]
        fix_w = D["s8"][(plant, "wide_fix")]
        fix_g = D["s8"][(plant, "gdr2_fix")]

        p_old = paired(old_w, old_g, "original wide->gdr2")
        p_fix = paired(fix_w, fix_g, "stage8 wide_fix->gdr2_fix")
        p_pin_w = paired(old_w, fix_w, "wide -> wide_fix")
        p_pin_g = paired(old_g, fix_g, "gdr2 -> gdr2_fix")
        res[plant] = dict(orig=p_old, fix=p_fix, pin_wide=p_pin_w, pin_gdr=p_pin_g)

        med_w_old = float(np.median([r["logJ"] for r in old_w.values()]))
        med_w_fix = float(np.median([r["logJ"] for r in fix_w.values()]))
        med_g_old = float(np.median([r["logJ"] for r in old_g.values()]))
        med_g_fix = float(np.median([r["logJ"] for r in fix_g.values()]))

        print(f"\n-- Plant {plant} --")
        print(f"  median log10 IAE: wide {med_w_old:+.4f} | wide_fix {med_w_fix:+.4f} | "
              f"gdr2 {med_g_old:+.4f} | gdr2_fix {med_g_fix:+.4f}")
        for k in ("orig", "fix", "pin_wide", "pin_gdr"):
            q = res[plant][k]
            print(f"  {q['label']:<28s} n={q['n']:2d} med diff {q['med_diff']:+.4f} "
                  f"({q['ratio']:.3f}x)  p={q['p']:.2e}  better/worse {q['n_better']}/{q['n_worse']}")

        # fraction of the original gain that survives with delta pinned
        surv = p_fix["med_diff"] / p_old["med_diff"] if p_old["med_diff"] else float("nan")
        print(f"  -> fraction of original effect surviving: {surv * 100:.1f}%  "
              f"(delta attributed: {(1 - surv) * 100:.1f}%)")

    # per-alg picture
    print("\n" + "=" * 78)
    print("Per-algorithm medians, stage8 (delta pinned)")
    print("=" * 78)
    S = json.load(open(f"{R}/stage8_delta_mediation.json", encoding="utf-8"))["summary"]
    algs = ["OCO", "PSO", "DE", "GWO", "HHO"]
    print(f"{'plant':6s} {'arm':10s} " + " ".join(f"{a:>8s}" for a in algs))
    for plant in ("A", "B"):
        for arm in ("wide_fix", "gdr2_fix"):
            s = S[f"{plant}|{arm}"]
            print(f"{plant:6s} {arm:10s} " + " ".join(f"{s['per_alg'][a]:+8.3f}" for a in algs))

    # delta / a1 medians
    print("\nmedian delta and a1 by arm")
    for plant in ("A", "B"):
        for arm in ("wide_fix", "gdr2_fix"):
            s = S[f"{plant}|{arm}"]
            print(f"  {plant}|{arm:10s} delta={s['sigma_med']:.4f}  a1={s['a1_med']:.3f}")

    json.dump({k: {kk: {x: vv[x] for x in ("label", "n", "med_diff", "ratio", "stat", "p",
                                          "n_better", "n_worse")}
                   for kk, vv in v.items()}
               for k, v in res.items()},
              open(f"{R}/stage8_analysis.json", "w", encoding="utf-8"), indent=1)


if __name__ == "__main__":
    main()
