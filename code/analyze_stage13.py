# -*- coding: utf-8 -*-
"""analyze_stage13.py — 对称对照：宽臂（box=变量边界）对 gdr_clip（box=硬投影，无罚项）"""
import json
import math
import os

import numpy as np
from scipy.stats import wilcoxon

HERE = os.path.dirname(os.path.abspath(__file__))
R = os.path.join(HERE, "..", "results")
ALGS = ["OCO", "PSO", "DE", "GWO", "HHO"]


def load(f):
    if f.endswith(".jsonl"):
        return [json.loads(l) for l in open(os.path.join(R, f), encoding="utf-8") if l.strip()]
    d = json.load(open(os.path.join(R, f), encoding="utf-8"))
    return d["rows"] if isinstance(d, dict) and "rows" in d else d


def keyed(rows, layer=None, arm=None, plant=None):
    out = {}
    for r in rows:
        if r.get("err") or r.get("J_ext") is None or not math.isfinite(r["J_ext"]):
            continue
        if layer is not None and r.get("layer") != layer:
            continue
        if arm is not None and r.get("arm") != arm:
            continue
        if plant is not None and r.get("plant") != plant:
            continue
        out[(r["alg"], r["seed"])] = r["J_ext"]
    return out


def paired(a, b):
    ks = sorted(set(a) & set(b))
    lg = np.array([math.log10(a[k] / b[k]) for k in ks])
    rat = 10 ** lg
    p = float(wilcoxon(lg, zero_method="wilcox").pvalue)
    per_alg = {}
    for al in ALGS:
        idx = [i for i, k in enumerate(ks) if k[0] == al]
        if not idx:
            continue
        dd = lg[idx]
        if np.all(np.abs(dd) < 1e-15):
            pa = float("nan")
        else:
            try:
                pa = float(wilcoxon(dd).pvalue)
            except Exception:
                pa = float("nan")
        per_alg[al] = dict(n=len(idx), n_better=int((dd > 0).sum()),
                           median_ratio=float(np.median(rat[idx])), p=pa)
    seeds = sorted({k[1] for k in ks})
    sd = np.array([np.mean([math.log10(a[(al, s)] / b[(al, s)]) for al in ALGS
                            if (al, s) in a and (al, s) in b]) for s in seeds])
    return dict(n=len(ks), median_ratio=float(np.median(rat)), median_log10=float(np.median(lg)),
                n_better=int((rat > 1).sum()), p=p, per_alg=per_alg,
                seed_better=int((sd > 0).sum()), p_seed=float(wilcoxon(sd).pvalue))


def stats(d):
    lg = np.array([math.log10(v) for v in d.values()])
    by = {}
    for (alg, seed), v in d.items():
        by.setdefault(alg, []).append(math.log10(v))
    grand = lg.mean()
    ssb = sum(len(v) * (np.mean(v) - grand) ** 2 for v in by.values())
    sst = float(((lg - grand) ** 2).sum())
    meds = {a: float(np.median(v)) for a, v in by.items()}
    return dict(n=len(lg), median_log10=float(np.median(lg)),
                iqr=float(np.percentile(lg, 75) - np.percentile(lg, 25)),
                span=float(10 ** (max(meds.values()) - min(meds.values()))),
                eta2=float(ssb / sst))


def main():
    s13 = load("stage13_matched_clip.json") if os.path.exists(os.path.join(R, "stage13_matched_clip.json")) else None
    rows13 = s13 if s13 else load("stage13_rows.jsonl")
    rows13 = [r for r in rows13 if not r.get("err") and r.get("logJ") is not None]
    A6 = load("stage6_gdr.json")
    B7 = load("stage7_plant2.json")
    out = {}
    for plant, wide_rows in (("A", (A6, "wide")), ("B", (B7, "wide"))):
        clip = keyed(rows13, arm="gdr_clip", plant=plant)
        if not clip:
            continue
        wide = keyed(wide_rows[0], layer=wide_rows[1])
        gdr2 = keyed(A6 if plant == "A" else B7, layer="gdr2")
        res = dict(clip_stats=stats(clip), wide_stats=stats(wide),
                   wide_vs_clip=paired(wide, clip), gdr2_vs_clip=paired(gdr2, clip),
                   clip_frac=[r["clip_frac"] for r in rows13 if r.get("plant") == plant],
                   feas=[r["feasible"] for r in rows13 if r.get("plant") == plant])
        out[plant] = res
        print("== plant", plant, "n clip", len(clip))
        print("  wide stats", {k: round(v, 4) for k, v in res["wide_stats"].items()})
        print("  clip stats", {k: round(v, 4) for k, v in res["clip_stats"].items()})
        print("  mean clip_frac %.3f  feas %d/%d" % (np.mean(res["clip_frac"]), sum(res["feas"]), len(res["feas"])))
        for tag in ("wide_vs_clip", "gdr2_vs_clip"):
            x = res[tag]
            print("  %-14s med %.4f better %d/%d p %.3g | seeds %d/%d p %.3g" %
                  (tag, x["median_ratio"], x["n_better"], x["n"], x["p"],
                   x["seed_better"], 12, x["p_seed"]))
            print("     per alg", {k: (v["n_better"], round(v["p"], 5)) for k, v in x["per_alg"].items()})
    with open(os.path.join(R, "stage13_analysis.json"), "w", encoding="utf-8") as fh:
        json.dump({k: {kk: vv for kk, vv in v.items()} for k, v in out.items()}, fh,
                  ensure_ascii=False, indent=1)
    print("saved stage13_analysis.json")


if __name__ == "__main__":
    main()
