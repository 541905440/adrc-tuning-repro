# -*- coding: utf-8 -*-
"""audit_stage13.py — 用 stage13 结果复算正文/附录引用的每个数字。"""
import json
import math
import os
import io
import numpy as np
from scipy.stats import wilcoxon

HERE = os.path.dirname(os.path.abspath(__file__))
R = os.path.join(HERE, "..", "results")
ALGS = ["OCO", "PSO", "DE", "GWO", "HHO"]


def load(f):
    d = json.load(open(os.path.join(R, f), encoding="utf-8"))
    return d["rows"] if isinstance(d, dict) and "rows" in d else d


def keyed(rows, layer=None, plant=None):
    out = {}
    for r in rows:
        if r.get("err") or r.get("J_ext") is None or not math.isfinite(r["J_ext"]):
            continue
        if layer is not None and r.get("layer") != layer:
            continue
        if plant is not None and r.get("plant") != plant:
            continue
        out[(r["alg"], r["seed"])] = r["J_ext"]
    return out


def comp(a, b):
    ks = sorted(set(a) & set(b))
    d = np.array([math.log10(a[k] / b[k]) for k in ks])
    p = float(wilcoxon(d).pvalue)
    sd = np.array([np.mean([math.log10(a[(al, s)] / b[(al, s)]) for al in ALGS]) for s in range(12)])
    return dict(med=float(np.median(10 ** d)), p=p, first_better=int((d < 0).sum()),
                seed_first_better=int((sd < 0).sum()), p_seed=float(wilcoxon(sd).pvalue))


ms = io.open(os.path.join(HERE, "..", "paper",
                          "manuscript_TIMC.md"), encoding="utf-8").read()
s4 = io.open(os.path.join(HERE, "..", "paper",
                          "Supplementary_S4_second_plant.md"), encoding="utf-8").read()

rows = load("stage13_matched_clip.json")
assert len({(r["plant"], r["alg"], r["seed"]) for r in rows}) == 120
A6 = load("stage6_gdr.json")
B7 = load("stage7_plant2.json")
s11 = json.load(open(os.path.join(R, "stage11_matched_set.json"), encoding="utf-8"))["rows"]

res = {}
for p in "AB":
    clip = keyed(rows, plant=p)
    wide = keyed(A6 if p == "A" else B7, layer="wide")
    box = keyed(s11, plant=p)
    lj = np.array([math.log10(v) for v in clip.values()])
    by = {al: [math.log10(clip[k]) for k in clip if k[0] == al] for al in ALGS}
    grand = lj.mean()
    ssb = sum(len(v) * (np.mean(v) - grand) ** 2 for v in by.values())
    res[p] = dict(
        n=len(clip),
        med=float(np.median(lj)),
        iqr=float(np.percentile(lj, 75) - np.percentile(lj, 25)),
        span=float(10 ** (max(np.median(v) for v in by.values()) -
                           min(np.median(v) for v in by.values()))),
        eta2=float(ssb / ((lj - grand) ** 2).sum()),
        clipfrac=float(np.mean([r["clip_frac"] for r in rows if r["plant"] == p])),
        wide_over_clip=comp(wide, clip),
        box_over_clip=comp(box, clip),
    )

ok, fail = 0, 0
def chk(name, cond, shown):
    global ok, fail
    if cond:
        ok += 1
    else:
        fail += 1
        print("CHECK", name, shown)

r = res["A"]
chk("A median", "−3.843" in ms, r["med"])
chk("A iqr", abs(r["iqr"] - 0.028) < 5e-4 and "0.028" in ms, r["iqr"])
chk("A span", "1.07×" in ms, r["span"])
chk("A eta2", "0.346" in ms, r["eta2"])
chk("A clipfrac", "92.6%" in s4, r["clipfrac"])
w = r["wide_over_clip"]
chk("A wide/clip med", "0.991" in ms and abs(w["med"] - 0.9913) < 5e-4, w["med"])
chk("A wide/clip p", "0.041" in ms and abs(w["p"] - 0.0414) < 5e-4, w["p"])
chk("A wide/clip better", w["first_better"] == 38, w["first_better"])
chk("A seed", w["seed_first_better"] == 8 and "8/12" in s4, w["seed_first_better"])
b = r["box_over_clip"]
chk("A box/clip med", "1.067" in ms and abs(b["med"] - 1.0670) < 5e-4, b["med"])
chk("A box/clip p", "6.9×10⁻⁹" in ms and abs(b["p"] - 6.89e-9) / 6.89e-9 < 0.02, b["p"])
chk("A box/clip better", int((1 - b["first_better"] / 60) * 60 + 0.5) >= 0 and (60 - b["first_better"]) == 51, b["first_better"])

r = res["B"]
chk("B median", "−3.833" in ms, r["med"])
chk("B iqr", abs(r["iqr"] - 0.026) < 5e-4 and "0.026" in s4, r["iqr"])
chk("B span", "1.07×" in ms, r["span"])
chk("B eta2", "0.135" in ms, r["eta2"])
chk("B clipfrac", "88.6%" in s4, r["clipfrac"])
w = r["wide_over_clip"]
chk("B wide/clip med", "1.013" in ms and abs(w["med"] - 1.0128) < 5e-4, w["med"])
chk("B wide/clip p", "0.050" in ms and abs(w["p"] - 0.0502) < 5e-4, w["p"])
chk("B wide/clip better", w["first_better"] == 22, w["first_better"])
chk("B seed", w["seed_first_better"] == 5 and "5/12" in s4, w["seed_first_better"])
b = r["box_over_clip"]
chk("B box/clip med", "1.094" in ms and abs(b["med"] - 1.094) < 5e-4, b["med"])
chk("B box/clip p", "9.8×10⁻⁹" in ms and abs(b["p"] - 9.77e-9) / 9.77e-9 < 0.02, b["p"])
chk("B box/clip better", (60 - b["first_better"]) == 53, b["first_better"])

print("stage13 审计：通过 %d，未通过 %d" % (ok, fail))
print(json.dumps(res, ensure_ascii=False, indent=1))
