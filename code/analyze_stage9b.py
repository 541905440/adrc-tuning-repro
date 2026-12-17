# -*- coding: utf-8 -*-
"""Stage 9 附加：分算法比值 + g11 落点。"""
import json
import numpy as np

R = "results"


def load(path, layer):
    d = json.load(open(path, encoding="utf-8"))
    return {(r["alg"], r["seed"]): r for r in d["rows"]
            if r.get("layer") == layer and not r.get("err") and r.get("logJ") is not None}


def s9():
    d = json.load(open("results/stage9_coupling_dose.json", encoding="utf-8"))
    return {(r["plant"], r["alg"], r["seed"]): r for r in d["rows"]
            if not r.get("err") and r.get("logJ") is not None}


S = s9()
GMAX = 315493.0

for plant, fw, fg in (("A", "results/stage6_gdr.json", "results/stage6_gdr2.json"),
                      ("B", "results/stage7_plant2.json", "results/stage7_plant2.json")):
    W, G = load(fw, "wide"), load(fg, "gdr2")
    print("==", plant)
    print("  %-4s %9s %9s %6s | %8s %7s %8s" % ("alg", "E(0.5)", "E(1)", "ratio",
                                                "g11(0.5)", "corner", "a1(0.5)"))
    for alg in ("OCO", "PSO", "DE", "GWO", "HHO"):
        keys = [(a, s) for (a, s) in W if a == alg and (a, s) in G
                and (plant, a, s) in S]
        if not keys:
            continue
        e5 = np.median([S[(plant, a, s)]["logJ"] - W[(a, s)]["logJ"] for a, s in keys])
        e1 = np.median([G[(a, s)]["logJ"] - W[(a, s)]["logJ"] for a, s in keys])
        g = np.array([S[(plant, a, s)]["g11"] for a, s in keys])
        a1 = np.array([S[(plant, a, s)]["theta"][6] for a, s in keys])
        print("  %-4s %+9.4f %+9.4f %6.2f | %8.3g %6.0f%% %8.3f"
              % (alg, e5, e1, e5 / e1 if e1 else float("nan"),
                 np.median(g), 100 * np.mean(g > 0.9 * GMAX), np.median(a1)))

    for tag, src in (("rho=0", W), ("rho=0.5", {(a, s): r for (p, a, s), r in S.items() if p == plant}),
                     ("rho=1", G)):
        g = np.array([r.get("g11", np.nan) for r in src.values()])
        a1 = np.array([r["theta"][6] for r in src.values()])
        b = np.array([r["theta"][3] for r in src.values()])
        if np.all(np.isnan(g)):
            g = b * 0.01 ** (a1 - 1) * 0  # 占位，不打印
        gm = "n/a" if np.all(np.isnan(g)) else "%.3g" % np.median(g)
        cp = "n/a" if np.all(np.isnan(g)) else "%.0f%%" % (100 * np.mean(g > 0.9 * GMAX))
        print("   %-7s g11 %8s  顶部 %5s  a1 med %.3f  b11 med %.4g"
              % (tag, gm, cp, np.median(a1), np.median(b)))
