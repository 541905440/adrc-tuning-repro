# -*- coding: utf-8 -*-
"""Stage 10 分析：2×2 通道因子。"""
import json
import os
import numpy as np
from scipy.stats import wilcoxon

HERE = os.path.dirname(os.path.abspath(__file__))
R = os.path.join(HERE, "results")


def load(path, layer):
    d = json.load(open(path, encoding="utf-8"))
    return {(r["alg"], r["seed"]): r["logJ"] for r in d["rows"]
            if r.get("layer") == layer and not r.get("err") and r.get("logJ") is not None}


def s10():
    d = json.load(open(os.path.join(R, "stage10_channel_factorial.json"), encoding="utf-8"))
    out = {}
    for r in d["rows"]:
        if r.get("logJ") is None or r.get("err"):
            continue
        out[(r["plant"], r["r1"], r["r2"], r["alg"], r["seed"])] = r["logJ"]
    return d, out


def diff(a, b, keys):
    da = np.array([a[k] for k in keys])
    db = np.array([b[k] for k in keys])
    d = db - da
    p = float(wilcoxon(db, da)[1]) if np.any(d != 0) else 1.0
    return float(np.median(d)), p, int((d < 0).sum()), int((d > 0).sum())


def main():
    doc, S = s10()
    for plant in doc["plants"]:
        w = load(os.path.join(R, "stage6_gdr.json" if plant == "A" else "stage7_plant2.json"), "wide")
        g = load(os.path.join(R, "stage6_gdr2.json" if plant == "A" else "stage7_plant2.json"), "gdr2")
        cells = [(r1, r2) for (p, r1, r2, a, s) in S if p == plant]
        cells = sorted(set(cells))
        print("=" * 78)
        print("Plant %s   E(ρ1,ρ2) 相对 wide（逐配对，负=更好）" % plant)
        print("=" * 78)
        E = {}
        for (r1, r2) in cells:
            cur = {(a, s): v for (p, x1, x2, a, s), v in S.items()
                   if p == plant and x1 == r1 and x2 == r2}
            keys = sorted(set(cur) & set(w))
            med, p, nb, nw = diff(w, cur, keys)
            E[(r1, r2)] = (med, cur, keys)
            print("  (%.0f,%.0f) n=%2d  E=%+.4f  (%.3fx)  p=%.2e  %d/%d"
                  % (r1, r2, len(keys), med, 10 ** (-med), p, nb, nw))
        med11, cur11, k11 = E.get((1.0, 1.0), (None, None, None))
        if med11 is None:
            keys = sorted(set(g) & set(w))
            med11 = np.median([g[k] - w[k] for k in keys])
            cur11, k11 = g, keys
            print("  (1,1) 用已有 gdr2：E=%+.4f (%.3fx)" % (med11, 10 ** (-med11)))
        print("\n  相对 (1,1) 的兑现比例：")
        for (r1, r2) in cells:
            if (r1, r2) == (1.0, 1.0):
                continue
            med = E[(r1, r2)][0]
            print("    (%g,%g)  E=%+.4f  = E(1,1) 的 %.0f%%" % (r1, r2, med, 100 * med / med11))

        print("\n  与 (1,1) 直接配对比较（负=该格更好，正=更差）：")
        for (r1, r2) in cells:
            if (r1, r2) == (1.0, 1.0):
                continue
            cur = E[(r1, r2)][1]
            kk = sorted(set(cur) & set(cur11))
            m, p, nb, nw = diff(cur11, cur, kk)
            print("    (%g,%g) vs (1,1)：%+.4f  p=%.2e  %d/%d" % (r1, r2, m, p, nb, nw))

        print("\n  分算法 E：")
        print("    %-4s %12s %12s %12s" % ("alg", "cell", "", ""))
        for (r1, r2) in cells + ([(1.0, 1.0)] if (1.0, 1.0) not in cells else []):
            cur = E[(r1, r2)][1] if (r1, r2) in E else cur11
            line = "    (%g,%g)" % (r1, r2)
            for alg in ("OCO", "PSO", "DE", "GWO", "HHO"):
                kk = [k for k in sorted(cur) if k[0] == alg and k in w]
                line += "  %s %+.4f" % (alg, np.median([cur[k] - w[k] for k in kk]) if kk else float("nan"))
            print(line)


if __name__ == "__main__":
    main()
