# -*- coding: utf-8 -*-
"""Stage 9 分析：耦合剂量曲线 E(ρ) 与线性预测。"""
import json
import os
import numpy as np
from scipy.stats import wilcoxon

HERE = os.path.dirname(os.path.abspath(__file__))
R = os.path.join(HERE, "results")


def refs():
    out = {}
    for plant, fw, fg in (("A", "stage6_gdr.json", "stage6_gdr2.json"),
                          ("B", "stage7_plant2.json", "stage7_plant2.json")):
        for tag, fn, layer in (("wide", fw, "wide"), ("gdr2", fg, "gdr2")):
            d = json.load(open(os.path.join(R, fn), encoding="utf-8"))
            for r in d["rows"]:
                if r.get("layer") == layer and not r.get("err") and r.get("logJ") is not None:
                    out[(plant, tag, r["alg"], r["seed"])] = r["logJ"]
    return out


def s9():
    p = os.path.join(R, "stage9_coupling_dose.json")
    d = json.load(open(p, encoding="utf-8"))
    out = {}
    for r in d["rows"]:
        if r.get("logJ") is None or r.get("err"):
            continue
        out[(r["plant"], round(r["rho"], 6), r["alg"], r["seed"])] = r["logJ"]
    return d, out


def pmed(a, b, keys):
    da = np.array([a[k] for k in keys])
    db = np.array([b[k] for k in keys])
    d = db - da
    p = float(wilcoxon(db, da)[1]) if np.any(d != 0) else 1.0
    return float(np.median(d)), p, int((d < 0).sum()), int((d > 0).sum())


def main():
    REF = refs()
    doc, S = s9()
    print("=" * 80)
    print("耦合剂量曲线  E(ρ) = 中位 log10 IAE(ρ) − 中位 log10 IAE(ρ=0)")
    print("=" * 80)
    for plant in doc["plants"]:
        w = {k[2:]: v for k, v in REF.items() if k[0] == plant and k[1] == "wide"}
        g1 = {k[2:]: v for k, v in REF.items() if k[0] == plant and k[1] == "gdr2"}
        print(f"\n-- Plant {plant}")
        base = {k[2:]: v for k, v in S.items() if k[0] == plant and k[1] == 0.0}
        # ρ=0 的参照：优先用 stage9 自带（若跑了），否则用 stage6/7 的 wide
        ref0 = base if base else w
        print(f"   ρ=0 参照：{'stage9 自带' if base else 'stage6/7 wide'}  n={len(ref0)}")
        for rho in sorted({k[1] for k in S if k[0] == plant}):
            cur = {k[2:]: v for k, v in S.items() if k[0] == plant and k[1] == rho}
            keys = sorted(set(cur) & set(ref0))
            med, p, nb, nw = pmed(ref0, cur, keys)
            print(f"   ρ={rho:<4} n={len(keys):2d}  E={med:+.4f}  ({10 ** (-med):.3f}x)  "
                  f"p={p:.2e}  更好/更差 {nb}/{nw}")
        keys = sorted(set(g1) & set(ref0))
        med1, p1, nb1, nw1 = pmed(ref0, g1, keys)
        print(f"   ρ=1 参照（stage6/7 gdr2）n={len(keys):2d}  E={med1:+.4f}  "
              f"({10 ** (-med1):.3f}x)  p={p1:.2e}  {nb1}/{nw1}")

        # 线性预测：E(0.5) 应 ≈ 0.5·E(1)
        for rho in sorted({k[1] for k in S if k[0] == plant and 0 < k[1] < 1}):
            cur = {k[2:]: v for k, v in S.items() if k[0] == plant and k[1] == rho}
            kk = sorted(set(cur) & set(ref0) & set(g1))
            e_half = np.array([cur[k] - ref0[k] for k in kk])
            e_full = np.array([g1[k] - ref0[k] for k in kk])
            print(f"   逐配对：median E(ρ={rho})={np.median(e_half):+.4f}  "
                  f"预测 0.5·E(1)={0.5 * np.median(e_full):+.4f}  "
                  f"实测比例={np.median(e_half) / np.median(e_full):.2f}")
            # ρ 与 ρ=1 直接配对比较
            m, p, nb, nw = pmed(g1, cur, kk)
            print(f"   ρ={rho} vs ρ=1：中位 {m:+.4f}  p={p:.2e}  {nb}/{nw}（负=ρ={rho} 更差）")

    print("\n" + "=" * 80)
    print("分算法 E(ρ)（相对 ρ=0）")
    print("=" * 80)
    for plant in doc["plants"]:
        w = {k[2:]: v for k, v in REF.items() if k[0] == plant and k[1] == "wide"}
        for alg in ("OCO", "PSO", "DE", "GWO", "HHO"):
            line = f"  {plant} {alg:4s}"
            for rho in sorted({k[1] for k in S if k[0] == plant}):
                cur = {k[2:]: v for k, v in S.items() if k[0] == plant and k[1] == rho}
                kk = [k for k in sorted(cur) if k[0] == alg and k in w]
                if kk:
                    line += f"  ρ={rho}: {np.median([cur[k] - w[k] for k in kk]):+.4f}"
            print(line)


if __name__ == "__main__":
    main()
