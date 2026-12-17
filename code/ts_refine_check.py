# -*- coding: utf-8 -*-
"""判据：Stage 1 的失稳是"控制器不稳"还是"离散化伪影"？

发现链条：
  z3' = -β3·fal(e,a2,σ)，线性化斜率 κ2 = σ^(1-a2) 的倒数量级
  u = (u0 - z3)/b0，对象 y'' = … + b0·u
  → z3 → u → y'' 的回路增益恰为 -1（扰动补偿的精确抵消）
  连续域这个抵消精确成立；离散域 u 在步首算、y 在步内推进，差一步时滞
  → 出现刚度 Ts·β3·κ2 的高频模态

MID 参数下 Ts·β3·κ2 = 513，而前向欧拉的稳定边界是 2。
若失稳主要来自此处，则缩短 Ts 应使失稳率大幅下降，而"σ 主导"应减弱。

本脚本取 Stage 1 中**当年失稳**的点，用 Ts/4、Ts/16 重跑。
"""
import json, math, sys, time
import numpy as np

sys.path.insert(0, ".")
import adrc_model as m
import adrc_pipeline as ap

REF = m.DEF["ref_amp"]; T_END = m.DEF["t_end"]; CLIP = m.DEF["clip"]
LAM = 0.05


def one(th, Ts):
    d = m.simulate(th, Ts=Ts)
    if d.get("diverge") or d.get("unstable"):
        return math.inf, None
    return d["iae"] / (REF * T_END) + LAM * d["u"] / CLIP, d


def main():
    S1 = json.load(open("results/stage1_landscape.json", encoding="utf-8"))
    P = S1["points"]
    bad = [p for p in P if not np.isfinite(p["J"])]
    good = [p for p in P if np.isfinite(p["J"])]
    print("Stage 1: 失稳 %d，有限 %d（Ts=%.3g）" % (len(bad), len(good), S1["Ts"]))

    rng = np.random.default_rng(7)
    pick_bad = [bad[i] for i in rng.choice(len(bad), min(12, len(bad)), replace=False)]
    pick_good = [good[i] for i in rng.choice(len(good), min(4, len(good)), replace=False)]

    Ts0 = S1["Ts"]
    scales = [1, 4, 16]
    print("\n%-5s %-6s %-8s" % ("组", "点", "Ts") + "".join("%12s" % "k=Ts0/%d" % s for s in scales))
    rows = []
    t0 = time.time()
    for tag, pts in (("bad", pick_bad), ("good", pick_good)):
        for i, p in enumerate(pts):
            th = np.array(p["theta"])
            line = []
            st = []
            for s in scales:
                Ts = Ts0 / s
                J, d = one(th, Ts)
                ok = np.isfinite(J)
                st.append(bool(ok))
                line.append("%12s" % (("%.4g" % J) if ok else "UNST"))
            # 线性化刚度指标（用当步 Ts 的 κ2 判定）
            w0 = th[2]; a2 = th[7]; sig = th[8]
            k2 = 1.0 / (sig ** (a2 - 1.0))
            stiff = Ts0 * w0 ** 3 * k2
            print("%-5s %-6d %-8.2e" % (tag, i, Ts0) + "".join(line)
                  + "   Ts*β3κ2=%.0f" % stiff)
            rows.append(dict(tag=tag, i=i, theta=list(map(float, th)),
                             ok=[bool(x) for x in st], stiff=float(stiff)))
    print("\n用时 %.0f s" % (time.time() - t0))

    nb = [r for r in rows if r["tag"] == "bad"]
    rec = sum(1 for r in nb if r["ok"][-1])
    print("\n" + "=" * 74)
    print("原失稳点 %d 个，Ts 缩到 1/16 后恢复稳定：%d 个 (%.0f%%)"
          % (len(nb), rec, 100.0 * rec / max(len(nb), 1)))
    ng = [r for r in rows if r["tag"] == "good"]
    keep = sum(1 for r in ng if all(r["ok"]))
    print("原稳定点 %d 个，三种步长下都稳定：%d 个" % (len(ng), keep))
    print("\n判定：")
    if rec >= 0.6 * len(nb):
        print("  → 多数『失稳』是**离散化伪影**（Ts 缩小即消失），不是控制器失稳。")
        print("  → Stage 1/Stage 2 中一切以『失稳率』为口径的结论需重做。")
    else:
        print("  → 缩小步长不能救回多数点，失稳主要来自控制器本身。")
    json.dump(rows, open("results/ts_refine_check.json", "w", encoding="utf-8"),
              ensure_ascii=False, indent=1)


if __name__ == "__main__":
    main()
