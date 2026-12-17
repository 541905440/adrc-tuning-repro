# -*- coding: utf-8 -*-
"""机制验证：固定 fal 形状参数后，只搜增益是否等价于 9 维全搜？

依据 Stage 1 的发现：真实前向增益是 b × fal_gain(a,σ)，fal_gain 跨 20 倍，
故"只调 b 不动 (a,σ)"是在被随机缩放的坐标系里搜索。

三个条件、同策略同预算：
  A  9 维全自由
  B  固定 (a1,a2,σ) 在安全区最优点  —— 若 B ≈ A，说明 fal 参数可当结构常数先定
  C  固定 (a1,a2,σ) 在坏点（a 小 σ 小，fal_gain≈23）—— 对照，排除"维度低就好"

策略（三条件完全一致，保证可比）：
  阶段 1：LHS 采样 budget//2 点
  阶段 2：取最优 5 点，各做 budget//10 次高斯扰动（σ=0.08，边界反射）

输出 results/stage2_dimtest.jsonl
"""
import argparse, json, math, os, sys, time
import numpy as np

sys.path.insert(0, ".")
import adrc_model as m
import adrc_pipeline as ap

REF = m.DEF["ref_amp"]; T_END = m.DEF["t_end"]; CLIP = m.DEF["clip"]
LAM = 0.05
N_EVAL = [0]


def fitness(th, Ts):
    N_EVAL[0] += 1
    d = m.simulate(th, Ts=Ts)
    if d.get("diverge") or d.get("unstable"):
        return math.inf
    return d["iae"] / (REF * T_END) + LAM * d["u"] / CLIP


def lhs(n, dim, rng):
    cut = (np.arange(n)[:, None] + rng.random((n, dim))) / n
    for j in range(dim):
        rng.shuffle(cut[:, j])
    return cut


def run(fixed, budget, rng, Ts, tag):
    """fixed: dict{index: value}；其余维在 [0,1] 自由。"""
    free = [j for j in range(m.DIM) if j not in fixed]

    def decode_unit(u):
        x = np.empty(m.DIM)
        for j, v in fixed.items():
            x[j] = v
        x[free] = u
        return x

    seen = []
    n1 = budget // 2
    U = lhs(n1, len(free), rng)
    for u in U:
        x = decode_unit(u)
        seen.append((fitness(ap.decode(x), Ts), x))
    seen.sort(key=lambda t: t[0])

    n2 = budget - n1
    per = max(1, n2 // 5)
    for k in range(5):
        bestJ, bestX = seen[k]
        for _ in range(per):
            x = bestX.copy()
            step = rng.normal(0, 0.08, len(free))
            for t, j in enumerate(free):
                x[j] = min(1.0, max(0.0, x[j] + step[t]))
            J = fitness(ap.decode(x), Ts)
            seen.append((J, x))
        seen.sort(key=lambda t: t[0])
    best = min(seen, key=lambda t: t[0])
    return best[0], best[1], sum(1 for s in seen if not np.isfinite(s[0]))


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--seeds", type=int, default=3)
    p.add_argument("--budget", type=int, default=100)
    p.add_argument("--Ts", type=float, default=m.DEF["Ts"])
    p.add_argument("--out", default="results/stage2_dimtest.jsonl")
    a = p.parse_args()

    names = [q[0] for q in m.PARAM_SPEC]
    ia1, ia2, isg = names.index("a1"), names.index("a2"), names.index("sigma")

    # 安全区最优（来自 Stage 1）
    S1 = json.load(open("results/stage1_landscape.json", encoding="utf-8"))
    bt = S1["best_theta"]
    good = {ia1: bt[ia1], ia2: bt[ia2], isg: bt[isg]}
    bad = {ia1: 0.35, ia2: 1.1, isg: 0.03}   # 低端：fal_gain ≈ 20+

    def to_unit(v, j):
        lo, hi = m.PARAM_SPEC[j][1], m.PARAM_SPEC[j][2]
        return (v - lo) / (hi - lo)

    good_u = {j: to_unit(v, j) for j, v in good.items()}
    bad_u = {j: to_unit(v, j) for j, v in bad.items()}

    print("安全区固定值（物理）: " + ", ".join("%s=%.4g" % (names[j], v)
                                              for j, v in good.items()))
    print("坏点固定值（物理）  : " + ", ".join("%s=%.4g" % (names[j], v)
                                              for j, v in bad.items()))
    print("预算 %d 次/条件，%d 种子，Ts=%.3g\n" % (a.budget, a.seeds, a.Ts))

    conds = [("A_9d_free", {}), ("B_fix_good", good_u), ("C_fix_bad", bad_u)]
    fh = open(a.out, "w", encoding="utf-8")
    t0 = time.time()
    for si in range(a.seeds):
        for tag, fixed in conds:
            rng = np.random.default_rng(1000 + si)
            N_EVAL[0] = 0
            ta = time.time()
            J, x, nun = run(fixed, a.budget, rng, a.Ts, tag)
            rec = dict(cond=tag, seed=si, budget=a.budget, J=J,
                       n_unstable=nun, theta=list(map(float, ap.decode(x))),
                       n_eval=N_EVAL[0], sec=round(time.time() - ta, 1))
            fh.write(json.dumps(rec, ensure_ascii=False) + "\n"); fh.flush()
            print("  seed=%-2d %-11s J=%.6g  失稳采样=%d  用时=%.0fs"
                  % (si, tag, J, nun, time.time() - ta))
    fh.close()

    # 汇总
    import collections
    rows = [json.loads(l) for l in open(a.out, encoding="utf-8")]
    print("\n" + "=" * 70)
    print("汇总（中位数，越小越好）")
    for tag, _ in conds:
        v = [r["J"] for r in rows if r["cond"] == tag and np.isfinite(r["J"])]
        if v:
            print("  %-11s n=%d  中位 J=%.6g  min=%.6g" % (tag, len(v), np.median(v), min(v)))
    print("\n若 B ≈ A 且 C 明显更差 → 『fal 参数可先定、再调增益』成立")
    print("若 B ≈ C 或 C ≈ A      → 机制解释不成立，须撤回")
    print("总用时 %.0f s" % (time.time() - t0))


if __name__ == "__main__":
    main()
