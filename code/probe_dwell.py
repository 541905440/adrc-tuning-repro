# -*- coding: utf-8 -*-
"""
probe_dwell.py — §5.3 的条件是实测的：响应有多少时间待在 fal 的线性区里
=====================================================================
§5.3 需要一个机制解释：为什么增益坐标在 Plant A 上把 a1/a2 的显著性几乎抹平，
在 Plant B 上只抹掉约三分之二。候选解释是 κ=δ^(a−1) 只线性化 |e|≤δ 的小误差区，
|e|>δ 时 fal 的增量增益仍显含 a。这里不去论证，直接测：

对同一批 200 个 LHS 点、两个对象，各跑一次闭环，统计
    f_in  = 抽样步中 |e1| ≤ δ 的比例（fal 处于线性区）
其中 e1 = v1 − z1 是 fal 的真正输入（ESO 误差），δ 是该点自己的 sigma。
若 f_in(A) 明显高于 f_in(B)，机制就被数据支持；若相近，机制不成立，
正文必须把解释降级为假设。

用法
    python probe_dwell.py
输出
    results/probe_dwell.json + 屏幕摘要
"""
import json
import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import adrc_model as m      # noqa: E402
import adrc_pipeline as ap  # noqa: E402

N, SEED = 200, 2026
PLANT_B = dict(a1p=5.6569, a2p=8.0, b=0.2)


def lhs(n, dim, rng):
    cut = (np.arange(n)[:, None] + rng.random((n, dim))) / n
    for j in range(dim):
        rng.shuffle(cut[:, j])
    return cut


def measure(X, tag, **plant):
    f_in, f_in2, n_div = [], [], 0
    for x in X:
        th = ap.decode(x)
        d = m.simulate(th, fal_mode="std", keep_e=True, **plant)
        if d.get("diverge") or d.get("unstable"):
            n_div += 1
            continue
        e = np.array(d["e_trace"], dtype=float)
        if not e.size:
            continue
        delta = float(th[8])
        f_in.append(float((np.abs(e[:, 0]) <= delta).mean()))
        f_in2.append(float((np.abs(e[:, 1]) <= delta).mean()))
    return dict(tag=tag, n_ok=len(f_in), n_div=n_div,
                f_in_e1=float(np.median(f_in)) if f_in else float("nan"),
                f_in_e2=float(np.median(f_in2)) if f_in2 else float("nan"),
                f_in_e1_q25=float(np.quantile(f_in, 0.25)) if f_in else float("nan"),
                f_in_e1_q75=float(np.quantile(f_in, 0.75)) if f_in else float("nan"))


def main():
    rng = np.random.default_rng(SEED)
    X = lhs(N, m.DIM, rng)

    print("统计 |e1| ≤ δ 的抽样步占比（δ 取该点自身的 sigma，e1=v1−z1）\n")
    a = measure(X, "A", **{})
    print("Plant A  n=%d  div=%d  f_in(e1) 中位=%.3f  IQR=[%.3f, %.3f]  f_in(e2)=%.3f"
          % (a["n_ok"], a["n_div"], a["f_in_e1"], a["f_in_e1_q25"], a["f_in_e1_q75"], a["f_in_e2"]))
    b = measure(X, "B", **PLANT_B)
    print("Plant B  n=%d  div=%d  f_in(e1) 中位=%.3f  IQR=[%.3f, %.3f]  f_in(e2)=%.3f"
          % (b["n_ok"], b["n_div"], b["f_in_e1"], b["f_in_e1_q25"], b["f_in_e1_q75"], b["f_in_e2"]))

    with open(os.path.join(HERE, "results", "probe_dwell.json"), "w", encoding="utf-8") as fh:
        json.dump(dict(plantA=a, plantB=b, plantB_spec=PLANT_B), fh,
                  ensure_ascii=False, indent=1)
    print("\n已写入 results/probe_dwell.json")


if __name__ == "__main__":
    main()
