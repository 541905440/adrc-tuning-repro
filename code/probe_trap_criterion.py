"""判据判决实验：不作为最优的临界条件。

解析判据（J_F0 = (0.6b+0.1)·RMS(u) + 0.3·RMS(err)）：

    u≡0 优于任何跟踪解  <=>  (0.6b+0.1)/(0.3)  >  b/a2p
                        <=>  a2p > b / (2b + 1/3)

b 进入两边，且左边是 2b、右边是 b/a2p，所以抬 b 无法翻转（a2p=3 时无论 b 多大都 trap）。
唯一杠杆是 a2p。b=1/15 时临界 a2p* = 0.0667/0.4667 = 0.1429。

本实验扫 a2p，每水平 200 个 LHS 点（同一批 theta），只问一件事：
    有没有点比 u≡0 更好？翻转发生在哪个 a2p？
预测（先写死）：a2p >= 0.143 全部 trap（frac=0）；a2p <= 0.1 翻转（frac>0）。
"""
import json
import os
import sys

import numpy as np

sys.path.insert(0, os.path.abspath("."))
import adrc_model as M  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
RES = os.path.join(HERE, "results")
B = M.DEF["b"]
W_U_EFF = 0.6 * B + 0.1
RATIO = W_U_EFF / 0.3
A2P_STAR = B / RATIO


def lhs_thetas():
    d = json.load(open(os.path.join(RES, "stage3_fal.json"), encoding="utf-8"))
    return [np.array(p["theta"], float) for p in d["std"]["points"]
            if p.get("J") is not None]


def main():
    ths = lhs_thetas()
    print("LHS 点数 %d，b=%.5f，w_u_eff/w_e=%.4f，临界 a2p*=%.4f"
          % (len(ths), B, RATIO, A2P_STAR))
    levels = [3.0, 2.0, 1.0, 0.5, 0.3, 0.2, 0.1429, 0.1, 0.05]
    out = []
    print("\n%-8s %9s %10s %10s %8s %9s %9s %8s"
          % ("a2p", "b/a2p", "J(u=0)", "min J", "frac<", "p1 J", "med J", "pred"))
    for a2p in levels:
        kw = dict(a2p=a2p)
        r0 = M.simulate(ths[0], zero_control=True, **kw)
        Ju0 = r0["J"]
        Js = []
        for th in ths:
            r = M.simulate(th, **kw)
            if r.get("diverge") or not np.isfinite(r["J"]) or r["J"] >= M.PENALTY * 0.5:
                continue
            Js.append(r["J"])
        Js = np.array(Js, float)
        frac = float(np.mean(Js < Ju0))
        pred = "trap" if a2p >= A2P_STAR else "free"
        print("%-8.4f %9.4f %10.5f %10.5f %8.2f %9.5f %9.5f %8s"
              % (a2p, B / a2p, Ju0, Js.min(), frac, np.percentile(Js, 1),
                 np.median(Js), pred))
        out.append(dict(a2p=a2p, thr=B / a2p, J_u0=Ju0, J_min=float(Js.min()),
                        frac_below=frac, J_p1=float(np.percentile(Js, 1)),
                        J_med=float(np.median(Js)), n=len(Js),
                        ss_u0=float(abs(r0["yend"] - M.DEF["ref_amp"]) / M.DEF["ref_amp"]),
                        pred=pred))
    json.dump(dict(b=B, ratio=RATIO, a2p_star=A2P_STAR, levels=out),
              open(os.path.join(RES, "probe_trap_criterion.json"), "w", encoding="utf-8"),
              ensure_ascii=False, indent=1)
    print("\n已写 results/probe_trap_criterion.json")


if __name__ == "__main__":
    main()
