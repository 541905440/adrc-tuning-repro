"""P1 探针：加权 fitness 的「名义权重 -> 有效权重」映射。

J = 0.6*RMS(acc) + 0.3*RMS(err) + 0.1*RMS(u)
有效份额 s_i = w_i*x_i / J，三者相加为 1。

问题不是「某个点上 6:3:1 变成多少」，而是：
  s_i 是一个数还是一个分布？
  —— 若在 200 个 LHS 点、以及两层最终解上都跨很大，则「权重」不是常数，
      优化器优化的目标在搜索过程中会变。这是命题，不是 remark。
  —— 若在最优附近收窄到名义值附近，命题必须收窄为「只在搜索早期非平稳」。
所以分层报：全部点 / 可行点 / 最好 20 / wide 60 / gdr2 60。
"""
import json
import os
import sys

import numpy as np
from scipy.stats import spearmanr

sys.path.insert(0, os.path.abspath("."))
import adrc_model as M  # noqa: E402

W = np.array([0.6, 0.3, 0.1])
HERE = os.path.dirname(os.path.abspath(__file__))
RES = os.path.join(HERE, "results")


def shares(theta):
    d = M.simulate(theta)
    if d.get("diverge") or d.get("unstable"):
        return None
    a, e, u = d["acc"], d["err"], d["u"]
    J = 0.6 * a + 0.3 * e + 0.1 * u
    if not np.isfinite(J) or J <= 0:
        return None
    x = np.array([a, e, u], float)
    s = W * x / J
    return dict(J=J, x=x, s=s, contrib=W * x)


def load_lhs():
    d = json.load(open(os.path.join(RES, "stage3_fal.json"), encoding="utf-8"))
    pts = [p for p in d["std"]["points"] if p.get("J") is not None]
    return [(np.array(p["theta"], float), p["J"]) for p in pts]


def load_layer(path, layer):
    d = json.load(open(os.path.join(RES, path), encoding="utf-8"))
    out = []
    for r in d["rows"]:
        if r.get("layer") == layer and not r.get("err") and r.get("logJ") is not None:
            out.append(np.array(r["theta"], float))
    return out


def summarise(name, rows):
    S = np.array([r["s"] for r in rows])
    J = np.array([r["J"] for r in rows])
    print("\n== %s  n=%d" % (name, len(rows)))
    print("   %-6s %8s %8s %8s %8s %8s %8s %8s"
          % ("", "min", "p10", "p50", "p90", "max", "max/min", "vs 名义"))
    nom = W
    for i, tag in enumerate(("acc", "err", "u")):
        c = S[:, i]
        print("   %-6s %8.4f %8.4f %8.4f %8.4f %8.4f %8.1f %8.1fx"
              % (tag, c.min(), np.percentile(c, 10), np.median(c),
                 np.percentile(c, 90), c.max(),
                 c.max() / max(c.min(), 1e-12), np.median(c) / nom[i]))
    # 哪一项支配
    dom = np.argmax(S, axis=1)
    print("   支配项计数: acc=%d err=%d u=%d" % ((dom == 0).sum(), (dom == 1).sum(), (dom == 2).sum()))
    # 与 J 的秩相关：份额是否随解的位置漂移
    for i, tag in enumerate(("acc", "err", "u")):
        rho, p = spearmanr(S[:, i], J)
        print("   %-4s 份额 vs J: rho=%+.3f p=%.2g" % (tag, rho, p))
    return S, J


def main():
    rows_all = []
    for th, Jrec in load_lhs():
        r = shares(th)
        if r is None:
            continue
        r["Jrec"] = Jrec
        rows_all.append(r)
    print("LHS 200 点，有效 %d 点" % len(rows_all))
    # 自检：与记录 J 的一致性
    dev = max(abs(r["J"] - r["Jrec"]) / max(r["Jrec"], 1e-12) for r in rows_all)
    print("与 stage3 记录 J 的最大相对偏差 %.2e（应为 0）" % dev)

    S, J = summarise("LHS 200 点（全）", rows_all)

    feas = json.load(open(os.path.join(RES, "stage3_fal.json"), encoding="utf-8"))["std"]
    print("   （stage3 std: n_fin=%s unstable=%s）" % (feas.get("n_fin"), feas.get("unstable")))

    order = np.argsort(J)
    summarise("LHS 中 J 最好的 20 点", [rows_all[i] for i in order[:20]])

    for tag, path, layer in (("A wide 60", "stage6_gdr.json", "wide"),
                             ("A gdr2 60", "stage6_gdr2.json", "gdr2")):
        ths = load_layer(path, layer)
        rs = [r for r in (shares(t) for t in ths) if r]
        if rs:
            summarise(tag + "（最终解）", rs)

    json.dump(
        dict(n=len(rows_all),
             W=list(W),
             rows=[dict(J=r["J"], s=list(r["s"]), x=list(r["x"])) for r in rows_all]),
        open(os.path.join(RES, "probe_weight_realization.json"), "w", encoding="utf-8"),
        ensure_ascii=False, indent=1)
    print("\n已写 results/probe_weight_realization.json")


if __name__ == "__main__":
    main()
