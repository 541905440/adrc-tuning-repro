"""P1 追查：J_F0 的真实结构。

三件事必须用数据钉死，不能推理：
 1) u≡0 的 J 与其分项（论文最硬的贡献建立在 0.00310 上）
 2) 控制量项与加速度项是否等价：acc 是否 ≈ b·u
 3) 于是 J 能否写成 c_u·RMS(u) + c_e·RMS(err)，系数是多少
若 2) 成立，J 的两项不再是两个目标，而是同一变量的两个刻度，
加权 fitness 退化为「控制努力 + 跟踪」二项，且努力系数可解析写出。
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
A2P = M.DEF["a2p"]

# ---- 1) u≡0 与一个典型解 ----
d = json.load(open(os.path.join(RES, "fig1_points.json"), encoding="utf-8"))
th = np.array(d["pts"][0]["theta"], float)
r1 = M.simulate(th)
r0 = M.simulate(th, zero_control=True)

print("== 典型解 vs u≡0（同一 theta）")
for tag, r in (("control", r1), ("u=0", r0)):
    print("  %-8s acc=%.4e err=%.4e u=%.4e | J=%.5f  0.6a+0.3e+0.1u=%.5f"
          % (tag, r["acc"], r["err"], r["u"], r["J"],
             0.6 * r["acc"] + 0.3 * r["err"] + 0.1 * r["u"]))
    print("            iaes=%.4e  sat=%.3f  ss=%.4f"
          % (r["iae"], r["sat"], abs(r["yend"] - M.DEF["ref_amp"]) / M.DEF["ref_amp"]))
print("  b=%.5f  a2p=%.1f  b/a2p=%.5f  ref=%.3f  u_ss=%.4f"
      % (B, A2P, B / A2P, M.DEF["ref_amp"], M.u_ss(M.DEF["ref_amp"], B)))

# ---- 2) acc / u 比值 ----
pw = json.load(open(os.path.join(RES, "probe_weight_realization.json"), encoding="utf-8"))
X = np.array([r["x"] for r in pw["rows"]], float)   # [acc, err, u]
J = np.array([r["J"] for r in pw["rows"]], float)
acc, err, u = X[:, 0], X[:, 1], X[:, 2]
ratio = acc / np.maximum(u, 1e-300)
print("\n== 200 点：acc/u 与 b")
print("  acc/u  min=%.6f  p50=%.6f  max=%.6f   (b=%.6f)"
      % (ratio.min(), np.median(ratio), ratio.max(), B))
print("  相对偏差中位 %.2e  最大 %.2e"
      % (np.median(np.abs(ratio / B - 1)), np.abs(ratio / B - 1).max()))

# ---- 3) J 的二项形式 ----
cu_theory = 0.6 * B + 0.1
print("\n== 若 acc = b·u：J = %.4f·RMS(u) + 0.3·RMS(err)" % cu_theory)
pred = cu_theory * u + 0.3 * err
rel = np.abs(pred - J) / J
print("  预测 vs 实测 J：相对偏差 中位 %.2e  p90 %.2e  max %.2e"
      % (np.median(rel), np.percentile(rel, 90), rel.max()))

# 回归 J = c1·u + c2·err（无截距）
A = np.column_stack([u, err])
c, *_ = np.linalg.lstsq(A, J, rcond=None)
res = J - A @ c
r2 = 1 - (res @ res) / ((J - J.mean()) @ (J - J.mean()))
print("  自由拟合 c1=%.5f c2=%.5f  R2=%.6f  （理论 c1=%.5f c2=0.3）"
      % (c[0], c[1], r2, cu_theory))

# ---- 4) 不作为条件 ----
w_u_eff = cu_theory
w_e = 0.3
print("\n== 不作为条件 w_u_eff·u_ss > w_e·ref")
for tag, ref in (("A (ref=0.01)", M.DEF["ref_amp"]),):
    uss = A2P * ref / B
    lhs = w_u_eff * uss
    rhs = w_e * ref
    print("  %s: u_ss=%.4f  w_u_eff·u_ss=%.5f  vs  w_e·ref=%.5f  -> %s"
          % (tag, uss, lhs, rhs, "u≡0 更优" if lhs > rhs else "控制更优"))
    print("  等价判据 w_u_eff/w_e > b/a2p = %.5f ？ %.5f" % (B / A2P, w_u_eff / w_e))
print("  名义 0.1/0.3=%.5f，有效 %.5f，门槛 %.5f"
      % (0.1 / 0.3, w_u_eff / w_e, B / A2P))
