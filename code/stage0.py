"""
Stage 0 验收 —— S0.0 数值收敛 / S0.2b 量纲与饱和 / S0.1 适应度

判据在 方向梳理_X+ADRC_2026-11-24.md §5 已先定，本脚本只负责测量与判定，不改标准。

用法：
  python stage0.py numerics   # S0.0 步长收敛 + 可复现性
  python stage0.py scaling    # S0.2b 饱和率（早段/后段分开报）
  python stage0.py fitness    # S0.1 四种指标下 u≡0 的排名
  python stage0.py all
"""
import sys
import time
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import adrc_pipeline as ap  # noqa: E402
import adrc_model as m  # noqa: E402

DIM = m.DIM
REF = m.DEF["ref_amp"]
T_END = m.DEF["t_end"]
U_SS = m.u_ss(REF, m.DEF["b"], dist_amp=m.DEF["dist_amp"])


def points(n_rand=20, seed=2026):
    rng = np.random.default_rng(seed)
    pts = [("LB", ap.LB.copy()), ("MID", ap.decode(np.full(DIM, 0.5))), ("UB", ap.UB.copy())]
    pts += [("R%02d" % i, ap.decode(rng.random(DIM))) for i in range(n_rand)]
    return pts


# ---------------------------------------------------------------------------
def numerics(pts=None, dts=(1e-3, 5e-4, 2.5e-4, 1.25e-4)):
    pts = pts or points()
    print("=" * 92)
    print("S0.0 步长收敛（噪声=0，确定性；判据 |J(5e-4)−J(2.5e-4)|/J < 1%）")
    print("=" * 92)
    print("  同时报一列\"参数敏感度\"：dt=2.5e-4 时把 θ 扰动 1e-9 引起的相对变化。")
    print("  用途见 方向梳理 判据规则第 1 条——若敏感度本身超过步长引起的差异，")
    print("  说明该点 J 不是 θ 的良定义函数（动力学不稳/发散），不能拿步长判据去卡它。")
    print("  %-5s" % "点" + "".join("%12s" % ("dt=%g" % d) for d in dts)
          + "%10s %10s %s" % ("步长差", "敏感度", "分区"))
    rels, sens, kinds = [], [], []
    for tag, th in pts:
        vals = [m.simulate(th, Ts=d)["J"] for d in dts]
        rel = abs(vals[1] - vals[2]) / max(abs(vals[2]), 1e-30)
        # 敏感度：3 个方向的 1e-9 扰动
        sv = []
        rng = np.random.default_rng(7)
        for _ in range(3):
            d = rng.standard_normal(DIM)
            th2 = np.clip(th * (1.0 + 1e-9 * d) + 1e-12 * d, m.LB, m.UB)
            sv.append(abs(m.simulate(th2, Ts=2.5e-4)["J"] - vals[2]) / max(abs(vals[2]), 1e-30))
        s = float(np.median(sv))
        kind = "稳定" if vals[2] < 10 else "发散/失稳"
        rels.append(rel); sens.append(s); kinds.append(kind)
        print("  %-5s" % tag + "".join("%12.6g" % v for v in vals)
              + "%10.2e %10.2e %s" % (rel, s, kind))

    rels = np.array(rels); sens = np.array(sens); kinds = np.array(kinds)

    def stats(mask, label):
        if not mask.any():
            return
        n_ok = int(np.sum(rels[mask] < 0.01))
        print("  %-12s n=%2d  逐点通过 %2d  中位步长差 %.2e  中位敏感度 %.2e"
              % (label, mask.sum(), n_ok, np.median(rels[mask]), np.median(sens[mask])))
        return n_ok, int(mask.sum())

    print()
    stats(np.ones_like(kinds, dtype=bool), "全部")
    stats(kinds == "稳定", "稳定点")
    stats(kinds == "发散/失稳", "发散/失稳点")

    print("\n  判定（按预注册规则第 1 条）：")
    print("    · 逐点口径: %d/%d 通过 → %s"
          % (int(np.sum(rels < 0.01)), len(rels),
             "PASS" if np.all(rels < 0.01) else "FAIL"))
    print("    · 中位口径: %.2e → %s"
          % (np.median(rels), "PASS" if np.median(rels) < 0.01 else "FAIL"))
    bad = rels >= 0.01
    if bad.any():
        print("    · 未通过的点: " + ", ".join("%s(差%.1e/敏%.1e/%s)"
                                             % (pts[i][0], rels[i], sens[i], kinds[i])
                                             for i in range(len(pts)) if bad[i]))
        worse = int(np.sum(sens[bad] >= rels[bad]))
        print("    · 其中敏感度 ≥ 步长差（即 J 在该点已不可靠）的有 %d/%d 个"
              % (worse, int(bad.sum())))
        print("      → 这些点的差异应归因于动力学不稳，而非积分误差；但它们同时说明")
        print("        参数框内存在一整片『J 不可复现』的区域，优化器进入该区后结果不可信。")

    th = pts[1][1]
    a = m.simulate(th, Ts=5e-4)["J"]
    b = m.simulate(th, Ts=5e-4)["J"]
    print("\n  可复现性（同点两次）: |ΔJ|=%.3e  %s"
          % (abs(a - b), "PASS（确定性）" if a == b else "FAIL"))
    return rels, sens, kinds


def scaling(pts=None):
    pts = pts or points()
    print("\n" + "=" * 84)
    print("S0.2b 量纲自洽（判据：标称饱和率 < 5%）")
    print("=" * 84)
    print("  物理量：参考 %.0f mm，扰动 %.1f mm，b=1/%.0f，限幅 ±%.0f N，u_ss=%.3f N"
          % (REF * 1000, m.DEF["dist_amp"] * 1000, 1 / m.DEF["b"], m.DEF["clip"], U_SS))
    print("  %-5s %8s %9s %9s %10s %8s %10s"
          % ("点", "sat%", "早段%", "后段%", "umax(N)", "flips", "J"))
    sats = []
    for tag, th in pts:
        d = m.simulate(th, Ts=5e-4)
        n_e = 0.5 / 5e-4
        late = max(0.0, (d["sat"] * d["n"] - d["sat_early"] * n_e)) / max(1, d["n"] - n_e)
        sats.append(d["sat"])
        print("  %-5s %8.2f %9.2f %9.2f %10.1f %8d %10.4f"
              % (tag, 100 * d["sat"], 100 * d["sat_early"], 100 * late,
                 d["umax"], d["flips"], d["J"]))
    sats = np.array(sats)
    print("\n  中位饱和率 %.2f%%   最大 %.2f%%   超 5%% 的点 %d/%d"
          % (100 * np.median(sats), 100 * sats.max(), int(np.sum(sats > 0.05)), len(sats)))
    print("  判定: %s" % ("PASS" if np.median(sats) < 0.05 else "FAIL"))
    accs = [m.simulate(th, Ts=5e-4)["acc"] for _, th in pts]
    print("  存在 acc<1 的工作点: %s（最小 acc=%.4f）"
          % ("是" if min(accs) < 1 else "否", min(accs)))


def _norm(d):
    """
    候选适应度，全部无量纲。失稳/发散点给 inf。

    两套控制量归一化并列（不隐藏失败版本）：
      ..._uss  ：u_rms / u_ss（稳态所需控制量，0.375 N）
                 → 实测失败：阶跃瞬态 u 达 5–200 N，该项变成"带宽惩罚"而非"能耗惩罚"，
                   0.05×14.5=0.73 直接淹没误差项，导致 u≡0 反而最优。
      ..._clip ：u_rms / clip（占执行器权限的比例，2000 N）
                 → 物理上更稳，且对 λ 有两个数量级的容忍度。
    """
    if d.get("diverge"):
        return {k: np.inf for k in ("F0_借用减振三指标",
                                    "F1_IAE+eff", "F2_ISE+eff", "F3_ITAE+eff",
                                    "F1c_IAE", "F2c_ISE", "F3c_ITAE")}
    e_iae = d["iae"] / (REF * T_END)               # 平均绝对误差 / 参考
    e_ise = np.sqrt(d["ise"] / T_END) / REF        # RMS 误差 / 参考
    e_itae = d["itae"] / (REF * T_END ** 2 / 2.0)  # 时间加权 / 归一
    e_us = d["u"] / U_SS                           # 控制量 / 稳态所需
    e_uc = d["u"] / m.DEF["clip"]                  # 控制量 / 执行器上限
    lam = 0.05
    return {
        "F0_借用减振三指标": 0.6 * d["acc"] + 0.3 * d["err"] + 0.1 * d["u"],
        "F1_IAE+eff": e_iae + lam * e_us,
        "F2_ISE+eff": e_ise + lam * e_us,
        "F3_ITAE+eff": e_itae + lam * e_us,
        "F1c_IAE": e_iae + lam * e_uc,
        "F2c_ISE": e_ise + lam * e_uc,
        "F3c_ITAE": e_itae + lam * e_uc,
    }


def fitness(pts=None, dt=1.25e-4):
    pts = pts or points()
    print("\n" + "=" * 84)
    print("S0.1 适应度：u≡0 的排名（判据：主适应度下 u≡0 必须是最差）")
    print("=" * 84)
    rows = {}
    z = m.simulate(m.LB, zero_control=True, Ts=dt)
    zf = _norm(z)
    for tag, th in pts:
        f = _norm(m.simulate(th, Ts=dt))
        for k in f:
            rows.setdefault(k, []).append((tag, f[k]))

    print("  u≡0 基线: err=%.3e m（参考 %.0e m），acc=%.4f，u=0" % (z["err"], REF, z["acc"]))
    print("\n  %-20s %12s %12s %12s %10s %10s" % ("指标", "u≡0 的值", "有限最小值", "有限最大值", "u≡0 排名", "倍数"))
    verdict = {}
    for k, lst in rows.items():
        vals = np.array([v for _, v in lst], dtype=float)
        fin = vals[np.isfinite(vals)]
        n_inf = int(np.sum(~np.isfinite(vals)))
        # 严格口径：u≡0 是所有"未失稳"点里最大的那个
        strict = bool(np.isfinite(zf[k]) and zf[k] > fin.max())
        # 功能口径：u≡0 不是最优（与最优相差 > 10 倍）
        functional = bool(np.isfinite(zf[k]) and fin.min() > 0 and zf[k] > 10 * fin.min())
        rank = int(np.sum(fin < zf[k])) + 1
        verdict[k] = (strict, functional)
        print("  %-20s %12.4g %12.4g %12.4g %7d/%-2d %10.1f×  %s"
              % (k, zf[k], fin.min(), fin.max(), rank, fin.size,
                 zf[k] / fin.min() if fin.min() > 0 else float("inf"),
                 ("最差✔" if strict else "非最差") + ("/非最优✔" if functional else "/最优✘")))

    print("\n  （失稳点 %d 个记 inf，不参与名次；否则 max 恒为 inf，u≡0 永远不可能最差——"
          "首版判据实现有此 bug，已修）" % n_inf)
    print("\n  判定：")
    print("    F0（阴性对照，预期失败）: 严格口径 %s / 功能口径 %s"
          % ("PASS(意外)" if verdict["F0_借用减振三指标"][0] else "FAIL(符合预期)",
             "PASS(意外)" if verdict["F0_借用减振三指标"][1] else "FAIL(符合预期)"))
    for grp, lab in (("F1_IAE+eff", "u_ss 归一族"), ("F1c_IAE", "clip 归一族")):
        keys = [k for k in verdict if k.startswith(grp.split("_")[0])
                and (("c_" in k) == ("c_" in grp))]
        print("    %s: 严格 %d/%d，功能 %d/%d"
              % (lab, sum(verdict[k][0] for k in keys), len(keys),
                 sum(verdict[k][1] for k in keys), len(keys)))
    prim = [k for k in verdict if k.startswith(("F1c", "F2c", "F3c"))]
    print("    → 主适应度（clip 归一）：严格口径 %s；功能口径 %s"
          % ("PASS" if all(verdict[k][0] for k in prim) else "FAIL",
             "PASS" if all(verdict[k][1] for k in prim) else "FAIL"))

    # 权重敏感性：先算一次分量表，再扫 λ（避免重复仿真）
    print("\n  lam 敏感性（功能口径：u≡0 是否比最优差 10 倍以上；两种归一化都给）：")
    comp = []
    for tag, th in pts:
        dd = m.simulate(th, Ts=dt)
        if dd.get("diverge"):
            comp.append((tag, np.inf, np.inf, np.inf, np.inf, np.inf))
            continue
        comp.append((tag,
                     dd["iae"] / (REF * T_END),
                     np.sqrt(dd["ise"] / T_END) / REF,
                     dd["itae"] / (REF * T_END ** 2 / 2.0),
                     dd["u"] / U_SS, dd["u"] / m.DEF["clip"]))
    zc = (np.inf, z["iae"] / (REF * T_END), np.sqrt(z["ise"] / T_END) / REF,
          z["itae"] / (REF * T_END ** 2 / 2.0), 0.0, 0.0)
    for lam in (0.0, 0.01, 0.05, 0.2, 1.0):
        out = []
        for kk, nm in ((1, "IAE"), (2, "ISE"), (3, "ITAE")):
            for ui, uf in ((4, "uss"), (5, "clip")):
                vals = np.array([c[kk] + lam * c[ui] for c in comp])
                fin = vals[np.isfinite(vals)]
                out.append("%s/%s:%s" % (nm, uf, "✔" if (np.isfinite(zc[kk]) and fin.min()>0 and zc[kk] > 10*fin.min()) else "✘"))
        print("    lam=%-5.2f  " % lam + "  ".join(out))


def fine_dt(pts=None, dts=(5e-4, 2.5e-4, 1.25e-4, 6.25e-5, 3.125e-5)):
    """深收敛：只跑少量点，看相邻步长差是否按一阶收敛（差减半）并趋于 0。"""
    pts = pts or points()
    print("=" * 96)
    print("S0.0b 深收敛（判别积分误差 vs 收敛平台；一阶收敛则相邻差应逐次减半）")
    print("=" * 96)
    print("  %-5s" % "点" + "".join("%13s" % ("dt=%g" % d) for d in dts)
          + "".join("%11s" % ("Δ%d" % i) for i in range(len(dts) - 1)))
    for tag, th in pts:
        v = [m.simulate(th, Ts=d)["J"] for d in dts]
        rel = [abs(v[i + 1] - v[i]) / max(abs(v[i + 1]), 1e-30) for i in range(len(v) - 1)]
        print("  %-5s" % tag + "".join("%13.7g" % x for x in v)
              + "".join("%11.2e" % r for r in rel))


def literal(dts=(2e-3, 1e-3)):
    """按预注册字面口径（2e-3 vs 1e-3）复核，防止用"工作步长"偷换判据。"""
    pts = [p for p in points() if p[0] in ("LB", "MID", "UB", "R01", "R02", "R07", "R11", "R16")]
    print("=" * 78)
    print("S0.0 字面口径复核（预注册写的是 |J(2e-3)−J(1e-3)|/J < 1%）")
    print("=" * 78)
    print("  %-5s %16s %16s %10s" % ("点", "Ts=2e-3", "Ts=1e-3", "相对差"))
    bad = 0
    for tag, th in pts:
        a, b = m.simulate(th, Ts=dts[0])["J"], m.simulate(th, Ts=dts[1])["J"]
        rel = abs(a - b) / max(abs(b), 1e-30)
        bad += (rel >= 0.01)
        print("  %-5s %16.7g %16.7g %10.2e" % (tag, a, b, rel))
    print("  → 字面口径 %d/%d 未通过；说明 2e-3/1e-3 的 J 远未收敛，"
          % (bad, len(pts)))
    print("     该判据是在首轮（欧拉+饱和）配置下写的，本版必须重定基准（记为偏离）。")


def all_():
    t0 = time.time()
    pts = points()
    numerics(pts)
    scaling(pts)
    fitness(pts)
    print("\n总耗时 %.0f s" % (time.time() - t0))


if __name__ == "__main__":
    mode = sys.argv[1] if len(sys.argv) > 1 else "all"
    if mode == "numerics":
        numerics()
    elif mode == "fine":
        pts = points()
        sub = [p for p in pts if p[0] in
               ("LB", "MID", "UB", "R01", "R02", "R11", "R16", "R07")] or pts
        fine_dt(sub)
    elif mode == "literal":
        literal()
    elif mode == "scaling":
        scaling()
    elif mode == "fitness":
        fitness()
    else:
        all_()
