"""
ADRC 参数整定流水线 —— 按 MR 悬架论文原文纠正后的链路验证版

来源（已核对原文全文，2026-11-24）：
  Yang X, Guo B, Tao W, et al. Improved snake-optimizer-tuned active disturbance
  rejection control of MR seat suspension systems. Journal of Low Frequency Noise,
  Vibration and Active Control, 2026, 45(4): 2738-2756.
  DOI 10.1177/14613484261465706 (CC BY-NC 4.0)
  参数核对摘录：文献库/raw/MR_参数核对摘录_2026-11-24.txt

与 v0 错误版的关键纠正（v0 备份为 adrc_pipeline_v0_WRONG.py）：
  v0 用线性 ADRC + ITAE + 臆测参数范围 → 全错。
  本版按原文 Eq.32-41 + Table 3：非线性 ADRC（fhan TD + fal ESO + NLSEF）、
  9 维 θ 符号含义与范围全部按 Table 3、适应度按 Eq.41 三指标加权。

本版仍然不是论文复现（边界）：
  - 被控对象是二阶惯性简化，非原文的 3-DOF 人-座椅-驾驶室 + Kwok MR 阻尼器；
  - b=1（原文 b=1/ms=1/15）；
  - 适应度在简化对象上实现为 y加速度/RMS位移/RMS控制量 的对应量，非原文座椅加速度等物理量；
  - 本版只验证链路与适应度行为，数字禁止写入论文结果段。

原文符号不一致处（诚实标注，见摘录）：
  1. β13 在 Table 3 列为 NLSEF 加速度反馈增益，但 Eq.38 只出现 β11、β12。
     本版按 Table 3 把 β13 作为加速度反馈项加入 NLSEF（推断，待作者/原文图表核实）。
  2. 原文 Eq.34 的 z3dot 行末尾出现 +bu，疑为排版重复；ESO 标准式不含 u，本版按标准式。
  3. 原文 ESO 用 δ、Table 3 用 σ 表示 fal 切换阈值，本版视 σ≡δ。

运行：
  D:\ANACONDA3\envs\yolov8_focus\python.exe adrc_pipeline.py selftest
  D:\ANACONDA3\envs\yolov8_focus\python.exe adrc_pipeline.py demo
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np

_OCO_ROOT = Path(__file__).resolve().parents[2] / "OCO_官方"
sys.path.insert(0, str(_OCO_ROOT))

# ---------------------------------------------------------------------------
# 1. 参数规格 —— 严格照抄原文 Table 3 (DOI 10.1177/14613484261465706)
#    θ = [r, h0, ω0, β11, β12, β13, a1, a2, σ]
# ---------------------------------------------------------------------------
PARAM_SPEC = [
    ("r",     10.0,   200.0,  "TD 跟踪速度因子 (tracking speed factor)"),
    ("h0",    0.001,  0.05,   "TD 滤波因子 (filter factor)"),
    ("w0",    20.0,   200.0,  "ESO 带宽 (ESO bandwidth)"),
    ("b11",   10.0,   500.0,  "NLSEF 误差反馈增益"),
    ("b12",   5.0,    100.0,  "NLSEF 误差微分反馈增益"),
    ("b13",   0.0,    50.0,   "NLSEF 加速度反馈增益 [Table 3; Eq.38 未列]"),
    ("a1",    0.3,    1.0,    "fal 非线性参数 1"),
    ("a2",    1.0,    2.0,    "fal 非线性参数 2"),
    ("sigma", 0.01,   0.2,    "fal 切换阈值 δ"),
]
DIM = len(PARAM_SPEC)
LB = np.array([p[1] for p in PARAM_SPEC])
UB = np.array([p[2] for p in PARAM_SPEC])


def decode(x01: np.ndarray) -> np.ndarray:
    """x ∈ [0,1]^9 → θ（原文 Table 3 物理范围）。"""
    x = np.clip(np.asarray(x01, dtype=float), 0.0, 1.0)
    return LB + x * (UB - LB)


# ---------------------------------------------------------------------------
# 2. 非线性函数 —— 原文 Eq.33 (fhan) 与 Eq.35 (fal)
# ---------------------------------------------------------------------------
def sign(x: float) -> float:
    return 1.0 if x > 0 else (-1.0 if x < 0 else 0.0)


def fhan(x1: float, x2: float, r: float, h: float) -> float:
    """最速综合函数（Han nonlinear function），原文 Eq.33。"""
    d = r * h
    d0 = d * h
    y = x1 + h * x2
    a0 = np.sqrt(d * d + 8.0 * r * abs(y))
    a = (x2 + (a0 - d) / 2.0 * sign(y)) if abs(y) > d0 else (x2 + y / h)
    return -r * sign(a) if abs(a) > d else -r * a / d


def fal(e: float, a: float, delta: float) -> float:
    """fal 非线性增益函数，原文 Eq.35。"""
    ae = abs(e)
    if ae <= delta:
        return e / (delta ** (a - 1.0))
    return (ae ** a) * sign(e)


# ---------------------------------------------------------------------------
# 3. 被控对象（简化！非原文 3-DOF + Kwok MR）
# ---------------------------------------------------------------------------
PLANT_A1 = 2.0
PLANT_A2 = 3.0
PLANT_B = 1.0
B = 1.0            # 原文 b = 1/ms = 1/15；简化对象取 1
# 采样时间约束（数值稳定性，实测）：
# 原文 w0 范围上限 200 → β3=w0³=8e6，显式欧拉 ESO 需要足够小步长。
# 实测 w0=110(中点) 时 DT=0.01 发散(J=1e6)，DT≤0.005 稳定收敛(J≈14.25)。
# 取 DT=0.002 留安全裕度。若后续换隐式积分或更小 w0，可重新评估。
DT = 0.002
T_END = 10.0
N_STEP = int(T_END / DT)


def plant_deriv(state: np.ndarray, u: float, dist: float) -> np.ndarray:
    y, yd = state
    return np.array([yd, -PLANT_A1 * yd - PLANT_A2 * y + PLANT_B * u + dist])


def reference(t: float) -> float:
    return 0.0 if t < 1.0 else 1.0


def disturbance(t: float) -> float:
    return 0.5 if t >= 5.0 else 0.0


# ---------------------------------------------------------------------------
# 4. ADRC：fhan-TD + fal-ESO + NLSEF（按原文 Eq.32-39）
# ---------------------------------------------------------------------------
def simulate(theta: np.ndarray, noise_seed: int = 0,
             capture: bool = False) -> tuple[float, dict | None]:
    """
    返回 (J, trace)。J 为原文 Eq.41 三指标加权的对应量（简化对象上）：
      J = w1*RMS(y_accel) + w2*RMS(y-ref) + w3*RMS(u),  w=(0.6,0.3,0.1)
    注意：原文是 RMS(座椅加速度)/RMS(悬架动行程)/RMS(电流)，此处仅为对应结构。
    """
    r, h0, w0, b11, b12, b13, a1, a2, sigma = theta
    rng = np.random.default_rng(noise_seed)

    # ESO 带宽法折算增益（原文 Eq.36：由 ω0 决定，不参与优化）
    beta1 = 3.0 * w0
    beta2 = 3.0 * w0 ** 2
    beta3 = w0 ** 3

    plant = np.array([0.0, 0.0])   # [y, yd]
    v1, v2 = 0.0, 0.0              # TD 输出
    z = np.zeros(3)                # ESO [z1≈y, z2≈yd, z3≈总扰动]
    u = 0.0
    e2_prev = 0.0

    acc_list, disp_err_list, u_list = [], [], []
    trace = {"t": [], "y": [], "v1": [], "u": []} if capture else None

    try:
        for k in range(N_STEP):
            t = k * DT
            ref = reference(t)
            dist = disturbance(t)

            # --- TD：原文 Eq.32 离散 fhan ---
            v1_next = v1 + DT * v2
            v2_next = v2 + DT * fhan(v1 - ref, v2, r, h0)
            v1, v2 = v1_next, v2_next

            # --- 被控对象（RK2）---
            k1 = plant_deriv(plant, u, dist)
            mid = plant + 0.5 * DT * k1
            k2 = plant_deriv(mid, u, dist)
            y_accel = k2[1]
            plant = plant + DT * k2
            y_meas = plant[0] + 0.01 * rng.standard_normal()

            # --- ESO：原文 Eq.34（fal 非线性）---
            e = z[0] - y_meas
            z1_dot = z[1] - beta1 * e
            z2_dot = z[2] - beta2 * fal(e, a1, sigma) + B * u
            z3_dot = -beta3 * fal(e, a2, sigma)   # 原文 +bu 疑排版重复，按标准式
            z = z + DT * np.array([z1_dot, z2_dot, z3_dot])

            # --- NLSEF：原文 Eq.37-39 ---
            e1 = v1 - z[0]
            e2 = v2 - z[1]
            e3 = (e2 - e2_prev) / DT             # β13 加速度反馈（推断项）
            e2_prev = e2
            u0 = (b11 * fal(e1, a1, sigma)
                  + b12 * fal(e2, a2, sigma)
                  + b13 * e3)
            u = float(np.clip((u0 - z[2]) / B, -20.0, 20.0))

            acc_list.append(y_accel)
            disp_err_list.append(plant[0] - ref)
            u_list.append(u)

            if capture:
                trace["t"].append(t)
                trace["y"].append(plant[0])
                trace["v1"].append(v1)
                trace["u"].append(u)

            if (not np.isfinite(u) or abs(plant[0]) > 1e6 or abs(u) > 1e6
                    or abs(z[2]) > 1e9):
                return 1e6, trace
    except (FloatingPointError, OverflowError, ValueError):
        return 1e6, trace

    def rms(arr):
        return float(np.sqrt(np.mean(np.square(arr))))

    J = 0.6 * rms(acc_list) + 0.3 * rms(disp_err_list) + 0.1 * rms(u_list)
    return float(J), trace


def fitness(x01: np.ndarray, noise_seed: int = 0) -> float:
    """单噪声实现适应度。"""
    return simulate(decode(x01), noise_seed=noise_seed)[0]


def robust_fitness(x01: np.ndarray, seeds: tuple[int, ...] = (0, 1, 7)) -> float:
    """多种子平均适应度（正式实验推荐）。"""
    theta = decode(x01)
    return float(np.mean([simulate(theta, noise_seed=s)[0] for s in seeds]))


# ---------------------------------------------------------------------------
# 5. 自检 & 演示
# ---------------------------------------------------------------------------
def selftest() -> None:
    print("=== 参数编码自检（原文 Table 3 范围）===")
    zeros, ones, mid = decode(np.zeros(DIM)), decode(np.ones(DIM)), decode(np.full(DIM, 0.5))
    assert np.allclose(zeros, LB) and np.allclose(ones, UB)
    print(f"[OK] dim={DIM}, zeros→LB, ones→UB")
    for (name, lo, hi, desc), v in zip(PARAM_SPEC, mid):
        print(f"     {name:6s}={v:8.4f} [{lo},{hi}] {desc}")

    print("\n=== 非线性函数自检 ===")
    assert abs(fal(0.5, 0.8, 0.1) - 0.5 ** 0.8) < 1e-9
    assert abs(fal(0.01, 0.8, 0.1) - 0.01 / 0.1 ** (-0.2)) < 1e-9
    print(f"[OK] fal: fal(0.5,0.8,0.1)={fal(0.5,0.8,0.1):.5f}, "
          f"fhan(1,0,50,0.01)={fhan(1.0, 0.0, 50.0, 0.01):.4f}")

    print("\n=== 闭环仿真自检 ===")
    val, trace = simulate(mid, capture=True)
    assert np.isfinite(val) and len(trace["t"]) == N_STEP
    print(f"[OK] J={val:.4f}, 步数={len(trace['t'])}, "
          f"y_end={trace['y'][-1]:.4f}, |u|max={max(abs(np.array(trace['u']))):.3f}")

    print("\n=== 适应度可比较性 ===")
    bad, good = fitness(np.ones(DIM)), fitness(np.full(DIM, 0.5))
    print(f"[INFO] 全上界={bad:.4f}, 中点={good:.4f}")
    assert np.isfinite(bad) and np.isfinite(good)
    print("[OK] 适应度有限且可比较（不代表全上界一定更差）")

    print("\n=== 多种子适应度 ===")
    r = robust_fitness(np.full(DIM, 0.5))
    print(f"[OK] 中点多种子平均(0,1,7)={r:.4f}")

    print("\n=== OCO_noNM 整定冒烟（pop=8, iters=6，仅验证链路）===")
    from oco.ablation import OCO_noNM
    alg = OCO_noNM(lambda x: fitness(x, noise_seed=0), dim=DIM,
                   bounds=(0.0, 1.0), pop_size=8, iters=6, seed=42)
    xb, fb, hist = alg.optimize(return_history=True)
    print(f"[OK] J_best={fb:.4f}, hist_len={len(hist)}, do_ls={alg.do_ls}")
    assert alg.do_ls is False and np.isfinite(fb)
    print("\n=== 全部自检通过（按原文纠正版；仍为链路验证，非论文结果）===")


def demo() -> None:
    theta = decode(np.full(DIM, 0.5))
    print("按原文 Table 3 的 9 维参数（范围中点，非最优）:")
    for (name, lo, hi, desc), v in zip(PARAM_SPEC, theta):
        print(f"  {name:6s} = {v:9.4f} [{lo},{hi}] {desc}")
    val, trace = simulate(theta, capture=True)
    y = np.array(trace["y"])
    print(f"\nJ = {val:.4f}")
    print(f"y 范围 [{y.min():.4f}, {y.max():.4f}], 稳态={y[-1]:.4f} (目标 1.0)")


if __name__ == "__main__":
    mode = sys.argv[1] if len(sys.argv) > 1 else "selftest"
    if mode == "selftest":
        selftest()
    elif mode == "demo":
        demo()
    else:
        print(f"未知模式: {mode}，可选 selftest / demo")
