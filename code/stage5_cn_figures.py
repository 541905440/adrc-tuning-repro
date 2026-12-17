# -*- coding: utf-8 -*-
"""
stage5_cn_figures.py
====================
为「转投中文核心」补两张图（改造大纲 §4.4），只读归档 JSON，不重新仿真、不改动图 1~4。

图 5  effect-size decomposition：results/stage4_anova.json
      A / B / A×B / 残差 四项，原尺度(log10 J_ext)与秩尺度并列，对数纵轴。
图 6  pairwise test heatmap：results/stage4_pairwise.json
      3 列 × 10 对，单元格给 Holm 校正后 p 值；深色 + "S" 为校正后显著，
      浅色 + "ns" 为不显著，灰度下靠填充与字符双重可辨。

输出：转投_中文核心_2026-12-03/figs/fig5_eta2.{tif,png}
                              figs/fig6_pairwise.{tif,png}
TIFF 为 RGBA 合成白底后 LZW 压缩、600 dpi（与 fig1~4 同一导出口径）。
"""
from __future__ import annotations

import json
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from PIL import Image

plt.rcParams["font.sans-serif"] = ["Microsoft YaHei", "SimHei"]
plt.rcParams["axes.unicode_minus"] = False
plt.rcParams["font.size"] = 10

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
RES = os.path.join(HERE, "results")
OUT = os.path.join(ROOT, "转投_中文核心_2026-12-03", "figs")
os.makedirs(OUT, exist_ok=True)

TERMS = ["A", "B", "AB", "E"]
LABELS = ["算法 A", "适应度 B", "交互 A×B", "残差 E"]


def export(fig, stem):
    """RGBA → 白底合成 → TIFF(LZW, 600dpi) + PNG 预览，与 fig1~4 口径一致。"""
    png = os.path.join(OUT, stem + ".png")
    tif = os.path.join(OUT, stem + ".tif")
    fig.savefig(png, dpi=200, facecolor="white")
    plt.close(fig)
    im = Image.open(png).convert("RGBA")
    bg = Image.new("RGBA", im.size, (255, 255, 255, 255))
    bg.alpha_composite(im)
    rgb = bg.convert("RGB")
    rgb.save(tif, format="TIFF", compression="tiff_lzw", dpi=(600, 600))
    chk = Image.open(tif)
    print(stem, "TIFF", chk.mode, chk.size, chk.info.get("dpi"),
          "%.1f KB" % (os.path.getsize(tif) / 1024))
    return tif, png


def fig5():
    a = json.load(open(os.path.join(RES, "stage4_anova.json"), encoding="utf-8"))
    raw = [a["main_logJ"]["terms"][k]["eta2"] for k in TERMS]
    rnk = [a["main_rank"]["terms"][k]["eta2"] for k in TERMS]

    fig, ax = plt.subplots(figsize=(7.2, 4.2))
    x = np.arange(4)
    w = 0.36
    b1 = ax.bar(x - w / 2, raw, w, label="原尺度 (log10 IAE)",
                color="white", edgecolor="black", linewidth=1.3, hatch="///")
    b2 = ax.bar(x + w / 2, rnk, w, label="秩尺度",
                color="0.55", edgecolor="black", linewidth=1.3)
    ax.set_yscale("log")
    ax.set_ylim(5e-4, 2.0)
    ax.set_ylabel("效应量 η²（对数轴）")
    ax.set_xticks(x)
    ax.set_xticklabels(LABELS)
    ax.set_title("三因素方差分解：适应度定义支配合并方差", pad=12)
    ax.grid(axis="y", which="major", linestyle=":", color="0.7", alpha=0.8)
    ax.set_axisbelow(True)
    ax.legend(frameon=False, loc="upper right")
    for bars in (b1, b2):
        for r in bars:
            v = r.get_height()
            ax.annotate("%.4g" % v, (r.get_x() + r.get_width() / 2, v),
                        xytext=(0, 3), textcoords="offset points",
                        ha="center", va="bottom", fontsize=8.5)
    fig.text(0.5, 0.015,
             "B = 归一化加权式 / 约束式 A1；两组分母均为总平方和，残差自由度 110",
             ha="center", fontsize=8.5, color="0.25")
    fig.tight_layout(rect=(0, 0.075, 1, 1))
    export(fig, "fig5_eta2")


def fig6():
    p = json.load(open(os.path.join(RES, "stage4_pairwise.json"), encoding="utf-8"))
    cells = p["cells"]
    col_names = [c["cell"] for c in cells]
    short = ["加权（字面）", "加权（归一化）", "约束式 A1"]
    pairs = [(q["a"] + "–" + q["b"]) for q in cells[0]["pairs"]]

    M = np.array([[q["p_holm"] for q in c["pairs"]] for c in cells]).T  # 10 × 3
    S = np.array([[q["significant"] for q in c["pairs"]] for c in cells]).T

    fig, ax = plt.subplots(figsize=(6.4, 7.4))
    ax.set_xlim(-0.5, 2.5)
    ax.set_ylim(-0.5, len(pairs) - 0.5)
    for i in range(len(pairs)):
        for j in range(3):
            sig = S[i, j]
            fc = "0.25" if sig else "white"
            ec = "black"
            lw = 1.6 if sig else 0.8
            rect = plt.Rectangle((j - 0.5, i - 0.5), 1, 1,
                                 facecolor=fc, edgecolor=ec, linewidth=lw)
            ax.add_patch(rect)
            col = "white" if sig else "0.2"
            txt = "S  %.4g" % M[i, j] if sig else "ns"
            ax.text(j, i, txt, ha="center", va="center", fontsize=8.5,
                    color=col, fontweight="bold" if sig else "normal")
    ax.set_xticks(range(3))
    ax.set_xticklabels(short)
    ax.set_yticks(range(len(pairs)))
    ax.set_yticklabels(pairs)
    ax.invert_yaxis()
    ax.set_title("逐对 Wilcoxon 检验（按种子配对，家族内 Holm，α=0.05）", pad=14)
    ax.text(0.5, -0.075,
            "深色 S = 校正后显著并给出 p_Holm；白色 ns = 未通过校正；每列 10 对",
            transform=ax.transAxes, ha="center", fontsize=8.5, color="0.25")
    for s in ax.spines.values():
        s.set_visible(False)
    ax.tick_params(length=0)
    fig.tight_layout(rect=(0, 0.04, 1, 1))
    export(fig, "fig6_pairwise")


if __name__ == "__main__":
    fig5()
    fig6()
    print("saved to", OUT)
