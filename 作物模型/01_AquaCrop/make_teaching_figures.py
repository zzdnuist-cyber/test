# -*- coding: utf-8 -*-
"""
make_teaching_figures.py
========================
给方法文档补两张教学用的图：
  fig5_流程示意.png      —— 从 Excel 到结果的整条链路
  fig6_标定与响应.png    —— 氮素供给 → 目标 B_rel → 标定胁迫 → 产量

    python make_teaching_figures.py
"""
from __future__ import annotations

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch
from matplotlib import rcParams
import pandas as pd

ROOT = Path(__file__).resolve().parent
RESULTS = ROOT / "results"
RESULTS.mkdir(exist_ok=True)

rcParams["font.sans-serif"] = ["Microsoft YaHei", "SimHei", "DejaVu Sans"]
rcParams["axes.unicode_minus"] = False

COLORS = {0.0: "#C0392B", 15.0: "#E67E22", 30.0: "#1E8449"}


# ---------------------------------------------------------------------------
def flowchart():
    fig, ax = plt.subplots(figsize=(12, 6.8))
    ax.set_xlim(0, 100)
    ax.set_ylim(0, 64)
    ax.axis("off")

    def box(x, y, w, h, text, fc, ec, fs=9.5, weight="normal"):
        ax.add_patch(FancyBboxPatch((x, y), w, h,
                                    boxstyle="round,pad=0.6,rounding_size=1.2",
                                    linewidth=1.2, facecolor=fc, edgecolor=ec))
        ax.text(x + w / 2, y + h / 2, text, ha="center", va="center",
                fontsize=fs, fontweight=weight, color="#1a1a1a")

    def arrow(x1, y1, x2, y2, rad=0.0, color="#555555"):
        ax.add_patch(FancyArrowPatch((x1, y1), (x2, y2),
                                     arrowstyle="-|>", mutation_scale=13,
                                     linewidth=1.3, color=color,
                                     connectionstyle=f"arc3,rad={rad}"))

    def label(x, y, text, color="#555555", fs=8, ha="center", rot=0):
        ax.text(x, y, text, ha=ha, va="center", fontsize=fs, color=color, rotation=rot)

    # ---- 第一列：原始数据 ----
    box(1, 46, 20, 11, "1土壤参数.xlsx\n土壤剖面 B0/B15/B30\n初始水氮・施肥・灌溉・有机物料",
        "#FBEEE6", "#C0392B", 8.6)
    box(1, 30, 20, 11, "气象数据.xlsx\n2022 全年日值\nSRAD・Tmax・Tmin・Pre・ET0",
        "#E8F4FD", "#2471A3", 8.6)
    arrow(21, 51.5, 28, 51.5)
    arrow(21, 35.5, 28, 45)

    # ---- 第二列：解析 ----
    box(28, 30, 17, 27,
        "parse_data.py\n\n① 统一单位\n（FC/WP 是百分数）\n\n② 补齐缺失参数\n（B15/B30 无 FC・WP）\n\n③ DOY 解析\n（22001 = 2022-01-01）\n\n④ 拆试验管理表\n（DSSAT 表头）",
        "#F4F6F7", "#5D6D7E", 8.2)
    arrow(45, 43.5, 51, 43.5)
    label(48, 46.6, "data/*.csv", "#5D6D7E", 7.6)

    # ---- 第三列：建模型输入 ----
    box(51, 33, 18, 21,
        "run_aquacrop.py\nbuild_*()\n\n· build_weather\n· build_soil\n· build_crop\n· build_irrigation\n· build_initial_water",
        "#FEF9E7", "#B7950B", 8.2)
    arrow(69, 43.5, 74, 43.5)

    # ---- 第四列：标定 + 跑 ----
    box(74, 40, 25, 13,
        "fertility.py\n+ calibrate_stress()\n氮素供给 → 目标 B_rel\n二分反解 → 肥力胁迫水平",
        "#EAF7EA", "#1E8449", 8.2)
    label(86.5, 56.5, "标定要反复调用模型（二分约 16 次）", "#1E8449", 8)

    arrow(86.5, 40, 86.5, 33)
    box(74, 21, 25, 12,
        "AquaCropModel.run_model()\n12 个处理 × 1 参考情景\n+ 3 个 Ksat 敏感性",
        "#E8F4FD", "#2471A3", 8.2)

    # 回环：标定与跑模型互相调用
    arrow(74, 25, 74, 43, rad=0.55, color="#1E8449")

    # ---- 结果 ----
    box(44, 18, 22, 18,
        "results/\n\nsummary_treatments.csv\nfertility_stress_table.csv\ndaily_*.csv（逐日过程）\nksat_sensitivity.csv\nfig1 ~ fig6",
        "#F4F6F7", "#5D6D7E", 8.2)
    arrow(74, 24, 66, 24)

    label(50, 61.5, "AquaCrop 方法链路（Python 版）", "#1a1a1a", 14)

    plt.tight_layout()
    plt.savefig(RESULTS / "fig5_流程示意.png", dpi=180)
    plt.close()


# ---------------------------------------------------------------------------
def calibration_plot():
    d = pd.read_csv(RESULTS / "summary_treatments.csv")
    d = d.sort_values("n_supply")

    fig, axes = plt.subplots(1, 2, figsize=(12, 4.8))

    # (a) 氮素供给 → 目标 B_rel / 标定胁迫
    ax = axes[0]
    for org, g in d.groupby("organic_t_ha"):
        ax.scatter(g["n_supply"], g["b_rel_target"], s=58,
                   color=COLORS.get(org, "#666"), label=f"有机肥 {org:g} t/ha",
                   edgecolor="white", linewidth=0.8, zorder=3)
    ax.plot(d["n_supply"], d["b_rel_target"], ls=":", color="#999", lw=1.2, zorder=1)
    ax.set_xlabel("氮素供给 N_supply (kg N/ha)")
    ax.set_ylabel("目标相对生物量 $B_{rel}$ (-)", color="#C0392B")
    ax.tick_params(axis="y", labelcolor="#C0392B")
    ax.axhline(1.0, color="#C0392B", lw=0.8, ls="--", alpha=0.6)
    ax.grid(alpha=0.3)
    ax.set_title("第一步：氮素供给 → 目标 $B_{rel}$", fontsize=11)

    ax2 = ax.twinx()
    ax2.scatter(d["n_supply"], d["stress_calibrated_pct"], s=58, marker="s",
                facecolor="none", edgecolor="#2471A3", linewidth=1.4, zorder=3)
    ax2.set_ylabel("标定出的肥力胁迫 (%)", color="#2471A3")
    ax2.tick_params(axis="y", labelcolor="#2471A3")
    ax2.set_ylim(0, 45)
    ax.legend(loc="lower right", fontsize=8)

    # (b) 氮素供给 → 产量
    ax = axes[1]
    for org, g in d.groupby("organic_t_ha"):
        ax.scatter(g["n_supply"], g["dry_yield_t_ha"], s=62,
                   color=COLORS.get(org, "#666"), label=f"有机肥 {org:g} t/ha",
                   edgecolor="white", linewidth=0.8, zorder=3)
        ax.plot(g["n_supply"], g["dry_yield_t_ha"], lw=1.2, alpha=0.55,
                color=COLORS.get(org, "#666"), zorder=2)
    for _, r in d.iterrows():
        ax.annotate(f"N{r['n_kg_ha']:g}", (r["n_supply"], r["dry_yield_t_ha"]),
                    textcoords="offset points", xytext=(4, -9), fontsize=7.5, color="#555")
    ax.set_xlabel("氮素供给 N_supply (kg N/ha)")
    ax.set_ylabel("模拟干产量 (t/ha)")
    ax.grid(alpha=0.3)
    ax.legend(fontsize=8, loc="lower right")
    ax.set_title("第二步：标定后跑出的产量响应", fontsize=11)

    plt.tight_layout()
    plt.savefig(RESULTS / "fig6_标定与响应.png", dpi=180)
    plt.close()


if __name__ == "__main__":
    flowchart()
    calibration_plot()
    print("已生成 results/fig5_流程示意.png 和 results/fig6_标定与响应.png")
