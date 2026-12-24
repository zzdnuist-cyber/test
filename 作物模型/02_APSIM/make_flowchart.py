# -*- coding: utf-8 -*-
"""
make_flowchart.py
=================
画一张整条模拟链路的示意图（教学用），输出 results/fig5_流程示意.png
"""
from __future__ import annotations

from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch

ROOT = Path(__file__).resolve().parent
RESULTS = ROOT / "results"

plt.rcParams["font.sans-serif"] = ["Microsoft YaHei", "SimHei", "DejaVu Sans"]
plt.rcParams["axes.unicode_minus"] = False


def main():
    fig, ax = plt.subplots(figsize=(11.5, 6.4))
    ax.set_xlim(0, 100)
    ax.set_ylim(0, 62)
    ax.axis("off")

    def box(x, y, w, h, text, fc, ec, fs=9.0, weight="normal"):
        ax.add_patch(FancyBboxPatch((x, y), w, h,
                                    boxstyle="round,pad=0.6,rounding_size=1.2",
                                    linewidth=1.2, facecolor=fc, edgecolor=ec))
        ax.text(x + w / 2, y + h / 2, text, ha="center", va="center",
                fontsize=fs, fontweight=weight, color="#1a1a1a", linespacing=1.5)

    def arrow(x1, y1, x2, y2, text=None, rad=0.0, color="#555555", ls="-", dy=1.4):
        ax.add_patch(FancyArrowPatch((x1, y1), (x2, y2),
                                     arrowstyle="-|>", mutation_scale=13,
                                     linewidth=1.3, color=color, linestyle=ls,
                                     connectionstyle=f"arc3,rad={rad}"))
        if text:
            ax.text((x1 + x2) / 2, (y1 + y2) / 2 + dy, text, ha="center",
                    va="center", fontsize=7.6, color=color,
                    bbox=dict(boxstyle="round,pad=0.15", fc="white", ec="none"))

    # ---- 1 原始数据 ----
    box(1, 41, 19, 11, "1土壤参数.xlsx\n剖面 B0/B15/B30\n初始水氮・施肥・灌溉・有机肥",
        "#FBEEE6", "#C0392B", 7.8)
    box(1, 25, 19, 11, "气象数据.xlsx\n2022 全年逐日\nSRAD・Tmax・Tmin・Pre・ET0",
        "#E8F4FD", "#2471A3", 7.8)
    arrow(20, 46.5, 26, 44.5)
    arrow(20, 30.5, 26, 33)

    # ---- 2 解析 ----
    box(26, 30, 14, 22,
        "parse_data.py\n\n单位统一\n缺参数补齐\nDOY 转日期\n拆管理事件表",
        "#F4F6F7", "#5D6D7E", 8.0)
    arrow(40, 41, 45, 41, "data/")

    # ---- 3 三个模块（耦合） ----
    box(45, 41, 21, 11,
        "soil_water.py\n分层水量平衡\n入渗・蒸发・蒸腾・排水",
        "#EAF7EA", "#1E8449", 8.2)
    box(45, 27, 21, 11,
        "soil_n.py\n土壤氮循环\n矿化・硝化・吸收・淋洗",
        "#FEF9E7", "#B7950B", 8.2)
    box(45, 13, 21, 11,
        "crop_oryza.py\n物候・生物量・LAI\n辐射截获 × RUE",
        "#FDF0E6", "#C0621B", 8.2)

    # 模块之间的逐日耦合
    arrow(55.5, 41, 55.5, 38.2, "供氮", color="#1E8449", ls="--", dy=0.6)
    arrow(51, 38.2, 51, 41, "需水", color="#1E8449", ls="--", dy=-0.6)
    arrow(66.5, 27, 66.5, 24.2, "供氮", color="#B7950B", ls="--", dy=0.6)
    arrow(61.5, 24.2, 61.5, 27, "需氮", color="#B7950B", ls="--", dy=-0.6)
    arrow(44, 19.5, 42.5, 40, "LAI/覆盖度", rad=-0.35, color="#C0621B", ls="--")

    box(45, 2, 21, 7, "run_apsim.py\n逐日耦合 · 12 个处理 · 守恒校验",
        "#EDE7F6", "#5E35B1", 8.2)
    arrow(55.5, 13, 55.5, 9.2)

    # 标出耦合环
    ax.text(69.5, 33, "三个模块\n按日循环\n互相喂参数", ha="left", va="center",
            fontsize=8.2, color="#7F8C8D", linespacing=1.6)

    # ---- 4 结果 ----
    arrow(66, 5.5, 73, 20, rad=-0.2)
    box(73, 14, 26, 27,
        "results/\n\nsummary_treatments.csv\n产量・生物量・吸氮・水氮平衡\n\ndaily_<处理>.csv\n逐日过程\n\nksat_sensitivity.csv\nfig1 ~ fig5",
        "#F4F6F7", "#5D6D7E", 8.0)

    ax.text(1, 60, "APSIM 口径的水稻模拟 —— 方法链路（Python 实现）",
            ha="left", va="center", fontsize=13, fontweight="bold", color="#1a1a1a")
    ax.text(1, 56.5, "注：按 APSIM 的 SoilWater / SoilN / Oryza 模块口径重写，非 APSIM 本体",
            ha="left", va="center", fontsize=8.5, color="#C0392B")

    plt.tight_layout()
    plt.savefig(RESULTS / "fig5_流程示意.png")
    plt.close()
    print("已生成", RESULTS / "fig5_流程示意.png")


if __name__ == "__main__":
    main()
