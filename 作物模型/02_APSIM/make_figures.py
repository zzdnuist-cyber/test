# -*- coding: utf-8 -*-
"""
make_figures.py
===============
从 results/ 里的汇总表与逐日过程表出图。

    python make_figures.py
"""
from __future__ import annotations

from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent
RESULTS = ROOT / "results"

plt.rcParams["font.sans-serif"] = ["Microsoft YaHei", "SimHei", "DejaVu Sans"]
plt.rcParams["axes.unicode_minus"] = False
plt.rcParams["figure.dpi"] = 110

COLORS = {"B0": "#2E5FA3", "B15": "#E08A2E", "B30": "#3E8E5A"}


def _summary() -> pd.DataFrame:
    d = pd.read_csv(RESULTS / "summary_treatments.csv")
    d["profile"] = d["scenario"].str.split("-").str[0]
    d["n_rate"] = d["n_fert_kgha"]
    return d


# ---------------------------------------------------------------------------
def fig1_yield_response(s: pd.DataFrame):
    fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.3))

    # 左：产量 - 施氮量
    for p in ["B0", "B15", "B30"]:
        sub = s[s["profile"] == p].sort_values("n_rate")
        axes[0].plot(sub["n_rate"], sub["grain_t_ha"], "o-", color=COLORS[p],
                     lw=2, ms=6, label=f"{p}（有机肥 {s[s.profile==p].organic_t_ha.iloc[0]:.0f} t/ha）")
    axes[0].set_xlabel("季施氮量 (kg N/ha)")
    axes[0].set_ylabel("籽粒产量 (t/ha，干重)")
    axes[0].set_title("产量的氮肥响应")
    axes[0].grid(alpha=0.3)
    axes[0].legend(fontsize=9)

    # 右：产量 - 有机肥（按氮水平分组）
    nrates = sorted(s["n_rate"].unique())
    x = np.arange(len(nrates))
    w = 0.26
    for k, p in enumerate(["B0", "B15", "B30"]):
        vals = [s[(s.profile == p) & (s.n_rate == n)].grain_t_ha.mean() for n in nrates]
        axes[1].bar(x + (k - 1) * w, vals, w, color=COLORS[p], label=p, alpha=0.9)
        for xi, v in zip(x + (k - 1) * w, vals):
            axes[1].text(xi, v + 0.08, f"{v:.2f}", ha="center", fontsize=7.5)
    axes[1].set_xticks(x)
    axes[1].set_xticklabels([f"N{n:g}" for n in nrates])
    axes[1].set_xlabel("施氮水平")
    axes[1].set_ylabel("籽粒产量 (t/ha)")
    axes[1].set_title("有机肥对产量的提升")
    axes[1].grid(alpha=0.3, axis="y")
    axes[1].legend(fontsize=9)

    plt.tight_layout()
    plt.savefig(RESULTS / "fig1_产量响应.png")
    plt.close()


# ---------------------------------------------------------------------------
def fig2_growth(s: pd.DataFrame):
    fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.3))
    picks = ["B0-N0", "B0-N150", "B30-N150"]
    styles = {"B0-N0": ("#2E5FA3", "--"), "B0-N150": ("#2E5FA3", "-"), "B30-N150": ("#3E8E5A", "-")}

    for tag in picks:
        f = RESULTS / f"daily_{tag}.csv"
        if not f.exists():
            continue
        d = pd.read_csv(f)
        d["date"] = pd.to_datetime(d["date"])
        c, ls = styles[tag]
        axes[0].plot(d["date"], d["lai"], ls, color=c, lw=1.8, label=tag)
        axes[1].plot(d["date"], d["biomass"] / 100.0, ls, color=c, lw=1.8, label=f"{tag} 地上部")
        axes[1].plot(d["date"], d["w_grain"] / 100.0, ":", color=c, lw=1.6, label=f"{tag} 籽粒")

    axes[0].set_ylabel("叶面积指数 LAI")
    axes[0].set_title("冠层发育")
    axes[1].set_ylabel("干物质 (t/ha)")
    axes[1].set_title("干物质累积")
    for a in axes:
        a.grid(alpha=0.3)
        a.legend(fontsize=8)
        a.tick_params(axis="x", rotation=25)
    plt.tight_layout()
    plt.savefig(RESULTS / "fig2_生长过程.png")
    plt.close()


# ---------------------------------------------------------------------------
def fig3_water(s: pd.DataFrame):
    tag = "B0-N150" if (RESULTS / "daily_B0-N150.csv").exists() else s["scenario"].iloc[0]
    d = pd.read_csv(RESULTS / f"daily_{tag}.csv")
    d["date"] = pd.to_datetime(d["date"])

    fig, axes = plt.subplots(2, 1, figsize=(9.5, 6.6), sharex=True)
    ax = axes[0]
    ax.bar(d["date"], d["rain"], color="#6FA8DC", width=0.8, label="降雨")
    ax.bar(d["date"], d["irrigation"], bottom=d["rain"], color="#3D85C6", width=0.8, label="灌溉")
    ax2 = ax.twinx()
    ax2.plot(d["date"], d["tr"], color="#C0392B", lw=1.6, label="蒸腾 Tr")
    ax2.plot(d["date"], d["es"], color="#E08A2E", lw=1.5, label="土面/水面蒸发 Es")
    ax.set_ylabel("水量输入 (mm/d)")
    ax2.set_ylabel("蒸散 (mm/d)")
    ax.set_title(f"逐日水分通量 —— {tag}")
    h1, l1 = ax.get_legend_handles_labels()
    h2, l2 = ax2.get_legend_handles_labels()
    ax.legend(h1 + h2, l1 + l2, fontsize=8, loc="upper right")
    ax.grid(alpha=0.3)

    ax = axes[1]
    for c, name, col in [("cum_rain", "累积降雨", "#6FA8DC"), ("cum_irrigation", "累积灌溉", "#3D85C6"),
                         ("cum_tr", "累积蒸腾", "#C0392B"), ("cum_es", "累积蒸发", "#E08A2E"),
                         ("cum_deep_perc", "累积深层渗漏", "#7F8C8D"), ("cum_runoff", "累积径流", "#9B59B6")]:
        if c in d:
            ax.plot(d["date"], d[c], color=col, lw=1.7, label=name)
    ax.set_ylabel("累积水量 (mm)")
    ax.legend(fontsize=8, ncol=2)
    ax.grid(alpha=0.3)
    ax.tick_params(axis="x", rotation=25)
    plt.tight_layout()
    plt.savefig(RESULTS / "fig3_水分平衡.png")
    plt.close()


# ---------------------------------------------------------------------------
def fig4_nitrogen(s: pd.DataFrame):
    fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.3))

    for p in ["B0", "B15", "B30"]:
        sub = s[s["profile"] == p].sort_values("n_rate")
        axes[0].plot(sub["n_rate"], sub["n_uptake_kgha"], "s-", color=COLORS[p], lw=2, ms=5, label=p)
    xs = np.linspace(0, 150, 50)
    axes[0].plot(xs, xs, "k--", lw=1, alpha=0.5, label="1:1（施肥全部被吸收）")
    axes[0].set_xlabel("季施氮量 (kg N/ha)")
    axes[0].set_ylabel("作物吸氮量 (kg N/ha)")
    axes[0].set_title("氮肥的作物吸收")
    axes[0].grid(alpha=0.3)
    axes[0].legend(fontsize=9)

    # 右：氮素去向（取三个 n=150 处理）
    sub = s[s["n_rate"] == 150].sort_values("organic_t_ha")
    labels = [f"{p}\nN150" for p in sub["profile"]]
    x = np.arange(len(sub))
    bot = np.zeros(len(sub))
    for col, name, c in [("n_uptake_kgha", "作物吸收", "#3E8E5A"),
                         ("n_leached_kgha", "淋洗损失", "#C0392B"),
                         ("n_residual_kgha", "土壤残留", "#E08A2E")]:
        v = sub[col].to_numpy(float)
        axes[1].bar(x, v, 0.55, bottom=bot, color=c, label=name, alpha=0.9)
        bot += v
    axes[1].set_xticks(x)
    axes[1].set_xticklabels(labels)
    axes[1].set_ylabel("氮量 (kg N/ha)")
    axes[1].set_title("氮素去向（均施氮 150 kg/ha）")
    axes[1].grid(alpha=0.3, axis="y")
    axes[1].legend(fontsize=9)

    plt.tight_layout()
    plt.savefig(RESULTS / "fig4_氮素平衡.png")
    plt.close()


# ---------------------------------------------------------------------------
def main():
    s = _summary()
    fig1_yield_response(s)
    fig2_growth(s)
    fig3_water(s)
    fig4_nitrogen(s)
    print("图已生成：", [p.name for p in sorted(RESULTS.glob("fig*.png"))])


if __name__ == "__main__":
    main()
