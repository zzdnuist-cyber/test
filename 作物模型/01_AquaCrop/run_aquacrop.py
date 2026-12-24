# -*- coding: utf-8 -*-
"""
run_aquacrop.py
===============
主流程：读数据 → 建 AquaCrop 输入 → 跑 3(有机肥) × 4(氮) = 12 个处理 → 出表和出图。

    python run_aquacrop.py

运行环境（专用隔离 venv）：
    C:\\Users\\Admin\\.workbuddy\\binaries\\python\\envs\\aquacrop\\Scripts\\python.exe
"""
from __future__ import annotations

import json
import sys
import traceback
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT))

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import rcParams

from aquacrop import (
    AquaCropModel,
    Crop,
    FieldMngt,
    InitialWaterContent,
    IrrigationManagement,
    Soil,
)

import config as C
import fertility as F
import parse_data as P

rcParams["font.sans-serif"] = ["Microsoft YaHei", "SimHei", "DejaVu Sans"]
rcParams["axes.unicode_minus"] = False

RESULTS = ROOT / C.RESULTS_DIRNAME
RESULTS.mkdir(exist_ok=True)

PROFILE_BY_RESIDUE = {1: "B0", 2: "B15", 3: "B30"}   # 试验编号 1/2/3 = 有机肥 0/15/30 t/ha


# ---------------------------------------------------------------------------
# 1. 输入构建
# ---------------------------------------------------------------------------
def build_weather(weather: pd.DataFrame) -> pd.DataFrame:
    """
    AquaCrop-OSPy 要的是 MinTemp/MaxTemp/Precipitation/ReferenceET/Date。

    ⚠ 列顺序不能随便改：模型内部是 `self._weather = weather_df.values` 然后按
    位置取 weather_step[0]=Tmin / [1]=Tmax / [2]=Precip / [3]=ET0。
    所以 Date 必须放在**最后一列**，否则第 0 列会被当成最低温，直接报
    "float 和 Timestamp 不能比较"。
    """
    df = pd.DataFrame(
        {
            "MinTemp": weather["Tmin_C"].astype(float),
            "MaxTemp": weather["Tmax_C"].astype(float),
            "Precipitation": weather["Pre_mm"].astype(float),
            "ReferenceET": weather["ET0_mm_d"].astype(float),
            "Date": pd.to_datetime(weather["date"]),
        }
    )
    df["ReferenceET"] = df["ReferenceET"].clip(lower=0.1)
    return df


def build_soil(profile: pd.DataFrame, ksat: float | None = None) -> Soil:
    """
    用实测分层容重/饱和含水量/田间持水量/萎蔫点建自定义土壤。
    Ksat 数据里没有，默认取 config 里的 FAO 粘壤土值；敏感性分析时可传入别的值。
    """
    ksat = C.KSAT_MM_D if ksat is None else float(ksat)
    dz = ((profile["bottom_cm"] - profile["top_cm"]) / 100.0).tolist()
    soil = Soil("custom", dz=dz)
    soil.cn = C.CURVE_NUMBER
    soil.calc_cn = 0
    for _, r in profile.iterrows():
        soil.add_layer(
            thickness=float(r["bottom_cm"] - r["top_cm"]) / 100.0,
            thWP=float(r["WP"]),
            thFC=float(r["FC"]),
            thS=float(r["SAT"]),
            Ksat=ksat,
            penetrability=C.PENETRABILITY,
        )
    return soil


def build_crop(stress_pct: float = 0.0) -> Crop:
    """每个处理都新建一个 Crop，避免处理之间状态串味。"""
    crop = Crop(C.CROP_NAME, C.TRANSPLANT_MMDD, C.HARVEST_MMDD)

    # 密度与幼苗大小 -> 模型自己算 CC0 = PlantPop × SeedSize × 1e-8
    crop.PlantPop = C.PLANT_POP_HA
    crop.SeedSize = C.SEEDLING_CC_CM2

    # 生育期日历（日历天数模式）
    crop.CalendarType = 1
    crop.SwitchGDD = 0
    for k, v in C.CROP_CALENDAR.items():
        setattr(crop, k, float(v))

    if C.CDC_CD_OVERRIDE:
        crop.CDC_CD = float(C.CDC_CD_OVERRIDE)
        crop.CDC = crop.CDC_CD

    crop.calculate_additional_params()   # 重算 CC0 / p_up / p_lo / SxTop...

    if C.RUN_FERTILITY and stress_pct > 0:
        F.apply_fertility_stress(crop, stress_pct)
    return crop


def build_irrigation(irr: pd.DataFrame) -> IrrigationManagement:
    sched = irr[["date", "amount_mm"]].copy()
    sched["Date"] = pd.to_datetime(sched["date"])
    sched = sched.rename(columns={"amount_mm": "Depth"})[["Date", "Depth"]]
    im = IrrigationManagement(
        irrigation_method=C.IRRIGATION_METHOD,
        WetSurf=C.IRR_WETSURF,
        AppEff=C.IRR_APP_EFF,
        MaxIrr=C.MAX_IRR_MM,
        Schedule=sched,
    )
    im.Schedule = sched
    return im


def build_initial_water(initial: pd.DataFrame) -> InitialWaterContent:
    """初始体积含水率按土层给（数据是 10 层 × 10cm）。"""
    return InitialWaterContent(
        wc_type="Num",
        method="Layer",
        depth_layer=[int(i) + 1 for i in range(len(initial))],
        value=[float(v) for v in initial["SH2O"]],
    )


# ---------------------------------------------------------------------------
# 2. 单次模拟
# ---------------------------------------------------------------------------
def run_one(weather_df, profile, initial, irr_df, stress_pct, tag, ksat=None):
    soil = build_soil(profile, ksat=ksat)
    crop = build_crop(stress_pct)
    irrigation = build_irrigation(irr_df)
    field = FieldMngt(bunds=C.BUNDS, z_bund=C.BUND_HEIGHT_M, bund_water=0)
    ini_wc = build_initial_water(initial)

    model = AquaCropModel(
        sim_start_time=C.TRANSPLANT_DATE,
        sim_end_time=C.HARVEST_DATE,
        weather_df=weather_df,
        soil=soil,
        crop=crop,
        initial_water_content=ini_wc,
        irrigation_management=irrigation,
        field_management=field,
    )
    model.run_model(till_termination=True)
    return model


def peak_biomass_t_ha(weather_df, profile, initial, irr_df, stress_pct, ksat=None) -> float:
    """
    只跑一次、只取收获前最大生物量（t/ha）——标定循环里用，不落盘。
    """
    m = run_one(weather_df, profile, initial, irr_df, stress_pct, "calib", ksat=ksat)
    return float(m.get_crop_growth()["biomass"].max()) / 100.0


def calibrate_stress(target_brel, b_ref, weather_df, profile, initial, irr_df,
                     ksat=None, tol=2e-3, max_iter=16) -> tuple[float, float]:
    """
    给定目标相对生物量 B_rel，反解出应施加的肥力胁迫水平 s (%)。

    这就是 AquaCrop 官方肥力标定干的事（Reference Manual Ch.2）：
    用户给 B_rel = B_stress/B_ref，模型反复迭代找到对应的 4 个胁迫系数。
    这里用二分法，因为 B(s) 关于 s 单调递减。

    返回 (s, 实际达到的 B_rel)。
    """
    if target_brel >= 1.0 or b_ref <= 0:
        return 0.0, 1.0

    def b_rel_of(s):
        return peak_biomass_t_ha(weather_df, profile, initial, irr_df, s, ksat) / b_ref

    lo, hi = 0.0, 100.0
    s = 0.0
    for _ in range(max_iter):
        s = 0.5 * (lo + hi)
        got = b_rel_of(s)
        if got > target_brel:
            lo = s
        else:
            hi = s
        if abs(got - target_brel) < tol:
            break
    return round(s, 2), round(b_rel_of(s), 4)


def collect(model, tag, sim_start, weather_df=None):
    stats = model.get_simulation_results()
    flux = model.get_water_flux().copy()
    growth = model.get_crop_growth().copy()
    storage = model.get_water_storage().copy()

    dates = pd.date_range(sim_start, periods=len(flux), freq="D")
    flux.insert(0, "Date", dates)
    growth.insert(0, "Date", dates)
    storage.insert(0, "Date", dates)

    daily = growth.merge(
        flux.drop(columns=["time_step_counter", "season_counter", "dap"]),
        on="Date", how="left")
    daily = daily.merge(
        storage.drop(columns=["time_step_counter", "growing_season", "dap"]),
        on="Date", how="left")
    if weather_df is not None:
        daily = daily.merge(weather_df[["Date", "Precipitation"]], on="Date", how="left")

    # 收获后模型会把后面几天清零，剪掉这段尾巴再落盘
    hstep = int(stats["Harvest Date (Step)"].iloc[0])
    daily = daily.iloc[: hstep + 1].reset_index(drop=True)
    daily.to_csv(RESULTS / f"daily_{tag}.csv", index=False, encoding="utf-8-sig")

    # 收获后模型会把后面几天清零，所以取过程最大值 / 收获前的值
    hstep = int(stats["Harvest Date (Step)"].iloc[0])
    g_valid = growth.iloc[: hstep + 1]
    row = dict(
        scenario=tag,
        dry_yield_t_ha=float(stats["Dry yield (tonne/ha)"].iloc[0]),
        fresh_yield_t_ha=float(stats["Fresh yield (tonne/ha)"].iloc[0]),
        yield_potential_t_ha=float(stats["Yield potential (tonne/ha)"].iloc[0]),
        harvest_date=str(stats["Harvest Date (YYYY/MM/DD)"].iloc[0])[:10],
        harvest_step=hstep,
        irrigation_mm=float(stats["Seasonal irrigation (mm)"].iloc[0]),
        biomass_t_ha=float(growth["biomass"].max()) / 100.0,      # g/m2 -> t/ha (1 t/ha = 100 g/m2)
        biomass_ns_t_ha=float(growth["biomass_ns"].max()) / 100.0,
        tr_mm=float(flux["Tr"].sum()),
        es_mm=float(flux["Es"].sum()),
        runoff_mm=float(flux["Runoff"].sum()),
        deepperc_mm=float(flux["DeepPerc"].sum()),
        infil_mm=float(flux["Infl"].sum()),
        rain_mm=float(daily["Precipitation"].sum()) if "Precipitation" in daily else float("nan"),
        ccx_sim=float(growth["canopy_cover"].max()),
        hi_final=float(g_valid["harvest_index"].iloc[-1]),
        wp_kg_m3=round(float(stats["Dry yield (tonne/ha)"].iloc[0]) * 1000.0
                       / max(float(flux["Tr"].sum()) * 10.0, 1e-6), 3),  # kg 干物质 / m3 蒸腾
    )
    return row, daily


# ---------------------------------------------------------------------------
# 3. 画图
# ---------------------------------------------------------------------------
def make_figures(summary: pd.DataFrame, daily_map: dict):
    # (a) 产量：氮 × 有机肥
    pivot = summary.pivot_table(index="n_kg_ha", columns="organic_t_ha",
                                values="dry_yield_t_ha")
    ax = pivot.plot(kind="bar", figsize=(8, 4.6), width=0.78,
                    color=["#8B0000", "#D2691E", "#C9A227"])
    ax.set_xlabel("施氮量 (kg N/ha)")
    ax.set_ylabel("模拟干产量 (t/ha)")
    ax.set_title("AquaCrop 模拟产量：氮 × 有机肥投入")
    ax.legend(title="有机物料 (t/ha)", fontsize=8)
    ax.grid(axis="y", alpha=0.3)
    plt.tight_layout()
    plt.savefig(RESULTS / "fig1_产量_氮x有机肥.png", dpi=180)
    plt.close()

    # (b) 冠层覆盖度过程 + 生物量累积
    fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.6))
    show = ["B0-N0", "B0-N150", "B30-N0", "B30-N150"]
    colors = ["#C0392B", "#E67E22", "#2E86C1", "#1E8449"]
    for (tag, d), col in zip([(t, daily_map[t]) for t in show if t in daily_map], colors):
        axes[0].plot(pd.to_datetime(d["Date"]), d["canopy_cover"], label=tag, lw=1.7, color=col)
        axes[1].plot(pd.to_datetime(d["Date"]), d["biomass"], label=tag, lw=1.7, color=col)
    axes[0].set_title("冠层覆盖度过程")
    axes[0].set_ylabel("CC (-)")
    axes[1].set_title("地上生物量累积")
    axes[1].set_ylabel("生物量 (g/m²)")
    axes[1].axhline(0, color="k", lw=0.5)
    for a in axes:
        a.legend(fontsize=8)
        a.grid(alpha=0.3)
        a.tick_params(axis="x", rotation=30)
    plt.tight_layout()
    plt.savefig(RESULTS / "fig2_冠层与生物量过程.png", dpi=180)
    plt.close()

    # (c) 水分通量：逐日 + 累积
    tag = "B0-N150" if "B0-N150" in daily_map else list(daily_map)[0]
    d = daily_map[tag]
    x = pd.to_datetime(d["Date"])
    fig, axes = plt.subplots(3, 1, figsize=(9.5, 7.6), sharex=True)
    axes[0].plot(x, d["Tr"], label="作物蒸腾 Tr", lw=1.5, color="#C0392B")
    axes[0].plot(x, d["Es"], label="土面蒸发 Es", lw=1.5, color="#E67E22")
    axes[0].set_ylabel("mm/d")
    axes[0].set_title(f"逐日水分通量 —— {tag}")
    axes[0].legend(fontsize=8)
    axes[0].grid(alpha=0.3)

    axes[1].bar(x, d["IrrDay"], label="灌溉", color="#4A90D9", width=0.8)
    if "Precipitation" in d:
        axes[1].bar(x, d["Precipitation"], label="降雨", color="#7FBF7F", width=0.8)
    axes[1].set_ylabel("mm/d")
    axes[1].legend(fontsize=8)
    axes[1].grid(alpha=0.3)

    for col, name, c in [("Tr", "蒸腾", "#C0392B"), ("Es", "蒸发", "#E67E22"),
                         ("Runoff", "地表径流", "#27AE60"),
                         ("DeepPerc", "深层渗漏", "#8E44AD")]:
        axes[2].plot(x, d[col].cumsum(), label=f"累积{name}", lw=1.6, color=c)
    axes[2].set_ylabel("累积 mm")
    axes[2].legend(fontsize=8)
    axes[2].grid(alpha=0.3)
    axes[2].tick_params(axis="x", rotation=30)
    plt.tight_layout()
    plt.savefig(RESULTS / "fig3_水分通量.png", dpi=180)
    plt.close()

    # (d) 土壤含水率剖面（选几个日期）
    th_cols = [c for c in d.columns if c.startswith("th") and c[2:].isdigit()]
    if th_cols:
        fig, ax = plt.subplots(figsize=(4.6, 5))
        depths = [(i + 0.5) * 10 for i in range(len(th_cols))]
        picks = [0, len(d) // 4, len(d) // 2, 3 * len(d) // 4, len(d) - 1]
        for i in picks:
            ax.plot(d.iloc[i][th_cols].values.astype(float), depths,
                    marker="o", ms=3, lw=1.4,
                    label=str(pd.to_datetime(d.iloc[i]["Date"]).date()))
        ax.invert_yaxis()
        ax.set_xlabel("体积含水率 (cm³/cm³)")
        ax.set_ylabel("深度 (cm)")
        ax.set_title(f"土壤水分剖面演变 —— {tag}")
        ax.legend(fontsize=8)
        ax.grid(alpha=0.3)
        plt.tight_layout()
        plt.savefig(RESULTS / "fig4_土壤水分剖面.png", dpi=180)
        plt.close()


# ---------------------------------------------------------------------------
# 4. 主流程
# ---------------------------------------------------------------------------
def main():
    print(">>> 读原始数据 ...")
    dat = P.parse_all(verbose=False)
    profiles, initial, fert_df, irr_df, res_df = (
        dat["profiles"], dat["initial"], dat["fertilizer"],
        dat["irrigation"], dat["residue"],
    )
    weather_df = build_weather(dat["weather"])

    # 有机物料氮：施用量 × 含氮率
    org_n = {
        int(r["treatment"]): float(r["amount_kgha"] or 0) * float(r["N_pct"] or 0) / 100.0
        for _, r in res_df.iterrows()
    }
    org_amt = {
        int(r["treatment"]): float(r["amount_kgha"] or 0) / 1000.0
        for _, r in res_df.iterrows()
    }
    # 化肥氮：处理 1~4 各出现两次（6/19、6/24）。
    # 口径见 config.FERT_RATE_MODE，默认取档位（不把两次相加）。
    fert_grp = fert_df.groupby("treatment")["N_kgha"]
    if C.FERT_RATE_MODE == "sum":
        fert_n = fert_grp.sum().to_dict()
    else:
        fert_n = fert_grp.max().to_dict()

    # 各剖面初始矿质氮
    soil_n = {name: F.soil_mineral_n(df, initial) for name, df in profiles.items()}

    # ---- 各剖面的"无肥力胁迫"参考生物量 B_ref ----
    print("\n>>> 计算各土壤剖面的参考生物量 B_ref（肥力胁迫 = 0）...")
    b_ref = {}
    for pname, pdf in profiles.items():
        b_ref[pname] = peak_biomass_t_ha(weather_df, pdf, initial, irr_df, 0.0)
        print(f"  {pname}: B_ref = {b_ref[pname]:.2f} t/ha")

    # 建立 12 个处理
    combos = []
    for res_id, pname in PROFILE_BY_RESIDUE.items():
        for fert_id, n_rate in sorted(fert_n.items()):
            n_supply = F.n_supply_kg_ha(soil_n[pname], n_rate, org_n[res_id])
            combos.append(
                dict(
                    tag=f"{pname}-N{n_rate:g}",
                    profile=pname,
                    residue_id=res_id,
                    organic_t_ha=org_amt[res_id],
                    organic_n_kgha=round(org_n[res_id], 1),
                    n_kg_ha=float(n_rate),
                    soil_mineral_n=soil_n[pname],
                    n_supply=round(n_supply, 1),
                    b_rel_target=round(F.brel_from_n(n_supply), 4),
                    stress_target_pct=round(F.stress_from_n(n_supply), 1),
                    b_ref_t_ha=round(b_ref[pname], 2),
                )
            )
    combos_df = pd.DataFrame(combos)
    combos_df.to_csv(RESULTS / "fertility_stress_table.csv",
                     index=False, encoding="utf-8-sig")
    print(combos_df.to_string(index=False))

    print("\n>>> 标定肥力胁迫水平 + 正式模拟 ...")
    rows, daily_map, failures = [], {}, []
    sim_start = pd.Timestamp(C.TRANSPLANT_DATE.replace("/", "-"))
    for c in combos:
        try:
            # 目标 B_rel -> 反解胁迫水平（AquaCrop 官方标定流程）
            s_eff, b_rel_got = calibrate_stress(
                c["b_rel_target"], b_ref[c["profile"]],
                weather_df, profiles[c["profile"]], initial, irr_df)
            model = run_one(weather_df, profiles[c["profile"]], initial,
                            irr_df, s_eff, c["tag"])
            row, daily = collect(model, c["tag"], sim_start, weather_df)
            row.update({k: v for k, v in c.items() if k != "tag"})
            row["stress_calibrated_pct"] = s_eff
            row["b_rel_simulated"] = b_rel_got
            rows.append(row)
            daily_map[c["tag"]] = daily
            print(f"  [OK] {c['tag']:>10}  目标B_rel {c['b_rel_target']:.3f} -> "
                  f"标定胁迫 {s_eff:>5.1f}%  |  产量 {row['dry_yield_t_ha']:.2f} t/ha  "
                  f"生物量 {row['biomass_t_ha']:.2f} t/ha  收获 {row['harvest_date']}")
        except Exception as exc:  # noqa: BLE001
            failures.append((c["tag"], repr(exc)))
            print(f"  [FAIL] {c['tag']}: {exc}")
            traceback.print_exc()

    # ---- Ksat 敏感性：基准处理 B0-N150 在 3 个 Ksat 下的水量平衡 ----
    print("\n>>> Ksat 敏感性（B0-N150）...")
    sens_rows = []
    base = [c for c in combos if c["profile"] == "B0" and c["n_kg_ha"] == max(fert_n.values())]
    if base:
        b = base[0]
        s_base, _ = calibrate_stress(b["b_rel_target"], b_ref["B0"],
                                     weather_df, profiles["B0"], initial, irr_df)
        for ks in C.KSAT_SENSITIVITY:
            try:
                m = run_one(weather_df, profiles["B0"], initial, irr_df,
                            s_base, f"B0-N{b['n_kg_ha']:g}-Ksat{ks:g}", ksat=ks)
                r, _ = collect(m, f"Ksat{ks:g}", sim_start, weather_df)
                r["ksat_mm_d"] = ks
                sens_rows.append(r)
                print(f"  [OK] Ksat={ks:>6.1f} mm/d  产量 {r['dry_yield_t_ha']:.2f}  "
                      f"深层渗漏 {r['deepperc_mm']:.0f} mm  蒸腾 {r['tr_mm']:.0f} mm")
            except Exception as exc:  # noqa: BLE001
                print(f"  [FAIL] Ksat={ks}: {exc}")
        if sens_rows:
            pd.DataFrame(sens_rows).to_csv(RESULTS / "ksat_sensitivity.csv",
                                           index=False, encoding="utf-8-sig")

    summary = pd.DataFrame(rows)
    if len(summary):
        # 处理列顺序
        first = ["scenario", "profile", "organic_t_ha", "n_kg_ha",
                 "stress_target_pct", "stress_calibrated_pct",
                 "b_rel_target", "b_rel_simulated",
                 "soil_mineral_n", "organic_n_kgha", "n_supply", "b_ref_t_ha",
                 "dry_yield_t_ha", "biomass_t_ha", "yield_potential_t_ha",
                 "irrigation_mm", "rain_mm", "tr_mm", "es_mm", "runoff_mm",
                 "deepperc_mm", "infil_mm", "wp_kg_m3", "ccx_sim", "hi_final",
                 "harvest_date"]
        cols = [c for c in first if c in summary.columns] + \
               [c for c in summary.columns if c not in first]
        summary = summary[cols].sort_values(["organic_t_ha", "n_kg_ha"])
        summary.to_csv(RESULTS / "summary_treatments.csv",
                       index=False, encoding="utf-8-sig")
        print("\n>>> 汇总")
        print(summary[["scenario", "stress_calibrated_pct", "dry_yield_t_ha",
                       "biomass_t_ha", "tr_mm", "irrigation_mm",
                       "harvest_date"]].to_string(index=False))

        print("\n>>> 出图 ...")
        make_figures(summary, daily_map)

    if failures:
        print("\n失败的处理：", failures)

    (RESULTS / "run_meta.json").write_text(
        json.dumps(dict(n_combos=len(combos), n_ok=len(rows),
                        failures=failures, crop=C.CROP_NAME,
                        transplant=C.TRANSPLANT_DATE, harvest=C.HARVEST_DATE,
                        ksat_mm_d=C.KSAT_MM_D),
                   ensure_ascii=False, indent=2), encoding="utf-8")
    print("\n>>> 完成，结果在", RESULTS)
    return summary


if __name__ == "__main__":
    main()
