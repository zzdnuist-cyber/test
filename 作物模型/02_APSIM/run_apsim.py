# -*- coding: utf-8 -*-
"""
run_apsim.py
============
主流程：读 data/ → 组装土壤水 / 土壤氮 / 水稻三个模块 → 跑 3(有机肥) × 4(氮) = 12 个处理
                → 输出逐日过程与汇总，并做水量、氮量守恒校验。

    python run_apsim.py

运行环境（专用隔离 venv）：
    C:\\Users\\Admin\\.workbuddy\\binaries\\python\\envs\\aquacrop\\Scripts\\python.exe

逐日耦合顺序（跟 APSIM 各模块的调用顺序一致）：
    1. 田间管理事件：施肥 / 灌溉
    2. 土壤水 step（用昨日 LAI 推的冠层覆盖度拆分 ET0）
    3. 由蒸腾满足度得到水分胁迫因子 f_water
    4. 水稻算氮需求 → 土壤氮 step（矿化/硝化/吸收/淋洗）
    5. 水稻 step（用实际吸氮与 f_water 更新物候、生物量、LAI）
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

import config as C
from crop_oryza import Oryza
from soil_n import SoilN
from soil_water import SoilWater

DATA = ROOT / C.DATA_DIRNAME
RESULTS = ROOT / C.RESULTS_DIRNAME
RESULTS.mkdir(exist_ok=True)

PROFILE_ORDER = ["B0", "B15", "B30"]          # 对应有机物料表处理 1/2/3
N_LEVELS = C.N_LEVELS                          # 对应施肥表处理 1/2/3/4


# ---------------------------------------------------------------------------
# 读数据
# ---------------------------------------------------------------------------
def load_data() -> dict:
    d = {}
    d["profiles"] = {p: pd.read_csv(DATA / f"soil_{p}.csv") for p in PROFILE_ORDER}
    d["initial"] = pd.read_csv(DATA / "initial_conditions.csv")
    d["fert"] = pd.read_csv(DATA / "fertilizer.csv")
    d["irr"] = pd.read_csv(DATA / "irrigation.csv")
    d["residue"] = pd.read_csv(DATA / "residue.csv")
    wx = pd.read_csv(DATA / "weather.csv")
    wx["date"] = pd.to_datetime(wx["date"])
    d["weather"] = wx
    return d


def build_events(data: dict):
    """把管理表整理成 {日期: 量} 的字典。"""
    irr = data["irr"].copy()
    irr["date"] = pd.to_datetime(irr["date"])
    irrig_map = irr.groupby(irr["date"].dt.strftime("%Y-%m-%d"))["amount_mm"].sum().to_dict()

    fert = data["fert"].copy()
    fert["date"] = pd.to_datetime(fert["date"])
    # 每个施肥处理 → 日期列表
    fert_by_treat = {}
    for tid, g in fert.groupby("treatment"):
        vals = g["N_kgha"].astype(float)
        if C.FERT_RATE_MODE == "sum":        # 每次都是表里的量，季总量 = 两次相加
            per_event = float(vals.iloc[0])
            total = float(vals.sum())
        else:                                # level：表里数值就是季总量，分次摊开
            total = float(vals.iloc[0])
            per_event = total / len(g)
        fert_by_treat[int(tid)] = {
            "per_event": per_event,
            "total": total,
            "dates": [d.strftime("%Y-%m-%d") for d in g["date"]],
        }

    res = data["residue"].copy()
    res_by_treat = {
        int(r["treatment"]): (float(r["amount_kgha"]), float(r["N_pct"]))
        for _, r in res.iterrows()
    }
    return irrig_map, fert_by_treat, res_by_treat


# ---------------------------------------------------------------------------
# 单个处理
# ---------------------------------------------------------------------------
def run_one(profile_name: str, organic_kgha: float, organic_n_pct: float,
            fert_rate: float, fert_dates: list[str],
            weather: pd.DataFrame, initial: pd.DataFrame,
            irrig_map: dict, tag: str, ksat: float | None = None) -> tuple[dict, pd.DataFrame]:
    prof = pd.read_csv(DATA / f"soil_{profile_name}.csv")

    sw = SoilWater(prof, ksat=ksat)
    sh2o = initial["SH2O"].to_numpy(dtype=float, copy=True)
    if C.INIT_WATER_SAME_RELATIVE and profile_name != C.INIT_WATER_ANCHOR:
        # 初始含水率实测只有一套（对应 B0）。直接把 B0 的绝对体积含水率
        # 套到持水能力不同的 B15/B30 上，会让 B30 一开始就处于人为的干旱状态。
        # 这里按“相同的相对有效水”折算：f = (SH2O-LL)/(DUL-LL) 保持不变。
        anc = pd.read_csv(DATA / f"soil_{C.INIT_WATER_ANCHOR}.csv")
        k = min(len(sh2o), len(anc))
        f = (sh2o[:k] - anc["WP"].to_numpy(float)[:k]) / \
            (anc["FC"].to_numpy(float)[:k] - anc["WP"].to_numpy(float)[:k])
        sh2o[:k] = prof["WP"].to_numpy(float)[:k] + \
            (prof["FC"].to_numpy(float)[:k] - prof["WP"].to_numpy(float)[:k]) * f
    sw.initialise(sh2o)

    sn = SoilN(prof, sw.dz_mm)
    sn.initialise(initial["SNO3"].to_numpy(float), initial["SNH4"].to_numpy(float))
    if organic_kgha > 0:
        sn.add_organic(organic_kgha, organic_n_pct)

    crop = Oryza()
    crop.initialise()

    # 只跑移栽→收获这一段
    wx = weather[(weather["date"] >= pd.Timestamp(C.SIM_START))
                 & (weather["date"] <= pd.Timestamp(C.HARVEST_DATE))].reset_index(drop=True)

    n0_soil = sn.no3.sum() + sn.nh4.sum()
    n0_org = sn.fom_n
    n0_soilorg = sn.soil_org_n.sum()      # 土壤有机氮库（矿化的来源）
    water_in_total = 0.0
    sw0 = sw.sw_total_mm + sw.state.pond_mm

    daily, first_flower = [], None
    for _, w in wx.iterrows():
        day = w["date"].strftime("%Y-%m-%d")
        tmax, tmin = float(w["Tmax_C"]), float(w["Tmin_C"])
        srad, rain, et0 = float(w["SRAD_MJ_m2_d"]), float(w["Pre_mm"]), float(w["ET0_mm_d"])
        tmean = (tmax + tmin) / 2.0

        # --- 1. 管理事件 ---
        irrig = float(irrig_map.get(day, 0.0))
        if day in fert_dates:
            sn.add_fertiliser(fert_rate)
        water_in_total += rain + irrig

        # --- 2. 土壤水 ---
        wflux = sw.step(rain, irrig, et0, crop.st.lai, crop.cover)

        # --- 3. 水分胁迫因子 ---
        ep = et0 * crop.cover
        f_water = 1.0 if ep <= 1e-9 else min(1.0, wflux["tr"] / ep)

        # --- 4. 氮素：需求 -> 供给 --------
        demand = crop.n_demand_kgha()
        nflux = sn.step(sw.layer_relative_water(), tmean,
                        sw.last_drain, sw.state.sw_mm, demand)

        # --- 5. 作物 ---
        cflux = crop.step(tmax, tmin, srad, f_water, nflux["uptake"])
        if first_flower is None and crop.st.flowering:
            first_flower = day

        d = dict(date=w["date"], tmean=tmean, rain=rain, irrigation=irrig, et0=et0,
                 dvs=cflux["dvs"], lai=cflux["lai"],
                 w_leaf=cflux["w_leaf"], w_stem=cflux["w_stem"], w_grain=cflux["w_grain"],
                 biomass=cflux["biomass"], grain_t_ha=cflux["grain_t_ha"], hi=cflux["hi"],
                 n_uptake_g_m2=cflux["n_uptake_cum"], n_stress=cflux["n_stress"],
                 par_int=cflux["par_int"], dw=cflux["dw"],
                 f_temp=cflux["f_temp"], f_water=cflux["f_water"], f_n=cflux["f_n"],
                 es=wflux["es"], tr=wflux["tr"], runoff=wflux["runoff"],
                 deep_perc=wflux["deep_perc"], pond=wflux["pond"],
                 paw=wflux["paw"], sw_total=wflux["sw_total"], esw=wflux["esw"],
                 no3_total=float(sn.no3.sum()), nh4_total=float(sn.nh4.sum()),
                 n_miner=nflux["mineralisation"], n_nitrif=nflux["nitrification"],
                 n_leach=nflux["leached"], n_uptake_flux=nflux["uptake"])
        daily.append(d)

    daily = pd.DataFrame(daily)
    for c in ["rain", "irrigation", "es", "tr", "runoff", "deep_perc"]:
        daily[f"cum_{c}"] = daily[c].cumsum()

    # ---- 守恒校验 ----
    water_out = daily[["es", "tr", "runoff", "deep_perc"]].sum().sum()
    sw_end = sw.sw_total_mm + sw.state.pond_mm
    water_balance_err = water_in_total - water_out - (sw_end - sw0)

    n_out = sn.cum["leach"] + sn.cum["uptake"]
    n_end = sn.no3.sum() + sn.nh4.sum() + sn.fom_n + sn.soil_org_n.sum()
    n_balance_err = (n0_soil + n0_org + n0_soilorg + sn.cum["fert"] - n_out - n_end)

    row = dict(
        scenario=tag,
        profile=profile_name,
        organic_t_ha=organic_kgha / 1000.0,
        organic_n_kgha=organic_kgha * organic_n_pct / 100.0,
        n_fert_kgha=fert_rate * len(fert_dates),
        grain_t_ha=float(daily["grain_t_ha"].iloc[-1]) if len(daily) else np.nan,
        biomass_t_ha=float(daily["biomass"].iloc[-1]) / 100.0 if len(daily) else np.nan,
        max_lai=float(daily["lai"].max()) if len(daily) else np.nan,
        hi_final=float(daily["hi"].iloc[-1]) if len(daily) else np.nan,
        flowering_date=first_flower,
        n_uptake_kgha=float(daily["n_uptake_g_m2"].iloc[-1]) * 10.0 if len(daily) else np.nan,
        n_mineralised_kgha=sn.cum["miner"],
        n_leached_kgha=sn.cum["leach"],
        n_fert_total=sn.cum["fert"],
        n_organic_total=sn.cum["organic"],
        n_residual_kgha=float(sn.no3.sum() + sn.nh4.sum() + sn.fom_n),
        n_soilorg_mineralised=float(n0_soilorg - sn.soil_org_n.sum()),
        rain_mm=float(daily["rain"].sum()) if len(daily) else 0.0,
        irrigation_mm=float(daily["irrigation"].sum()) if len(daily) else 0.0,
        tr_mm=float(daily["tr"].sum()) if len(daily) else 0.0,
        es_mm=float(daily["es"].sum()) if len(daily) else 0.0,
        runoff_mm=float(daily["runoff"].sum()) if len(daily) else 0.0,
        deep_perc_mm=float(daily["deep_perc"].sum()) if len(daily) else 0.0,
        water_balance_err_mm=float(water_balance_err),
        n_balance_err_kgha=float(n_balance_err),
        n_days=len(daily),
    )
    daily.insert(0, "scenario", tag)
    return row, daily


# ---------------------------------------------------------------------------
# 主流程
# ---------------------------------------------------------------------------
def main():
    data = load_data()
    irrig_map, fert_by_treat, res_by_treat = build_events(data)
    weather, initial = data["weather"], data["initial"]

    combos = []
    for i, pname in enumerate(PROFILE_ORDER):
        res_id = i + 1
        organic_kgha, organic_n_pct = res_by_treat.get(res_id, (0.0, 0.0))
        for j, n_rate in enumerate(N_LEVELS):
            fert_id = j + 1
            info = fert_by_treat.get(fert_id, {})
            rate = info.get("per_event", n_rate)      # 每次施用量
            total = info.get("total", n_rate)         # 季施氮总量（用于命名）
            dates = info.get("dates", [])
            # 6/19 那一次在移栽前一天，挪到模拟首日
            dates = [max(d, C.SIM_START) for d in dates]
            combos.append(dict(
                tag=f"{pname}-N{total:g}", profile=pname,
                organic_kgha=organic_kgha, organic_n_pct=organic_n_pct,
                fert_rate=rate, fert_dates=dates,
            ))

    print(f">>> 共 {len(combos)} 个处理：{len(PROFILE_ORDER)} 有机肥水平 × {len(N_LEVELS)} 氮水平")
    print(f"    模拟期 {C.SIM_START} ~ {C.HARVEST_DATE}")
    print()

    rows, dailies, failures = [], {}, []
    for c in combos:
        try:
            row, daily = run_one(c["profile"], c["organic_kgha"], c["organic_n_pct"],
                                 c["fert_rate"], c["fert_dates"], weather, initial,
                                 irrig_map, c["tag"])
            rows.append(row)
            dailies[c["tag"]] = daily
            daily.to_csv(RESULTS / f"daily_{c['tag']}.csv", index=False, encoding="utf-8-sig")
            print(f"  [OK] {c['tag']:>10}  产量 {row['grain_t_ha']:.2f} t/ha   "
                  f"生物量 {row['biomass_t_ha']:.2f} t/ha   吸氮 {row['n_uptake_kgha']:.1f} kg/ha   "
                  f"最大LAI {row['max_lai']:.2f}")
        except Exception as exc:  # noqa: BLE001
            failures.append((c["tag"], repr(exc)))
            print(f"  [FAIL] {c['tag']}: {exc}")
            traceback.print_exc()

    if not rows:
        print("没有成功跑完的处理")
        return None

    summary = pd.DataFrame(rows).sort_values(["organic_t_ha", "n_fert_kgha"])
    # 表观氮肥回收率（差值法）：同一剖面内，(施氮处理吸氮 - 不施氮处理吸氮) / 施氮量
    base = summary[summary["n_fert_kgha"] == 0].set_index("profile")["n_uptake_kgha"]
    summary["n_recovery_pct"] = [
        np.nan if r["n_fert_kgha"] == 0
        else 100.0 * (r["n_uptake_kgha"] - base.get(r["profile"], np.nan)) / r["n_fert_kgha"]
        for _, r in summary.iterrows()
    ]
    summary.to_csv(RESULTS / "summary_treatments.csv", index=False, encoding="utf-8-sig")

    # ---- 守恒校验摘要 ----
    print("\n>>> 守恒校验（应接近 0）")
    print(f"    水量最大误差 {summary['water_balance_err_mm'].abs().max():.3e} mm")
    print(f"    氮量最大误差 {summary['n_balance_err_kgha'].abs().max():.3e} kg N/ha")

    print("\n>>> 汇总")
    cols = ["scenario", "organic_t_ha", "n_fert_kgha", "grain_t_ha", "biomass_t_ha",
            "max_lai", "hi_final", "n_uptake_kgha", "tr_mm", "irrigation_mm"]
    print(summary[cols].to_string(index=False))

    # ---- Ksat 敏感性：它是假设值，看对结论影响多大 ----
    print("\n>>> Ksat 敏感性（B0-N150，Ksat 是数据里没有的假设项）")
    sens = []
    ref = [c for c in combos if c["tag"] == "B0-N150"]
    if ref:
        r0 = ref[0]
        for ks in [5.0, 10.0, 25.0]:
            try:
                row, _ = run_one(r0["profile"], r0["organic_kgha"], r0["organic_n_pct"],
                                 r0["fert_rate"], r0["fert_dates"], weather, initial,
                                 irrig_map, f"Ksat{ks:g}", ksat=ks)
                row["ksat_mm_d"] = ks
                sens.append(row)
                print(f"  [OK] Ksat={ks:>5.1f} mm/d  产量 {row['grain_t_ha']:.2f} t/ha  "
                      f"蒸腾 {row['tr_mm']:.0f} mm  深层渗漏 {row['deep_perc_mm']:.0f} mm  "
                      f"径流 {row['runoff_mm']:.0f} mm")
            except Exception as exc:  # noqa: BLE001
                print(f"  [FAIL] Ksat={ks}: {exc}")
        if sens:
            pd.DataFrame(sens).to_csv(RESULTS / "ksat_sensitivity.csv",
                                      index=False, encoding="utf-8-sig")

    (RESULTS / "run_meta.json").write_text(json.dumps(dict(
        n_combos=len(combos), n_ok=len(rows), failures=failures,
        crop="Oryza (transplanted rice)", sim_start=C.SIM_START,
        harvest=C.HARVEST_DATE, n_days=int(summary["n_days"].iloc[0]),
        engine="APSIM 口径的 Python 实现（非 APSIM 本体）",
    ), ensure_ascii=False, indent=2), encoding="utf-8")

    print(f"\n>>> 完成，结果在 {RESULTS}")
    return summary, dailies


if __name__ == "__main__":
    main()
