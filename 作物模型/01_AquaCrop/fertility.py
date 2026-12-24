# -*- coding: utf-8 -*-
"""
fertility.py
============
氮素 → 土壤肥力胁迫 → AquaCrop 作物参数。

背景（重要，先看这段）
----------------------
AquaCrop-OSPy 任何版本都**没有**土壤氮素/肥力循环模块——它只做水分驱动的
冠层-生物量-产量模拟。FAO 官方 AquaCrop 对养分的处理也是"半定量"的：
不模拟养分平衡，而是让用户指定一个**土壤肥力胁迫水平**，模型用 4 个胁迫
系数去压冠层发育和水分生产力：

    1. Ks_CCx   —— 压低最大冠层覆盖度 CCx
    2. Ks_CGC   —— 压低冠层生长系数 CGC（冠层扩展变慢）
    3. Ks_WP    —— 压低生物量水分生产力 WP*（同样的蒸腾量产更少干物质）
    4. f_CDecline —— 提前/加快冠层衰老，100% 胁迫时 1 %/day

胁迫水平的定义（FAO AquaCrop Reference Manual Ch.2；AquaCrop v4.0 说明 Eq.4.3）：

    stress (%) = 100 × (1 - B_rel),   B_rel = B_stress / B_ref

0% 胁迫时 4 个系数都取"无削减"，100% 胁迫时降幅为 100%（即颗粒无收），
中间按线性插值（官方说曲线可凸可凹，默认线性）。

本文件做的事：用原始数据里**确实有的**氮素信息把 B_rel 反推出来——
初始土壤矿质氮 + 化肥氮×利用率 + 有机物料氮×矿化率 —— 再换算成胁迫水平。
其中 3 个标定参数在 config.py 的 E 段，有实测生物量后应据此反标定。
"""
from __future__ import annotations

import pandas as pd

import config as C


# ---------------------------------------------------------------------------
# 1. 初始土壤矿质氮（kg N/ha）
# ---------------------------------------------------------------------------
def soil_mineral_n(profile_df: pd.DataFrame, initial_df: pd.DataFrame) -> float:
    """
    把 initial_conditions 里的 SNH4 / SNO3（mg/kg）换算成 kg N/ha。

    换算：某层土壤质量 (kg/ha) = 10000 m2 × 厚度(m) × 容重(t/m3) × 1000
          N (kg/ha) = 值(mg/kg) × 土壤质量(kg/ha) / 1e6
                    = 10 × 厚度(m) × 容重(t/m3) × 值(mg/kg)
    """
    total = 0.0
    for _, row in initial_df.iterrows():
        bot = row["layer_bottom_cm"]
        # 找到被该深度覆盖的土层，取其容重
        lay = profile_df[profile_df["bottom_cm"] == bot]
        if lay.empty:
            continue
        bd = float(lay["BD"].iloc[0])
        thick_m = float(lay["bottom_cm"].iloc[0] - lay["top_cm"].iloc[0]) / 100.0
        n_mgkg = float(row["SNH4"] or 0.0) + float(row["SNO3"] or 0.0)
        total += 10.0 * thick_m * bd * n_mgkg
    return round(total, 1)


# ---------------------------------------------------------------------------
# 2. 氮素供给 → 胁迫水平
# ---------------------------------------------------------------------------
def n_supply_kg_ha(soil_n: float, fert_n: float, organic_n: float) -> float:
    """氮素供给 = 土壤矿质氮×可利用比例 + 化肥氮×利用率 + 有机物料氮×矿化率"""
    return (soil_n * C.SOIL_N_AVAIL
            + fert_n * C.FERT_N_EFF
            + organic_n * C.ORG_N_MIN)


def brel_from_n(n_supply: float, n_ref: float | None = None) -> float:
    """氮素满足度 → 相对生物量 B_rel = min(1, N_supply / N_ref)。"""
    n_ref = C.N_REF_KGHA if n_ref is None else n_ref
    return min(1.0, max(0.0, n_supply / n_ref))


def stress_from_n(n_supply: float, n_ref: float | None = None) -> float:
    """
    氮素满足度 → 目标土壤肥力胁迫水平 (%) = 100 × (1 - B_rel)。

    注意：这是"目标"，不是最终写进作物参数的那个数。因为 4 个胁迫系数对生物量
    是**联乘**的（CCx↓ 又会减少蒸腾，叠加 WP↓），直接把 100×(1-B_rel) 当作系数
    降幅会明显放大降幅。AquaCrop 官方的做法是：给定 B_rel，让模型反解出对应的
    胁迫系数曲线（Reference Manual Ch.2 "Calibration" 一节）。
    实际求解在 run_aquacrop.calibrate_stress() 里用二分法做。
    """
    return 100.0 * (1.0 - brel_from_n(n_supply, n_ref))


# ---------------------------------------------------------------------------
# 3. 把胁迫水平写进 Crop 对象
# ---------------------------------------------------------------------------
def apply_fertility_stress(crop, stress_pct: float, shape: dict | None = None):
    """
    按 AquaCrop 的 4 个胁迫系数改写 crop 的 CCx / CGC / CDC / WP。

    注意 AquaCrop-OSPy 里 CGC_CD / CDC_CD 才是日历天数模式下的实际值，
    模型初始化时会把它们拷到 CGC / CDC，所以两边都要改。
    """
    shape = C.STRESS_SHAPE if shape is None else shape
    s = max(0.0, min(100.0, stress_pct)) / 100.0

    crop.CCx *= (1.0 - shape["CCx"] * s)

    cgc0 = crop.CGC_CD
    crop.CGC_CD = cgc0 * (1.0 - shape["CGC"] * s)
    crop.CGC = crop.CGC_CD

    # 冠层额外衰减是"叠加"不是"削减"：胁迫越大，冠层掉得越快
    crop.CDC_CD = crop.CDC_CD + shape["CDECLINE"] * s
    crop.CDC = crop.CDC_CD

    crop.WP *= (1.0 - shape["WP"] * s)
    return crop


def describe_effect(crop_before: dict, crop_after) -> dict:
    return {
        "CCx": round(crop_after.CCx, 4),
        "CGC_CD": round(crop_after.CGC_CD, 5),
        "CDC_CD": round(crop_after.CDC_CD, 5),
        "WP": round(crop_after.WP, 2),
    }
