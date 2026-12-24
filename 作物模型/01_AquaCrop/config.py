# -*- coding: utf-8 -*-
"""
config.py
=========
整个模拟里所有"人做的决定"都集中在这里，改参数只改这个文件。

分三块：
  A. 试验本身（从原始数据推出来的）
  B. 模型里必须补、但数据里没有的参数（每一项都标了来源/假设）
  C. 氮素→肥力胁迫的映射（AquaCrop 官方口径，参数可改）
"""
from __future__ import annotations

# ---------------------------------------------------------------------------
# A. 试验基本信息（来自 1土壤参数.xlsx 备注栏）
# ---------------------------------------------------------------------------
# AquaCrop-OSPy 里有两个日期口径：
#   AquaCropModel 的 sim_start/end 要 "YYYY/MM/DD"；
#   Crop 的 planting_date/harvest_date 要 "MM/DD"（模型自己配年份）。
TRANSPLANT_DATE = "2022/06/20"   # 移栽  (备注: "2022年5月19日播种，6月20日移栽")
HARVEST_DATE = "2022/10/16"      # 收获  (备注: "2022年10月16日收获")
SOWING_DATE = "2022/05/19"       # 播种（苗床期，本模拟不覆盖）
TRANSPLANT_MMDD = "06/20"
HARVEST_MMDD = "10/16"

PLANT_POP_HA = 250000.0          # 株数/ha  (备注: "密度250000plants/ha"，即 0.2m×0.2m)
ROW_SPACING_M = 0.2
SEEDLING_CC_CM2 = 13.0           # 移栽时幼苗 13 cm2/plant  -> 用来算初始冠层覆盖度
FLOWERING_DAYS = 15              # 备注: "开花期15天"

# 初始冠层覆盖度 CC0 = 13 cm2/株 × 25 株/m2 = 325 cm2/m2 = 0.0325
CC0 = SEEDLING_CC_CM2 * (PLANT_POP_HA / 10000.0) / 10000.0

# ---------------------------------------------------------------------------
# B. 作物
# ---------------------------------------------------------------------------
# AquaCrop-OSPy 内置作物名，可选：
#   PaddyRice / PaddyRiceGDD / Maize / Wheat / Barley / Soybean / Tomato /
#   Potato / Cotton / SugarBeet / Sunflower / Sorghum / DryBean / Quinoa /
#   SugarCane / Default
CROP_NAME = "PaddyRice"

# 水稻生育期日历（天，从移栽算起）。
# 数据只给了"移栽 6/20 / 收获 10/16"（118 天）和"开花期 15 天"，
# 中间各阶段按 AquaCrop 内置 PaddyRice 的相对比例（EmergenceCD 3 / MaxRootingCD 21 /
# HIstartCD 65 / SenescenceCD 73 / MaturityCD 104）等比缩放到 118 天，
# 移栽作物 EmergenceCD 取 0（移栽时已出苗）。想换成实测生育期，改这里即可。
CROP_CALENDAR = dict(
    EmergenceCD=0,
    MaxRootingCD=24,
    HIstartCD=74,
    SenescenceCD=83,
    MaturityCD=118,
    YldFormCD=44,       # = MaturityCD - HIstartCD
    FloweringCD=FLOWERING_DAYS,
)

# 冠层衰减系数 CDC (%/day)。内置 PaddyRice 是 0.0933，对应它自己的 73→104 天衰减期；
# 本试验移栽→收获 118 天，沿用 0.0933 冠层会在 10/13 就衰尽、模型提前判"作物死亡"收
# 获，跟实测 10/16 差 3 天。取 0.085 后冠层正好在 10/16 衰尽，收获日期与实测一致。
CDC_CD_OVERRIDE = 0.085

# ---------------------------------------------------------------------------
# C. 土壤——数据里缺、必须补的参数
# ---------------------------------------------------------------------------
# 饱和导水率 Ksat：原始数据没有，统一取 FAO AquaCrop 粘壤土默认值 125 mm/d。
# ⚠ 这一项对稻田水量平衡影响最大：Ksat=125 时全季深层渗漏 1000 mm 量级，
#   真实稻田有犁底层，Ksat 常在 5~25 mm/d。见 README 的敏感性分析（KSAT_SENSITIVITY）。
KSAT_MM_D = 125.0
PENETRABILITY = 100.0
# 径流曲线数 CN：粘壤土 72（模型内置 ClayLoam 取值）
CURVE_NUMBER = 72.0
# Ksat 敏感性取值（mm/d），只跑基准处理
KSAT_SENSITIVITY = [125.0, 25.0, 5.0]

# B15 / B30 剖面缺"田间持水量/萎蔫点"（表里写"其他参数正在送测"），
# 用 B0 实测值按逐层饱和含水量比例补齐
FC_WP_ANCHOR_PROFILE = "B0"

# ---------------------------------------------------------------------------
# D. 灌溉（来自 1土壤参数.xlsx 灌溉表：6/20 起每 4 天 50mm）
# ---------------------------------------------------------------------------
IRRIGATION_METHOD = 3        # 3 = 预定义灌溉日程
IRR_WETSURF = 100.0          # 地面全覆盖灌溉
IRR_APP_EFF = 100.0          # 灌溉效率 100%（表里 EFIR=1）
MAX_IRR_MM = 60.0            # 单日最大灌溉水深，必须 > 50，否则 50mm 会被截断

BUNDS = True                 # 稻田田埂：拦蓄田面水
BUND_HEIGHT_M = 0.05         # 5cm，对应备注"灌溉5cm水"

# ---------------------------------------------------------------------------
# E. 氮素供给 → 土壤肥力胁迫
# ---------------------------------------------------------------------------
# AquaCrop 不模拟氮素循环，只用"土壤肥力胁迫水平"半定量地表达养分亏缺，
# 胁迫水平 = 100 × (1 - B_rel)，B_rel = 有胁迫生物量 / 无胁迫生物量
# (FAO AquaCrop Reference Manual Ch.2 / AquaCrop v4.0 说明 Eq.4.3)。
#
# 这里把 B_rel 反推为"氮素供给满足度"：
#   N_supply = SOIL_N_AVAIL×初始土壤矿质氮 + FERT_N_EFF×化肥氮 + ORG_N_MIN×有机物料氮
#   B_rel    = min(1, N_supply / N_REF)
#
# 化肥氮口径：1土壤参数.xlsx 的施肥表里，处理 1~4 各出现两次（6/19、6/24），
# 数值分别是 0 / 90 / 112.5 / 150 kg/ha。这些是典型的"季施氮总量"档位，
# 所以默认按 level 取（不把两次相加）；若两次是各施一次、总量翻倍，把
# FERT_RATE_MODE 改成 "sum"。
FERT_RATE_MODE = "level"      # 'level' = 表里数值即该处理总施氮量；'sum' = 两次相加

# 四个标定参数（有实测生物量后应据此反标定）：
N_REF_KGHA = 180.0    # "充分供氮"阈值，kg N/ha（N_supply 达到它就算无肥力胁迫）
SOIL_N_AVAIL = 0.50   # 初始土壤矿质氮的当季可利用比例
FERT_N_EFF = 0.50     # 化肥氮当季利用率
ORG_N_MIN = 0.30      # 有机物料氮当季矿化率

# 肥料胁迫曲线的"形状"：把胁迫水平 s (0~100%) 映射到 4 个系数。
#   Ks_CCx = 1 - CCx*s/100 ；Ks_CGC = 1 - CGC*s/100 ；Ks_WP = 1 - WP*s/100
#   f_CDecline = CDECLINE * s/100   (%/day，叠加到冠层衰减系数上)
# 取 1.0 是 FAO 的端点约束（100% 胁迫时降幅 100%，作物颗粒无收），中间是线性曲线。
#
# CDECLINE 默认取 0：加了它胁迫大的处理冠层会提前衰尽、模型提前判"作物死亡"收获，
# 生育期被截断，反而变成了人为缩短生育期的效应。只留 CCx / CGC / WP 三条通路更干净。
STRESS_SHAPE = dict(
    CCx=1.00,        # 最大冠层覆盖度降幅系数
    CGC=1.00,        # 冠层生长系数降幅系数
    WP=1.00,         # 生物量水分生产力降幅系数
    CDECLINE=0.00,   # 冠层额外日衰减 (%/day)
)

# ---------------------------------------------------------------------------
# F. 输出
# ---------------------------------------------------------------------------
RUN_FERTILITY = True     # False = 忽略氮水平，只跑水分驱动
RESULTS_DIRNAME = "results"
DATA_DIRNAME = "data"
