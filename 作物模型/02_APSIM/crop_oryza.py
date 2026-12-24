# -*- coding: utf-8 -*-
"""
crop_oryza.py
=============
移栽水稻的生长发育，按 APSIM-Oryza（Oryza2000 内核）的口径实现。

三条主线：

  1. 物候
     用"有效温度"累加驱动发育阶段 DVS：
         DVS = 0  移栽
         DVS = 1  抽穗（开花）
         DVS = 2  生理成熟
     移栽→抽穗、抽穗→成熟各有一个所需积温（TSUM），两段分别累加。

  2. 生物量
     APSIM-Oryza 用辐射截获 × 辐射利用效率（RUE）：
         PAR_int = 0.5 × SRAD × [1 - exp(-k·LAI)]
         ΔW = RUE × PAR_int × f_温 × f_水 × f_氮
     三个胁迫因子分别来自气温、水分满足度（蒸腾/潜在蒸腾）、氮素满足度。

  3. 库分配与产量
     抽穗前光合产物分给叶与茎，抽穗后大部分给穗。穗重即产量。

叶面积由叶片干重 × 比叶面积（SLA）推出来，SLA 随生育进程下降；
抽穗后叶片按日比例衰老，LAI 随之下降。
"""
from __future__ import annotations

import math
from dataclasses import dataclass, field

import config as C


@dataclass
class OryzaState:
    dvs: float = 0.0            # 发育阶段
    tsum: float = 0.0           # 累积有效温度
    w_leaf: float = 0.0         # 叶干重 g/m²
    w_stem: float = 0.0         # 茎（含鞘）干重 g/m²
    w_grain: float = 0.0        # 穗（籽粒）干重 g/m²
    w_dead: float = 0.0         # 凋落物
    lai: float = 0.0
    n_uptake: float = 0.0       # 累积吸氮 g N/m²
    flowering: bool = False
    mature: bool = False
    cum_par: float = 0.0        # 累积截获 PAR
    cum_biomass: float = 0.0    # 累积同化量


class Oryza:
    def __init__(self, pop_plant_m2: float = None):
        self.pop = C.PLANT_POP_PLANT_M2 if pop_plant_m2 is None else pop_plant_m2
        self.st = OryzaState()

    # ------------------------------------------------------------------
    def initialise(self) -> None:
        """移栽时：田间已有实测叶面积 13 cm²/株，转成 LAI 与叶重。"""
        lai0 = C.SEEDLING_LEAF_AREA_CM2 * self.pop / 10000.0     # m²/m²
        self.st.lai = lai0
        self.st.w_leaf = lai0 / C.SLA_M2_PER_G                  # g/m²
        self.st.dvs = 0.0

    # ------------------------------------------------------------------
    # 派生量
    # ------------------------------------------------------------------
    @property
    def cover(self) -> float:
        """冠层覆盖度（0~1），土壤水模块用它把 ET0 拆成蒸发与蒸腾。"""
        return 1.0 - math.exp(-C.EXT_COEF * max(self.st.lai, 0.0))

    @property
    def biomass(self) -> float:
        return self.st.w_leaf + self.st.w_stem + self.st.w_grain

    @property
    def grain_t_ha(self) -> float:
        """穗干重 g/m² -> t/ha"""
        return self.st.w_grain / 100.0

    @property
    def biomass_t_ha(self) -> float:
        return self.biomass / 100.0

    # ------------------------------------------------------------------
    # 内部：温度
    # ------------------------------------------------------------------
    @staticmethod
    def _effective_temp(tmean: float) -> float:
        """三段式有效温度：低于基础温为 0，高于上限温也为 0。"""
        if tmean <= C.TBASE:
            return 0.0
        if tmean <= C.TOPT:
            return tmean - C.TBASE
        if tmean < C.TMAX_CROP:
            return (C.TOPT - C.TBASE) * (C.TMAX_CROP - tmean) / (C.TMAX_CROP - C.TOPT)
        return 0.0

    @staticmethod
    def _temp_factor(tmean: float) -> float:
        """气温对光合的调节因子。"""
        if tmean <= 10.0:
            return 0.0
        if tmean < 20.0:
            return (tmean - 10.0) / 10.0
        if tmean <= 30.0:
            return 1.0
        if tmean < 40.0:
            return (40.0 - tmean) / 10.0
        return 0.0

    # ------------------------------------------------------------------
    # 氮需求
    # ------------------------------------------------------------------
    def n_demand_kgha(self) -> float:
        """
        当日氮需求 (kg N/ha/d)。
        用临界氮浓度曲线 Ncrit(%) = a·W^(-b) 算作物应有的氮量，
        与实际累积吸氮的差额就是需求（受单日最大吸收速率限制）。
        """
        w = max(self.biomass, 1e-6)
        ncrit = C.NCRIT_A * (w ** (-C.NCRIT_B))          # %
        n_need = ncrit / 100.0 * w                       # g N/m²
        deficit = max(0.0, n_need - self.st.n_uptake)
        demand_g_m2 = min(deficit, C.NDEMAND_MAX_UPTAKE)
        return demand_g_m2 * 10.0                        # g/m² -> kg/ha

    @property
    def n_stress(self) -> float:
        """氮素满足度 0~1，1 表示不受限。"""
        w = max(self.biomass, 1e-6)
        ncrit = C.NCRIT_A * (w ** (-C.NCRIT_B))
        n_need = ncrit / 100.0 * w
        if n_need <= 0:
            return 1.0
        return float(min(1.0, max(self.st.n_uptake / n_need, C.N_STRESS_MIN)))

    # ------------------------------------------------------------------
    # 日循环
    # ------------------------------------------------------------------
    def step(self, tmax: float, tmin: float, srad: float,
             f_water: float, n_uptake_kgha: float) -> dict:
        """
        走一天的作物生长。
        f_water        水分满足度（蒸腾 / 潜在蒸腾），来自土壤水模块
        n_uptake_kgha  当日实际吸氮 (kg N/ha)，来自土壤氮模块
        """
        st = self.st
        tmean = (tmax + tmin) / 2.0
        out = {}

        # ---------- 1. 物候 ----------
        teff = self._effective_temp(tmean)
        st.tsum += teff
        if not st.flowering:
            st.dvs = min(1.0, st.tsum / C.TSUM_TRANSPLANT_TO_FLOWER)
            if st.dvs >= 1.0:
                st.flowering = True
        else:
            st.dvs = 1.0 + max(0.0, (st.tsum - C.TSUM_TRANSPLANT_TO_FLOWER)
                               / C.TSUM_FLOWER_TO_MATURE)
            if st.dvs >= 2.0 and not st.mature:
                st.mature = True
        st.dvs = min(st.dvs, 2.0)
        out["dvs"] = st.dvs
        out["tsum"] = st.tsum

        # ---------- 2. 吸氮 ----------
        st.n_uptake += n_uptake_kgha / 10.0     # kg/ha -> g/m²
        out["n_uptake_cum"] = st.n_uptake
        out["n_stress"] = self.n_stress

        # ---------- 3. 生物量积累 ----------
        lai = max(st.lai, 0.0)
        cover = 1.0 - math.exp(-C.EXT_COEF * lai)
        par_int = C.PAR_FRACTION * srad * cover
        f_t = self._temp_factor(tmean)
        f_w = min(max(f_water, 0.0), 1.0)
        f_n = self.n_stress

        dw = C.RUE_G_PER_MJ * par_int * f_t * f_w * f_n
        if st.mature:
            dw = 0.0          # 生理成熟后同化停止
        st.cum_par += par_int
        st.cum_biomass += dw
        out.update(par_int=par_int, f_temp=f_t, f_water=f_w, f_n=f_n, dw=dw)

        # ---------- 4. 分配 ----------
        if st.dvs < 1.0:
            stem_frac = C.PARTITION["pre_flower_stem_frac"]
            dw_leaf = dw * (1.0 - stem_frac)
            dw_stem = dw * stem_frac
            dw_grain = 0.0
        else:
            stem_frac = C.PARTITION["post_flower_stem_frac"]
            dw_grain = dw * (1.0 - stem_frac)
            dw_stem = dw * stem_frac
            dw_leaf = 0.0

        st.w_leaf += dw_leaf
        st.w_stem += dw_stem
        st.w_grain += dw_grain

        # ---------- 5. 叶面积 ----------
        # SLA 随发育下降：苗期 0.0025 -> 成熟 0.0018
        frac = min(st.dvs, 2.0) / 2.0
        sla = C.SLA_M2_PER_G + (C.SLA_LATE - C.SLA_M2_PER_G) * frac
        d_lai = dw_leaf * sla

        # 叶片衰老
        if st.dvs >= 1.0:
            sen_frac = C.LAI_SEN_RATE
        else:
            sen_frac = C.LEAF_DEATH_TRANSPLANT
        lai_sen = st.lai * sen_frac
        # 叶片死亡带走对应干重（按当时的 SLA 折算）
        w_leaf_sen = lai_sen / max(sla, 1e-9)
        w_leaf_sen = min(w_leaf_sen, st.w_leaf)
        st.w_leaf -= w_leaf_sen
        st.w_dead += w_leaf_sen

        st.lai = max(0.0, st.lai + d_lai - lai_sen)
        if st.lai > C.LAI_MAX:                  # 自疏上限
            st.lai = C.LAI_MAX
        out["lai"] = st.lai

        # ---------- 6. 产量属性 ----------
        out["w_leaf"] = st.w_leaf
        out["w_stem"] = st.w_stem
        out["w_grain"] = st.w_grain
        out["biomass"] = self.biomass
        out["grain_t_ha"] = self.grain_t_ha
        out["biomass_t_ha"] = self.biomass_t_ha
        out["hi"] = (st.w_grain / self.biomass) if self.biomass > 0 else 0.0
        return out

    # ------------------------------------------------------------------
    def snapshot(self) -> dict:
        return dict(
            dvs=self.st.dvs, lai=self.st.lai,
            w_leaf=self.st.w_leaf, w_stem=self.st.w_stem, w_grain=self.st.w_grain,
            biomass_g_m2=self.biomass, grain_t_ha=self.grain_t_ha,
            biomass_t_ha=self.biomass_t_ha,
            hi=(self.st.w_grain / self.biomass) if self.biomass > 0 else 0.0,
            n_uptake_g_m2=self.st.n_uptake,
            cum_par=self.st.cum_par,
        )
