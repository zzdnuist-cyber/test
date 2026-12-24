# -*- coding: utf-8 -*-
"""
soil_water.py
=============
分层土壤水量平衡，按 APSIM SoilWater 模块的口径实现。

APSIM SoilWater 的核心是一条"分层储水 + 层间再分配"的链条，本模块照这个结构写：

    每层有三个特征含水量（体积含水率 cm³/cm³，来自实测）
        SAT   饱和含水率
        DUL   田间持水量（33 kPa）
        LL15  凋萎点（1500 kPa，被当作下层吸水极限）
    折算成水层深度：*_mm[i] = 含水率 × 层厚(mm)

    日循环（顺序与 APSIM 一致）：
        1. 表面：降雨/灌溉进入田面水，超过田埂的排为径流；田面水按 Ksat 渗漏
        2. 蒸发：田面有水 → 水面蒸发；无水 → Ritchie 两阶段土面蒸发
        3. 蒸腾：按根系分布把作物需求分摊到各层，逐层受可用水限制
        4. 再分配：超饱和的水立即下渗；DUL 以上的水按 SWCON 逐层下排
        5. 底层排出的部分 = 深层渗漏

单位统一用 mm。所有进出项都记在 daily_flux 里，便于做水量守恒校验。
"""
from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np

import config as C


@dataclass
class SoilWaterState:
    """逐日演化、需要在处理之间保存的状态。"""
    sw_mm: np.ndarray            # 各层当前储水 (mm)
    pond_mm: float = 0.0         # 田面水深 (mm)
    sum_es_pot: float = 0.0      # 自上次表面湿润以来的累积潜在蒸发 (mm)，两阶段蒸发用
    cum_es: float = 0.0          # 累积实际土面蒸发 (mm)
    cum_tr: float = 0.0          # 累积蒸腾 (mm)


class SoilWater:
    def __init__(self, profile, swcon: float | None = None,
                 ksat: float | None = None, cn: float | None = None):
        """profile: DataFrame[top_cm, bottom_cm, BD, SAT, FC, WP]"""
        self.top = profile["top_cm"].to_numpy(float)
        self.bot = profile["bottom_cm"].to_numpy(float)
        self.dz_mm = (self.bot - self.top) * 10.0            # cm -> mm
        self.sat_v = profile["SAT"].to_numpy(float)
        self.dul_v = profile["FC"].to_numpy(float)           # 田间持水量
        self.ll_v = profile["WP"].to_numpy(float)            # 凋萎点

        self.sat_mm = self.sat_v * self.dz_mm
        self.dul_mm = self.dul_v * self.dz_mm
        self.ll_mm = self.ll_v * self.dz_mm

        self.swcon = C.SWCON if swcon is None else swcon
        self.ksat = C.KSAT_MM_D if ksat is None else ksat
        self.cn = C.CURVE_NUMBER if cn is None else cn

        self.n = len(self.top)
        # 根系分布系数（归一化）
        rf = np.array(C.ROOT_FRACTION[: self.n], dtype=float)
        self.root_frac = rf / rf.sum()

        self.state = SoilWaterState(sw_mm=np.zeros(self.n))
        self.last_drain = np.zeros(self.n)   # 每层向下排水量 (mm)，氮素淋洗用

    # ------------------------------------------------------------------
    # 初始化
    # ------------------------------------------------------------------
    def initialise(self, sh2o_by_layer) -> None:
        """sh2o_by_layer: 各层初始体积含水率（实测，见 initial_conditions.csv）"""
        sw = np.asarray(sh2o_by_layer, dtype=float)[: self.n] * self.dz_mm[: len(sh2o_by_layer)]
        if len(sw) < self.n:                       # 缺层的用 DUL 补
            sw = np.concatenate([sw, self.dul_mm[len(sw):]])
        self.state.sw_mm = np.clip(sw, 0.0, self.sat_mm)
        self.state.pond_mm = C.POND_START_MM
        self.state.sum_es_pot = 0.0

    # ------------------------------------------------------------------
    # 派生量
    # ------------------------------------------------------------------
    @property
    def sw_total_mm(self) -> float:
        return float(self.state.sw_mm.sum())

    @property
    def taw_mm(self) -> float:
        """全剖面总可用水（DUL - LL15）"""
        return float((self.dul_mm - self.ll_mm).sum())

    @property
    def paw_mm(self) -> float:
        """当前可用水（sw - LL15，不小于 0）"""
        return float(np.maximum(self.state.sw_mm - self.ll_mm, 0).sum())

    @property
    def esw_mm(self) -> float:
        """蒸发层（前两层 = 表层 20cm）当前可用水"""
        k = min(2, self.n)
        return float(np.maximum(self.state.sw_mm[:k] - self.ll_mm[:k], 0).sum())

    # ------------------------------------------------------------------
    # 日循环
    # ------------------------------------------------------------------
    def step(self, rain_mm: float, irrig_mm: float, et0_mm: float,
             lai: float, cover: float) -> dict:
        """
        走一天的水量平衡。
        返回当日的通量字典（全部 mm，正数表示进入/离开系统的量）。
        """
        st = self.state
        flux = dict(rain=rain_mm, irrigation=irrig_mm, runoff=0.0, infiltration=0.0,
                    es=0.0, tr=0.0, deep_perc=0.0, pond=0.0, pond_end=0.0)

        # ---------- 1. 表面：田面水 / 入渗 / 径流 ----------
        st.pond_mm += rain_mm + irrig_mm

        if st.pond_mm > 1e-9:
            # 田面有水：按饱和导水率向下渗漏，表层由下渗水补给
            perc = min(st.pond_mm, self.ksat)
            st.pond_mm -= perc
            flux["infiltration"] = perc
            st.sw_mm[0] += perc
            # 田埂拦不住的部分排走
            if st.pond_mm > C.MAX_POND_MM:
                flux["runoff"] += st.pond_mm - C.MAX_POND_MM
                st.pond_mm = C.MAX_POND_MM
        else:
            # 干田：降雨按 SCS 曲线数法算径流，只对降雨算（灌溉视为定量入渗）
            runoff_rain = self._scs_runoff(rain_mm)
            flux["runoff"] = runoff_rain
            infl = rain_mm - runoff_rain + irrig_mm
            flux["infiltration"] = infl
            st.sw_mm[0] += infl

        # ---------- 2. 蒸发 ----------
        es_pot = et0_mm * (1.0 - cover)
        if st.pond_mm > 1e-9:
            # 水面蒸发，只受田面水限制
            es = min(es_pot, st.pond_mm)
            st.pond_mm -= es
            st.sum_es_pot = 0.0                    # 表面湿润，两阶段重新开始
        else:
            es = self._soil_evaporation(es_pot, lai)
        flux["es"] = es
        st.cum_es += es

        # ---------- 3. 蒸腾（按根系分布分摊） ----------
        ep = et0_mm * cover
        tr = self._transpiration(ep)
        flux["tr"] = tr
        st.cum_tr += tr

        # ---------- 4./5. 再分配与深层渗漏 ----------
        deep = self._redistribute()
        flux["deep_perc"] = deep

        flux["pond"] = st.pond_mm
        flux["pond_end"] = st.pond_mm
        flux["paw"] = self.paw_mm
        flux["sw_total"] = self.sw_total_mm
        flux["esw"] = self.esw_mm
        return flux

    # ------------------------------------------------------------------
    # 内部过程
    # ------------------------------------------------------------------
    def _scs_runoff(self, rain_mm: float) -> float:
        """SCS 曲线数法径流：Q = (P - Ia)² / (P - Ia + S)"""
        if rain_mm <= 0:
            return 0.0
        s = 25400.0 / self.cn - 254.0          # 潜在入渗量 (mm)
        ia = 0.2 * s                           # 初损
        if rain_mm <= ia:
            return 0.0
        return float((rain_mm - ia) ** 2 / (rain_mm - ia + s))

    def _soil_evaporation(self, es_pot: float, lai: float) -> float:
        """
        Ritchie (1972) 两阶段土面蒸发。
        第一阶段：大气蒸发力控制，Es = Es_pot；
        第二阶段：水力传导控制，Es 按 sqrt(t) 衰减（Cona 是第二阶段参数）。
        """
        st = self.state
        if es_pot <= 0:
            st.sum_es_pot += max(es_pot, 0.0)
            return 0.0

        t = st.sum_es_pot / C.U_STAGE1_MM
        if t <= 1.0:
            es = es_pot
        else:
            es = min(es_pot, C.CONA_MM_SQRT_D * (np.sqrt(t) - np.sqrt(max(t - 1.0, 0.0))))

        # 受蒸发层可用水限制（从表层往下取，只取到 LL15 以上）
        es = self._take_from_layers(es, k_first=2)
        st.sum_es_pot += es_pot
        return es

    def _transpiration(self, ep: float) -> float:
        """把潜在蒸腾按根系分布分摊到各层，逐层按可用水衰减。"""
        if ep <= 0:
            return 0.0
        sw, ll, dul = self.state.sw_mm, self.ll_mm, self.dul_mm
        # 水分胁迫系数：可用水占 DUL-LL 的比例，线性到凋萎点
        denom = np.maximum(dul - ll, 1e-9)
        ks = np.clip((sw - ll) / denom, 0.0, 1.0)
        demand = ep * self.root_frac
        avail = np.maximum(sw - ll, 0.0)
        uptake = np.minimum(np.minimum(demand, demand * ks), avail)
        self.state.sw_mm = sw - uptake
        return float(uptake.sum())

    def _take_from_layers(self, amount: float, k_first: int) -> float:
        """从最上面 k_first 层取水（只取到 LL15 以上），返回实际取到的量。"""
        taken = 0.0
        for i in range(min(k_first, self.n)):
            if amount - taken <= 0:
                break
            avail = max(self.state.sw_mm[i] - self.ll_mm[i], 0.0)
            use = min(avail, amount - taken)
            self.state.sw_mm[i] -= use
            taken += use
        return taken

    def _redistribute(self) -> float:
        """
        层间再分配：先处理超饱和（立即下渗），再按 SWCON 排 DUL 以上的水。
        返回排到剖面外的深层渗漏 (mm)。
        """
        sw = self.state.sw_mm
        deep = 0.0
        self.last_drain = np.zeros(self.n)      # 每层向下层排出的水量（氮素淋洗要用）

        # (a) 超饱和层：多余的水立即传到下一层
        for i in range(self.n - 1):
            excess = sw[i] - self.sat_mm[i]
            if excess > 0:
                sw[i] -= excess
                sw[i + 1] += excess
                self.last_drain[i] += excess
        excess = sw[-1] - self.sat_mm[-1]
        if excess > 0:
            sw[-1] -= excess
            deep += excess
            self.last_drain[-1] += excess

        # (b) DUL 以上的水按 SWCON 逐层下排
        for i in range(self.n - 1):
            excess = sw[i] - self.dul_mm[i]
            if excess > 0:
                drain = excess * self.swcon
                sw[i] -= drain
                sw[i + 1] += drain
                self.last_drain[i] += drain
        excess = sw[-1] - self.dul_mm[-1]
        if excess > 0:
            drain = excess * self.swcon
            sw[-1] -= drain
            deep += drain
            self.last_drain[-1] += drain

        self.state.sw_mm = np.clip(sw, 0.0, self.sat_mm)
        return float(deep)

    # ------------------------------------------------------------------
    # 供其他模块读取
    # ------------------------------------------------------------------
    def layer_relative_water(self) -> np.ndarray:
        """各层相对含水量（占 SAT 的比例），给氮素模块的温度/水分调节用。"""
        return np.clip(self.state.sw_mm / np.maximum(self.sat_mm, 1e-9), 0.0, 1.0)

    def drainage_by_layer(self) -> np.ndarray:
        """各层当前可下排的水量（sw - DUL），氮素淋洗用。"""
        return np.maximum(self.state.sw_mm - self.dul_mm, 0.0)

    def snapshot(self) -> dict:
        return dict(
            sw_total_mm=self.sw_total_mm,
            paw_mm=self.paw_mm,
            pond_mm=self.state.pond_mm,
            esw_mm=self.esw_mm,
            top_layer_sw_mm=float(self.state.sw_mm[0]),
            top_layer_theta=float(self.state.sw_mm[0] / self.dz_mm[0]),
        )
