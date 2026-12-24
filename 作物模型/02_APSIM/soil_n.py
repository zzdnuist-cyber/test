# -*- coding: utf-8 -*-
"""
soil_n.py
=========
分层土壤氮素，按 CERES / APSIM SoilN 模块的口径实现（简化版）。

状态（全部以 kg N/ha 表示，逐层）：
    no3[i]   硝态氮
    nh4[i]   铵态氮
    soil_org_n[i]  土壤有机氮（矿化来源）
    fom_n    来自有机物料的易分解氮（只放在表层）

日循环：
    1. 矿化   土壤有机氮 --(温度/水分调节的一阶速率)--> NH4
    2. 有机物料分解   FOM-N --> NH4
    3. 硝化   NH4 --(一阶速率，稻田缺氧故取低值)--> NO3
    4. 作物吸收   按根系分布分摊需求，优先吸铵态
    5. 淋洗   NO3 随该层向下排出的水一起走（完全混合假设）

单位换算：mg/kg <-> kg/ha
    某层土壤质量 ≈ BD(g/cm³) × 厚度(cm) × 10^5 kg/ha
    所以 1 mg/kg ≈ BD × 厚度 × 0.1 kg N/ha
"""
from __future__ import annotations

import numpy as np

import config as C


def _mgkg_to_kgha(x_mgkg, bd, dz_cm):
    return x_mgkg * bd * dz_cm * 0.1


def _temp_factor(t: float) -> float:
    """CERES 式温度调节因子（0~1）。"""
    if t <= C.N_TEMP_MIN:
        return 0.0
    if t < C.N_TEMP_OPT:
        return (t - C.N_TEMP_MIN) / (C.N_TEMP_OPT - C.N_TEMP_MIN)
    if t < 35.0:
        return (35.0 - t) / (35.0 - C.N_TEMP_OPT)
    return 0.0


def _water_factor(rel: float) -> float:
    """相对含水量（占 SAT 的比例）→ 0~1 的水分调节因子。"""
    if rel <= C.N_WATER_MIN:
        return 0.0
    if rel < C.N_WATER_OPT:
        return (rel - C.N_WATER_MIN) / (C.N_WATER_OPT - C.N_WATER_MIN)
    return 1.0


class SoilN:
    def __init__(self, profile, dz_mm):
        self.dz_cm = np.asarray(dz_mm, float) / 10.0
        self.bd = profile["BD"].to_numpy(float)
        oc = profile["OC_pct"].to_numpy(float)
        oc = np.nan_to_num(oc, nan=1.0)          # 缺失按 1% 处理
        oc = np.where(oc <= 0, 1.0, oc)

        self.n = len(self.dz_cm)
        # 土壤有机碳 -> 有机氮（kg N/ha 每层）
        soil_c = oc * 0.01 * self.bd * self.dz_cm * 1e5
        self.soil_org_n0 = soil_c / C.C_N_SOIL
        self.soil_org_n = self.soil_org_n0.copy()

        self.no3 = np.zeros(self.n)
        self.nh4 = np.zeros(self.n)
        self.fom_n = 0.0                          # 有机物料氮池（表层）

        rf = np.array(C.ROOT_FRACTION[: self.n], float)
        self.root_frac = rf / rf.sum()

        # 累积量，用于氮素平衡校验
        self.cum = dict(fert=0.0, organic=0.0, miner=0.0, nitrif=0.0,
                        leach=0.0, uptake=0.0, denit=0.0)

    # ------------------------------------------------------------------
    def initialise(self, no3_mgkg, nh4_mgkg) -> None:
        no3 = np.nan_to_num(np.asarray(no3_mgkg, float), nan=0.0)
        nh4 = np.nan_to_num(np.asarray(nh4_mgkg, float), nan=0.0)
        self.no3 = _mgkg_to_kgha(no3[: self.n], self.bd[: len(no3)], self.dz_cm[: len(no3)])
        self.nh4 = _mgkg_to_kgha(nh4[: self.n], self.bd[: len(nh4)], self.dz_cm[: len(nh4)])
        if len(self.no3) < self.n:
            self.no3 = np.pad(self.no3, (0, self.n - len(self.no3)))
            self.nh4 = np.pad(self.nh4, (0, self.n - len(self.nh4)))

    # ------------------------------------------------------------------
    def add_fertiliser(self, n_kgha: float, depth_cm: float = None) -> None:
        """施肥：按铵态/硝态比例加到指定深度以上的土层里。"""
        if n_kgha <= 0:
            return
        depth = C.FERT_LAYER_DEPTH_CM if depth_cm is None else depth_cm
        idx = np.where(self.dz_cm.cumsum() <= depth + 1e-6)[0]
        if len(idx) == 0:
            idx = np.array([0])
        self.nh4[idx] += n_kgha * C.FERT_AS_NH4_FRAC / len(idx)
        self.no3[idx] += n_kgha * (1.0 - C.FERT_AS_NH4_FRAC) / len(idx)
        self.cum["fert"] += n_kgha

    def add_organic(self, amount_kgha: float, n_pct: float) -> None:
        """有机物料（有机肥）：只进表层易分解氮池。"""
        if amount_kgha <= 0:
            return
        n_add = amount_kgha * (n_pct / 100.0)
        self.fom_n += n_add
        self.cum["organic"] += n_add

    # ------------------------------------------------------------------
    def step(self, rel_water: np.ndarray, temp_c: float,
             drain_mm: np.ndarray, sw_mm: np.ndarray,
             crop_demand_kgha: float) -> dict:
        """
        走一天的氮素循环。
        crop_demand_kgha: 作物当日氮需求 (kg N/ha/d)
        返回当日通量字典（kg N/ha）。
        """
        f_t = _temp_factor(temp_c)
        f_w = np.array([_water_factor(r) for r in rel_water])
        reg = f_t * f_w                                   # 逐层的温度×水分调节

        out = dict(mineralisation=0.0, fom_decomp=0.0, nitrification=0.0,
                   uptake=0.0, leached=0.0, n_demand=crop_demand_kgha)

        # ---------- 1. 土壤有机氮矿化 ----------
        miner = self.soil_org_n * (C.SOIL_OM_MINRATE_YR / 365.0) * reg
        miner = np.minimum(miner, self.soil_org_n)
        self.soil_org_n -= miner
        self.nh4 += miner
        out["mineralisation"] = float(miner.sum())
        self.cum["miner"] += out["mineralisation"]

        # ---------- 2. 有机物料分解 ----------
        if self.fom_n > 0:
            decomp = self.fom_n * C.FOM_DECOMP_RATE_D * (f_t * f_w[0])
            decomp = min(decomp, self.fom_n)
            self.fom_n -= decomp
            self.nh4[0] += decomp
            out["fom_decomp"] = float(decomp)

        # ---------- 3. 硝化 ----------
        nitrif = self.nh4 * C.NITRIF_RATE_D * reg
        nitrif = np.minimum(nitrif, self.nh4)
        self.nh4 -= nitrif
        self.no3 += nitrif
        out["nitrification"] = float(nitrif.sum())
        self.cum["nitrif"] += out["nitrification"]

        # ---------- 4. 作物吸收（优先铵态） ----------
        if crop_demand_kgha > 0:
            taken = 0.0
            for i in range(self.n):
                if taken >= crop_demand_kgha:
                    break
                pot = (crop_demand_kgha - taken) * self.root_frac[i]
                # 单日最多吸取该层可给量的 30%（浓度限制）
                take_nh4 = min(pot, self.nh4[i] * 0.30)
                self.nh4[i] -= take_nh4
                rest = pot - take_nh4
                take_no3 = 0.0
                if rest > 0:
                    take_no3 = min(rest, self.no3[i] * 0.30)
                    self.no3[i] -= take_no3
                taken += take_nh4 + take_no3
            out["uptake"] = float(taken)
            self.cum["uptake"] += taken

        # ---------- 5. 硝态氮淋洗（完全混合假设） ----------
        leached_total = 0.0
        carry = 0.0
        for i in range(self.n):
            if i > 0:
                carry_in = carry
            else:
                carry_in = 0.0
            if i > 0 and carry_in > 0:
                self.no3[i] += carry_in
            d = max(drain_mm[i], 0.0)
            if d > 0 and self.no3[i] > 0:
                mix = max(sw_mm[i], 1.0)
                frac = d / (d + mix)
                leach = self.no3[i] * frac
                self.no3[i] -= leach
                carry = leach
            else:
                carry = 0.0
        leached_total = carry                            # 最后一层排出的进地下水
        out["leached"] = float(leached_total)
        self.cum["leach"] += leached_total

        # 数值保护
        self.no3 = np.maximum(self.no3, 0.0)
        self.nh4 = np.maximum(self.nh4, 0.0)
        return out

    # ------------------------------------------------------------------
    def available_kgha(self, depth_cm: float = 100.0) -> float:
        idx = np.where(self.dz_cm.cumsum() <= depth_cm + 1e-6)[0]
        if len(idx) == 0:
            idx = np.arange(self.n)
        return float((self.no3[idx] + self.nh4[idx]).sum())

    def total_n_kgha(self) -> float:
        return float(self.no3.sum() + self.nh4.sum() + self.soil_org_n.sum() + self.fom_n)

    def snapshot(self) -> dict:
        return dict(no3_top10=float(self.no3[0]),
                    nh4_top10=float(self.nh4[0]),
                    no3_total=float(self.no3.sum()),
                    nh4_total=float(self.nh4.sum()),
                    n_available=float((self.no3 + self.nh4).sum()),
                    fom_n=self.fom_n,
                    soil_org_n=float(self.soil_org_n.sum()))
