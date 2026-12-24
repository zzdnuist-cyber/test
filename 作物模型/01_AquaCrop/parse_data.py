# -*- coding: utf-8 -*-
"""
parse_data.py
=============
把 <1土壤参数.xlsx> 和 <气象数据.xlsx> 解析成 AquaCrop 需要的标准结构，
输出到 data/ 目录（CSV + JSON），后续建模只读这里，不再碰原始 Excel。

原始 Excel 的坑，都在这里一次性处理掉：

1. 单位不统一
   - 饱和含水量列头写 "cm3 cm3"，值确实是体积含水率（0.33~0.63）
   - 田间持水量 / 萎蔫点列头也写 "cm3cm3"，但值是百分数（20.4、8.7），
     必须 /100 才是体积含水率。反证：若按字面取值，
     10-20cm 层 FC=0.212*1.68=0.356 > 该层饱和含水量 0.334，物理上不可能。

2. B15 / B30 剖面缺 田间持水量、萎蔫点（表里注明"其他参数正在送测"）
   → 用 B0 实测值按逐层饱和含水量比例缩放补齐（见 estimate_fc_wp）。
     这两个剖面与 B0 是同一土壤（粘壤土），差异来自有机物料投入导致容重/孔隙变化，
     按饱和含水量比例缩放是当前数据条件下最稳的补法。

3. 气象表 DOY 是 5 位整数 YYDDD：22001 = 2022 年第 001 天。
   实际只有 2022 年 365 天有效数据（表尾 365 行全空）。

4. 土壤表下半部分（第 37 行起）是 DSSAT 风格的试验管理信息，
   按 "N / ICBL / SH2O / SNH4 / SNO3" 这种表头吃进去，
   包括：初始含水率与初始氮、施肥、灌溉、有机物料。
"""
from __future__ import annotations

import json
import re
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parent


def _find_raw_dir() -> Path:
    """
    找两个原始 Excel 所在的目录。
    包里默认把它们放在本工程的上一级（学习包根目录），
    所以依次试：上一级、上一级/原始数据、本目录、当前工作目录。
    """
    for cand in (ROOT.parent, ROOT.parent / "原始数据", ROOT, Path.cwd()):
        if (cand / "1土壤参数.xlsx").exists():
            return cand
    return ROOT.parent


RAW_DIR = _find_raw_dir()
OUT_DIR = ROOT / "data"
OUT_DIR.mkdir(exist_ok=True)

SOIL_XLSX = RAW_DIR / "1土壤参数.xlsx"
WEATHER_XLSX = RAW_DIR / "气象数据.xlsx"


# --------------------------------------------------------------------------
# 小工具
# --------------------------------------------------------------------------
def _num(x):
    """Excel 里混着 None / 数字 / 数字字符串，统一转 float。"""
    if x is None:
        return None
    if isinstance(x, (int, float)):
        return float(x)
    s = str(x).strip()
    if s == "":
        return None
    try:
        return float(s)
    except ValueError:
        return None


def _rows(path: Path, sheet: str = "Sheet1"):
    """读成 list[list]，保留 None。"""
    df = pd.read_excel(path, sheet_name=sheet, header=None)
    return df.where(pd.notna(df), None).values.tolist()


def _is_profile_label(v, prefix):
    return isinstance(v, str) and v.startswith(prefix + "-")


# --------------------------------------------------------------------------
# 1. 土壤剖面
# --------------------------------------------------------------------------
def read_soil_profiles():
    """
    返回 {剖面名: DataFrame[top, bottom, BD, SAT, FC, WP]}
    FC/WP 已统一为体积含水率 (cm3/cm3)。
    """
    rows = _rows(SOIL_XLSX)
    profiles = {}
    for prefix in ("B0", "B15", "B30"):
        recs = []
        for r in rows:
            if _is_profile_label(r[0], prefix):
                m = re.match(rf"{prefix}-(\d+)-(\d+)", r[0])
                top, bot = int(m.group(1)), int(m.group(2))
                fc_raw, wp_raw = _num(r[3]), _num(r[4])
                recs.append(
                    dict(
                        top_cm=top,
                        bottom_cm=bot,
                        BD=_num(r[1]),                 # g/cm3
                        SAT=_num(r[2]),                # cm3/cm3
                        FC=None if fc_raw is None else fc_raw / 100.0,   # % -> -
                        WP=None if wp_raw is None else wp_raw / 100.0,   # % -> -
                        OC_pct=_num(r[5]),
                        NO3_mgkg=_num(r[6]),
                        NH4_mgkg=_num(r[7]),
                        silt_pct=_num(r[8]),
                        clay_pct=_num(r[9]),
                        sand_pct=_num(r[10]),
                    )
                )
        if recs:
            profiles[prefix] = pd.DataFrame(recs).sort_values("top_cm").reset_index(drop=True)
    return profiles


def estimate_fc_wp(profiles, anchor="B0"):
    """
    给缺失 FC/WP 的剖面按逐层 '饱和含水量比例' 补齐。
    FC_x[i] = FC_anchor[i] * SAT_x[i] / SAT_anchor[i]，WP 同理。
    只在同层号（同为 0-10、10-20 ...）之间映射。
    """
    a = profiles[anchor]
    for name, df in profiles.items():
        if name == anchor:
            continue
        for i, row in df.iterrows():
            if pd.isna(row["FC"]) or pd.isna(row["WP"]):
                ratio = row["SAT"] / a.loc[i, "SAT"]
                if pd.isna(row["FC"]):
                    df.loc[i, "FC"] = round(a.loc[i, "FC"] * ratio, 4)
                if pd.isna(row["WP"]):
                    df.loc[i, "WP"] = round(a.loc[i, "WP"] * ratio, 4)
    return profiles


# --------------------------------------------------------------------------
# 2. 初始水分与初始氮（土壤表下半区，N/ICBL/SH2O/SNH4/SNO3）
# --------------------------------------------------------------------------
def read_initial_conditions():
    rows = _rows(SOIL_XLSX)
    # 定位表头行：B 列 == 'N' 且 C 列 == 'ICBL'
    start = None
    for i, r in enumerate(rows):
        if r[1] == "N" and r[2] == "ICBL":
            start = i + 1
            break
    if start is None:
        return pd.DataFrame()
    recs = []
    for r in rows[start:]:
        n = _num(r[1])
        if n is None:
            break
        recs.append(
            dict(
                treatment=int(n),
                layer_bottom_cm=_num(r[2]),
                SH2O=_num(r[3]),      # 初始体积含水率
                SNH4=_num(r[4]),      # 初始铵态氮 mg/kg
                SNO3=_num(r[5]),      # 初始硝态氮 mg/kg
            )
        )
    return pd.DataFrame(recs)


# --------------------------------------------------------------------------
# 3. 施肥  (N / FERTI / FDATE / FMCD / FACD / FDEP / FAMN)
# --------------------------------------------------------------------------
def read_fertilizer():
    rows = _rows(SOIL_XLSX)
    start = None
    for i, r in enumerate(rows):
        if r[1] == "N" and r[2] == "FERTI":
            start = i + 1
            break
    if start is None:
        return pd.DataFrame()
    recs = []
    for r in rows[start:]:
        n = _num(r[1])
        if n is None:
            break
        recs.append(
            dict(
                treatment=int(n),
                method=r[2],
                date=pd.to_datetime(r[3]).date().isoformat() if r[3] is not None else None,
                material=r[4],
                application=r[5],
                depth_cm=_num(r[6]),
                N_kgha=_num(r[7]),
            )
        )
    return pd.DataFrame(recs)


# --------------------------------------------------------------------------
# 4. 灌溉  (N / IRRIG / IDATE / IROP / IRVAL / EFIR)
# --------------------------------------------------------------------------
def read_irrigation():
    rows = _rows(SOIL_XLSX)
    start = None
    for i, r in enumerate(rows):
        if r[1] == "N" and r[2] == "IRRIG":
            start = i + 1
            break
    if start is None:
        return pd.DataFrame()
    recs = []
    for r in rows[start:]:
        n = _num(r[1])
        if n is None:
            break
        recs.append(
            dict(
                treatment=int(n),
                method=r[2],
                date=pd.to_datetime(r[3]).date().isoformat() if r[3] is not None else None,
                operation=r[4],
                amount_mm=_num(r[5]),
                efficiency=_num(r[6]),
            )
        )
    return pd.DataFrame(recs)


# --------------------------------------------------------------------------
# 5. 有机物料  (N / RDATE / RCOD / RAMT / RESN / RDEP)
# --------------------------------------------------------------------------
def read_residue():
    rows = _rows(SOIL_XLSX)
    start = None
    for i, r in enumerate(rows):
        if r[1] == "N" and r[2] == "RDATE":
            start = i + 1
            break
    if start is None:
        return pd.DataFrame()
    recs = []
    for r in rows[start:]:
        n = _num(r[1])
        if n is None:
            break
        recs.append(
            dict(
                treatment=int(n),
                date=pd.to_datetime(r[2]).date().isoformat() if r[2] is not None else None,
                material=r[3],
                amount_kgha=_num(r[4]),
                N_pct=_num(r[5]),
                depth_cm=_num(r[6]),
            )
        )
    return pd.DataFrame(recs)


# --------------------------------------------------------------------------
# 6. 气象
# --------------------------------------------------------------------------
def read_weather():
    rows = _rows(WEATHER_XLSX)
    header, body = rows[0], rows[1:]
    recs = []
    for r in body:
        doy = _num(r[0])
        if doy is None:
            continue
        doy = int(doy)
        year = 2000 + doy // 1000
        doy_in_year = doy % 1000
        date = pd.Timestamp(year=year, month=1, day=1) + pd.Timedelta(days=doy_in_year - 1)
        recs.append(
            dict(
                date=date.date().isoformat(),
                DOY=doy_in_year,
                SRAD_MJ_m2_d=_num(r[1]),   # 太阳辐射 MJ m-2 d-1
                Tmax_C=_num(r[2]),
                Tmin_C=_num(r[3]),
                Pre_mm=_num(r[4]),
                ET0_mm_d=_num(r[5]),       # FAO-56 参考蒸散 mm d-1
            )
        )
    return pd.DataFrame(recs).sort_values("date").reset_index(drop=True)


# --------------------------------------------------------------------------
# 主流程
# --------------------------------------------------------------------------
def parse_all(verbose=True):
    profiles = estimate_fc_wp(read_soil_profiles())
    for name, df in profiles.items():
        df.to_csv(OUT_DIR / f"soil_{name}.csv", index=False, encoding="utf-8-sig")

    ic = read_initial_conditions()
    ic.to_csv(OUT_DIR / "initial_conditions.csv", index=False, encoding="utf-8-sig")
    fert = read_fertilizer()
    fert.to_csv(OUT_DIR / "fertilizer.csv", index=False, encoding="utf-8-sig")
    irr = read_irrigation()
    irr.to_csv(OUT_DIR / "irrigation.csv", index=False, encoding="utf-8-sig")
    res = read_residue()
    res.to_csv(OUT_DIR / "residue.csv", index=False, encoding="utf-8-sig")
    wx = read_weather()
    wx.to_csv(OUT_DIR / "weather.csv", index=False, encoding="utf-8-sig")

    meta = dict(
        soil_profiles={k: v.to_dict(orient="records") for k, v in profiles.items()},
        n_initial_rows=len(ic),
        fertilizer_treatments=sorted(fert["treatment"].unique().tolist()) if len(fert) else [],
        irrigation_events=int(len(irr)),
        irrigation_total_mm=float(irr["amount_mm"].sum()) if len(irr) else 0.0,
        residue_treatments=sorted(res["treatment"].unique().tolist()) if len(res) else [],
        weather_start=wx["date"].iloc[0],
        weather_end=wx["date"].iloc[-1],
        weather_days=int(len(wx)),
    )
    (OUT_DIR / "meta.json").write_text(
        json.dumps(meta, ensure_ascii=False, indent=2), encoding="utf-8"
    )

    if verbose:
        print("=" * 66)
        print("数据解析完成 →", OUT_DIR)
        for name, df in profiles.items():
            print(f"\n[{name}] 剖面 {len(df)} 层  (BD / SAT / FC / WP)")
            print(df[["top_cm", "bottom_cm", "BD", "SAT", "FC", "WP"]].to_string(index=False))
        print(f"\n初始水分/氮: {len(ic)} 层   (SH2O "
              f"{ic['SH2O'].min():.3f}~{ic['SH2O'].max():.3f})")
        print(f"施肥: {len(fert)} 次, 处理 {meta['fertilizer_treatments']}")
        print(f"灌溉: {len(irr)} 次, 合计 {meta['irrigation_total_mm']:.0f} mm "
              f"({irr['date'].iloc[0]} ~ {irr['date'].iloc[-1]})")
        print(f"有机物料: {len(res)} 次, 处理 {meta['residue_treatments']}")
        print(f"气象: {meta['weather_start']} ~ {meta['weather_end']} "
              f"共 {meta['weather_days']} 天")
        print("=" * 66)
    return dict(profiles=profiles, initial=ic, fertilizer=fert, irrigation=irr,
                residue=res, weather=wx, meta=meta)


if __name__ == "__main__":
    parse_all()
