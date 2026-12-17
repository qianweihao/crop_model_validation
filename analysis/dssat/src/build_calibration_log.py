"""Flatten the existing calibration grids into one row-per-parameter-set log.

No simulation: everything comes from the already-saved grids
  report/品种参数标定记录.xlsx  (sheets 1_物候 / 2_冠层 / 3_产量 / 4_G2单维 / 5_物种级)
  out/XX_SF/diag/g2_calibration.csv
"""
from __future__ import annotations

import sys
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import dssat_common as dc  # noqa: E402

WB = ROOT / "analysis/dssat/report/品种参数标定记录.xlsx"
SITE2TRIAL = {"德州水肥试验": "SD_SF", "新乡水肥试验": "XX_SF",
              "潍坊品种展示": "SD_MY73", "新乡灌溉试验": "XX_IRR",
              "德州外围展示": "SD_DH997"}

BASE = {}
for tid in SITE2TRIAL.values():
    c = dc.TRIALS[tid]
    BASE[tid] = dict(P1=c.cultivar["P1"], P2=c.cultivar["P2"], P5=c.cultivar["P5"],
                     G2=c.cultivar["G2"], G3=c.cultivar["G3"], PHINT=c.cultivar["PHINT"],
                     PARSR=c.species.get("PARSR", 0.50),
                     CTCNP1=c.species.get("CTCNP1", 1.52),
                     SLPF=getattr(c, "slpf", 1.0))

rows = []


def add(trial_site, stage, label, over, metrics):
    tid = SITE2TRIAL[trial_site]
    p = dict(BASE[tid]); p.update(over)
    rows.append(dict(阶段=stage, 试验=trial_site, 品种=dc.TRIALS[tid].variety,
                     变动参数=label, **p, **metrics))


# --- 1 物候：P1 x P5 ---
d = pd.read_excel(WB, sheet_name="1_物候_P1xP5")
for _, r in d.iterrows():
    add(r["试验"], "① 物候", f"P1={r['P1']}, P5={r['P5']}", dict(P1=float(r["P1"]), P5=float(r["P5"])),
        dict(吐丝=r["吐丝"], 成熟=r["成熟"], **{"Δ吐丝d": r["Δ吐丝d"], "Δ成熟d": r["Δ成熟d"]},
             物候得分=r["得分"], 是否采用=r["是否采用"]))

# --- 2 冠层：PHINT ---
d = pd.read_excel(WB, sheet_name="2_冠层_PHINT")
for _, r in d.iterrows():
    add(r["试验"], "② 冠层", f"PHINT={r['PHINT']}", dict(PHINT=float(r["PHINT"])),
        dict(LAI_RMSE=r["LAI_RMSE"], LAI峰值=r["LAI峰值"], 模拟叶数=r["最终叶数"],
             实测叶数=r["实测叶数"], **{"Δ吐丝d": r["Δ吐丝d"], "Δ成熟d": r["Δ成熟d"]},
             是否采用=r["是否采用"]))

# --- 3 产量：G2 x G3 ---
d = pd.read_excel(WB, sheet_name="3_产量_G2xG3")
for _, r in d.iterrows():
    add(r["试验"], "③ 产量", f"G2={r['G2']}, G3={r['G3']}", dict(G2=float(r["G2"]), G3=float(r["G3"])),
        dict(产量RRMSE=r["产量RRMSE"], 产量偏差=r["产量偏差"], 粒数m2=r["粒数m2"],
             粒重mg=r["粒重mg"], HI模拟=r["HI模拟"], 是否采用=r["是否采用"]))

# --- 4 G2 单维（MY73 共用集三试验 + 登海997）---
d = pd.read_excel(WB, sheet_name="4_G2单维")
for _, r in d.iterrows():
    if "登海997" in str(r["参数集"]):
        add("德州外围展示", "④ G2 单维", f"G2={r['G2']}", dict(G2=float(r["G2"])),
            dict(产量RRMSE=r["三试验均值"], 粒数m2=r["粒数m2"], 粒重mg=r["粒重mg"],
                 是否采用=r["是否采用"]))
    else:
        for site, col in [("新乡水肥试验", r["新乡水肥_产量RRMSE"]),
                          ("新乡灌溉试验", r["新乡灌溉_产量RRMSE"]),
                          ("潍坊品种展示", r["潍坊_产量RRMSE"])]:
            if pd.isna(col):
                continue
            add(site, "④ G2 单维", f"G2={r['G2']}", dict(G2=float(r["G2"])),
                dict(产量RRMSE=round(float(col), 2), 粒数m2=r["粒数m2"], 粒重mg=r["粒重mg"],
                     是否采用=r["是否采用"]))

# --- 5 物种级 PARSR x SLPF ---
d = pd.read_excel(WB, sheet_name="5_物种级_PARSR_SLPF")
for _, r in d.iterrows():
    add(r["试验"], "⑤ 物种级", f"PARSR={r['PARSR']}, SLPF={r['SLPF']}",
        dict(PARSR=float(r["PARSR"]), SLPF=float(r["SLPF"])),
        dict(产量RRMSE=r["产量RRMSE"], 产量偏差=r["产量偏差"], 粒重mg=r["粒重mg"]))

LOG = pd.DataFrame(rows)
LOG.insert(0, "序号", range(1, len(LOG) + 1))
cols = ["序号", "阶段", "试验", "品种", "变动参数", "P1", "P2", "P5", "G2", "G3", "PHINT",
        "PARSR", "CTCNP1", "SLPF", "产量RRMSE", "产量偏差", "生物量RRMSE", "生物量偏差",
        "LAI_RMSE", "LAI峰值", "粒数m2", "粒重mg", "HI模拟", "吐丝", "成熟", "Δ吐丝d",
        "Δ成熟d", "物候得分", "模拟叶数", "实测叶数", "是否采用"]
LOG = LOG.reindex(columns=[c for c in cols if c in LOG.columns])
LOG["是否采用"] = LOG["是否采用"].fillna("")

NOTE = pd.DataFrame({"项目": ["这张表是什么", "一行代表什么", "怎么得到的", "阶段含义", "★ 标记", "复现"],
                     "内容": ["DSSAT-CERES 玉米品种参数的逐条调参记录（全量参数 + 精度）",
                              "一组完整参数（P1/P2/P5/G2/G3/PHINT/PARSR/CTCNP1/SLPF）+ 该组算出的精度指标",
                              "全部取自已保存的网格结果（品种参数标定记录.xlsx），未重新模拟；"
                              "未参与变动的参数一律填该品种的采用值",
                              "① 物候（P1×P5，看吐丝/成熟误差）→ ② 冠层（PHINT，看 LAI RMSE 与叶数）"
                              "→ ③ 产量（G2×G3，看产量 RRMSE/粒数/粒重）→ ④ G2 单维复核 → ⑤ 物种级 PARSR/SLPF",
                              "★ 即当前正式采用的那一组参数",
                              "python analysis/dssat/src/build_calibration_log.py"]})

out_x = ROOT / "analysis/dssat/report/调参记录_全量参数.xlsx"
LOG.to_csv(ROOT / "analysis/dssat/report/调参记录_全量参数.csv", index=False, encoding="utf-8-sig")
with pd.ExcelWriter(out_x, engine="openpyxl") as w:
    LOG.to_excel(w, sheet_name="调参记录", index=False)
    NOTE.to_excel(w, sheet_name="说明", index=False)
    for name, ws in w.sheets.items():
        for col in ws.columns:
            width = max(len(str(c.value)) if c.value is not None else 0 for c in col)
            ws.column_dimensions[col[0].column_letter].width = min(max(8, width * 1.4), 40)
        ws.freeze_panes = "A2"
print("written", out_x, len(LOG), "rows", len(LOG.columns), "cols")
print(LOG.groupby(["阶段", "试验"]).size().to_string())
