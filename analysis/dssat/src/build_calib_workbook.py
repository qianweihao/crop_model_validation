"""Build one Excel workbook documenting the whole DSSAT cultivar calibration.

Sheets
  0_说明               方法与结论
  1_物候_P1xP5         P1 x P5 网格（吐丝/成熟误差）
  2_冠层_PHINT         PHINT 网格（LAI RMSE + 物候惩罚）
  3_产量_G2xG3         G2 x G3 网格（产量 RRMSE/偏差、粒数、粒重）
  4_G2单维             G2 单维扫描（共用 MY73 集 + 登海997）
  5_物种级_PARSR_SLPF  PARSR x SLPF（非品种参数，作对照）
  6_参考范围           DSSAT 自带品种文件的 G2/G3 范围
  7_最终参数与精度     采用值 + 最终精度 + 是否在参考范围
"""
from __future__ import annotations

import dataclasses
import os
import statistics as st
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import dssat_common as dc  # noqa: E402

TRIALS = [("SD_SF", "乐农87", "德州水肥试验"),
          ("XX_SF", "MY73", "新乡水肥试验"),
          ("SD_DH997", "登海997", "德州外围展示")]
SHARED_NOTE = "（潍坊 SD_MY73、新乡灌溉 XX_IRR 直接沿用新乡 MY73 这套参数，不单独标定）"

P1_GRID = [215, 235, 250, 255, 265, 275]
P5_GRID = [860, 880, 900, 940, 960, 980]
PHINT_GRID = [46, 48, 50, 51, 52, 54, 56]
OBS_LEAVES = {"SD_SF": 20, "XX_SF": 21, "SD_DH997": 20}   # 实测最终叶数
G2_GRID = [700, 900, 1100, 1300, 1500]
G3_GRID = [4.0, 4.6, 5.4, 6.2, 7.0]


def lai_rmse(trial: str, pars: dict) -> float:
    dc.set_trial(trial)
    obs = dc.load_obs()
    lo = getattr(dc.CFG, "lai_from", None)
    lo = pd.Timestamp(lo) if lo else None
    se = []
    for p in dc.ORDER:
        g, _ = dc.run_plot(p, pars)
        gg = g.set_index(g["date"].dt.normalize())
        o = obs[obs["plot"] == p].dropna(subset=["lai_plot"])
        for r in o.itertuples():
            ts = pd.Timestamp(r.date).normalize()
            if lo is not None and ts < lo:
                continue
            if ts in gg.index:
                se.append((gg.loc[ts, "LAID"] - r.lai_plot) ** 2)
    return float(np.sqrt(np.mean(se))) if se else np.nan


def yield_stats(trial: str, pars: dict, species: dict | None = None):
    dc.set_trial(trial)
    if species is not None:                      # 物种级覆盖必须在 set_trial 之后生效
        dc.CFG = dataclasses.replace(dc.CFG, species=dict(species))
    yobs = dc.load_yield()["yield_dry_kg_ha"].values
    sim, kern, gw, hi = [], [], [], []
    for p in dc.ORDER:
        _, s = dc.run_plot(p, pars)
        sim.append(float(s["HWAM"]))
        kern.append(float(s["H#AM"]))
        gw.append(float(s["HWUM"]) * 1000)
        hi.append(float(s["HIAM"]))
    sim = np.array(sim)
    return dict(rrmse=float(np.sqrt(np.mean((sim - yobs) ** 2)) / yobs.mean() * 100),
                bias=float((sim.sum() / yobs.sum() - 1) * 100),
                kern=float(np.mean(kern)), gw=float(np.mean(gw)), hi=float(np.mean(hi)))


def pheno(trial: str, pars: dict):
    dc.set_trial(trial)
    _, s = dc.run_plot(dc.CONTROL_PLOT, pars)
    return dc.dssat_date(s.get("ADAT")), dc.dssat_date(s.get("MDAT"))


# ---------------------------------------------------------------- 1) P1 x P5
print("== 1) P1 x P5", flush=True)
rows = []
for tid, var, site in TRIALS:
    dc.set_trial(tid)
    oa, om = dc.OBS_ANTHESIS, dc.OBS_MATURITY
    for p1 in P1_GRID:
        for p5 in P5_GRID:
            a, m = pheno(tid, dict(dc.DEFAULT_CULTIVAR, P1=float(p1), P5=float(p5)))
            da = abs((a - oa).days) if a is not None else 99
            dm = abs((m - om).days) if m is not None else 99
            rows.append(dict(试验=site, 品种=var, P1=p1, P5=p5,
                             吐丝=a.strftime("%m-%d") if a is not None else "-",
                             成熟=m.strftime("%m-%d") if m is not None else "-",
                             实测吐丝=oa.strftime("%m-%d"), 实测成熟=om.strftime("%m-%d"),
                             Δ吐丝d=a - oa if False else (a - oa).days if a is not None else np.nan,
                             Δ成熟d=(m - om).days if m is not None else np.nan,
                             得分=2 * da + dm,
                             是否采用="★" if (int(dc.CFG.cultivar["P1"]) == p1
                                              and int(dc.CFG.cultivar["P5"]) == p5) else ""))
P1P5 = pd.DataFrame(rows)

# ---------------------------------------------------------------- 2) PHINT
print("== 2) PHINT", flush=True)
rows = []
for tid, var, site in TRIALS:
    dc.set_trial(tid)
    base = dict(dc.DEFAULT_CULTIVAR)
    oa, om = dc.OBS_ANTHESIS, dc.OBS_MATURITY
    for ph in PHINT_GRID:
        pars = dict(base, PHINT=float(ph))
        r = lai_rmse(tid, pars)
        a, m = pheno(tid, pars)
        da = abs((a - oa).days) if a is not None else 30
        dm = abs((m - om).days) if m is not None else 30
        g, s = dc.run_plot(dc.CONTROL_PLOT, pars)
        rows.append(dict(试验=site, 品种=var, PHINT=ph, LAI_RMSE=round(r, 3),
                         LAI峰值=round(float(s["LAIX"]), 2),
                         最终叶数=int(float(g["L#SD"].max())),
                         实测叶数=OBS_LEAVES.get(tid, np.nan),
                         Δ吐丝d=(a - oa).days if a is not None else np.nan,
                         Δ成熟d=(m - om).days if m is not None else np.nan,
                         得分=round(r + 0.03 * da + 0.02 * dm, 3),
                         是否采用="★" if float(dc.CFG.cultivar["PHINT"]) == ph else ""))
PHINT = pd.DataFrame(rows)

# ---------------------------------------------------------------- 3) G2 x G3
print("== 3) G2 x G3", flush=True)
rows = []
for tid, var, site in TRIALS:
    dc.set_trial(tid)
    base = dict(dc.DEFAULT_CULTIVAR)
    for g2 in G2_GRID:
        for g3 in G3_GRID:
            q = yield_stats(tid, dict(base, G2=float(g2), G3=float(g3)))
            rows.append(dict(试验=site, 品种=var, G2=g2, G3=g3,
                             产量RRMSE=round(q["rrmse"], 2), 产量偏差=round(q["bias"], 1),
                             粒数m2=round(q["kern"]), 粒重mg=round(q["gw"], 1),
                             HI模拟=round(q["hi"], 3),
                             是否采用="★" if (float(dc.CFG.cultivar["G2"]) == g2
                                              and float(dc.CFG.cultivar["G3"]) == g3) else ""))
G2G3 = pd.DataFrame(rows)

# ---------------------------------------------------------------- 4) G2 单维
print("== 4) G2 单维", flush=True)
G2SW = pd.read_csv(ROOT / "analysis/dssat/out/XX_SF/diag/g2_calibration.csv")
rows = []
for _, r in G2SW.iterrows():
    rows.append(dict(参数集="MY73 共用集（新乡水肥/新乡灌溉/潍坊）", G2=int(r["G2"]),
                     新乡水肥_产量RRMSE=r["XX_SF_yRRMSE"], 新乡水肥_产量偏差=r["XX_SF_yBias"],
                     新乡灌溉_产量RRMSE=r["XX_IRR_yRRMSE"], 新乡灌溉_产量偏差=r["XX_IRR_yBias"],
                     潍坊_产量RRMSE=r["SD_MY73_yRRMSE"], 潍坊_产量偏差=r["SD_MY73_yBias"],
                     三试验均值=round(float(r["mean_yRRMSE"]), 2),
                     粒数m2=round(float(r["XX_SF_kern"])), 粒重mg=round(float(r["XX_SF_gw"]), 1),
                     是否采用="★" if int(r["G2"]) == 1300 else ""))
for g2 in range(700, 1701, 100):
    q = yield_stats("SD_DH997", dict(dc.DEFAULT_CULTIVAR, G2=float(g2), G3=5.4))
    rows.append(dict(参数集="登海997（G3 固定 5.4）", G2=g2,
                     新乡水肥_产量RRMSE=np.nan, 新乡水肥_产量偏差=np.nan,
                     新乡灌溉_产量RRMSE=np.nan, 新乡灌溉_产量偏差=np.nan,
                     潍坊_产量RRMSE=np.nan, 潍坊_产量偏差=np.nan,
                     三试验均值=round(q["rrmse"], 2), 粒数m2=round(q["kern"]), 粒重mg=round(q["gw"], 1),
                     是否采用="★" if g2 == 1300 else ""))
G2SW = pd.DataFrame(rows)

# ---------------------------------------------------------------- 5) PARSR x SLPF
print("== 5) PARSR x SLPF", flush=True)
rows = []
for tid, var, site in TRIALS:
    for parsr in [0.50, 0.55]:
        for slpf in [1.0, 1.2]:
            os.environ["DSSAT_SLPF"] = f"{slpf}"
            dc.set_trial(tid)          # 必须先绑定试验，DEFAULT_CULTIVAR 才是这一品种的
            sp = dict(dc.TRIALS[tid].species, PARSR=parsr)   # 保留该试验自己的物种参数（如 CTCNP1）
            q = yield_stats(tid, dict(dc.DEFAULT_CULTIVAR), species=sp)
            rows.append(dict(试验=site, 品种=var, PARSR=parsr, SLPF=slpf,
                             产量RRMSE=round(q["rrmse"], 2), 产量偏差=round(q["bias"], 1),
                             粒重mg=round(q["gw"], 1)))
            os.environ.pop("DSSAT_SLPF", None)
            dc.set_trial(tid)
SPEC = pd.DataFrame(rows)

# ---------------------------------------------------------------- 6) 参考范围
rows, lst = [], []
for p in sorted(x for x in dc.SPECIES_FILE.parent.glob("*.CUL") if x.name.startswith("MZ")):
    recs = []
    for line in open(p, encoding="cp437", errors="replace"):
        if line.startswith(("!", "*")) or not line.strip():
            continue
        q = line.split()
        if len(q) < 10:
            continue
        try:
            v = list(map(float, q[4:10]))
        except Exception:
            continue
        recs.append((q[1], v))
        lst.append(dict(品种文件=p.name, 品种=q[1], P1=v[0], P2=v[1], P5=v[2],
                        G2=v[3], G3=v[4], PHINT=v[5]))
    g2 = [r[1][3] for r in recs]
    g3 = [r[1][4] for r in recs]
    rows.append(dict(品种文件=p.name, 品种数=len(recs),
                     G2最小=min(g2), G2中位=st.median(g2), G2最大=max(g2),
                     G3最小=min(g3), G3中位=st.median(g3), G3最大=max(g3)))
REF = pd.DataFrame(rows)
LST = pd.DataFrame(lst)

# ---------------------------------------------------------------- 7) 最终参数与精度
print("== 7) 最终参数与精度", flush=True)
rows = []
for tid, var, site in [("SD_SF", "乐农87", "德州水肥试验"),
                       ("XX_SF", "MY73", "新乡水肥试验"),
                       ("SD_MY73", "MY73", "潍坊品种展示"),
                       ("XX_IRR", "金华创826", "新乡灌溉试验"),
                       ("SD_DH997", "登海997", "德州外围展示")]:
    dc.set_trial(tid)
    stt = pd.read_csv(dc.SIM / "validate_stats.csv").set_index("metric")["value"]
    c = dc.CFG.cultivar
    rows.append(dict(试验=site, 品种=var,
                     P1=c["P1"], P2=c["P2"], P5=c["P5"], G2=c["G2"], G3=c["G3"], PHINT=c["PHINT"],
                     PARSR=dc.CFG.species.get("PARSR", 0.50), SLPF=getattr(dc.CFG, "slpf", 1.0),
                     产量RRMSE=round(float(stt["yield_rrmse_pct"]), 2),
                     产量偏差=round(float(stt["yield_bias_pct"]), 2),
                     生物量RRMSE=round(float(stt["biomass_rrmse_pct"]), 2),
                     生物量偏差=round(float(stt["biomass_bias_pct"]), 2),
                     LAI_RMSE=round(float(stt["lai_rmse"]), 3),
                     G2在范围="是" if c["G2"] <= 1170 else "否（参考上限 1170）",
                     G3在范围="是" if 5.0 <= c["G3"] <= 16.5 else "否（参考 5.0–16.5）"))
FINAL = pd.DataFrame(rows)

NOTE = pd.DataFrame({
    "项目": ["文件用途", "标定对象", "标定顺序", "1 物候（P1×P5）",
             "2 冠层（PHINT）", "3 产量（G2×G3）", "4 G2 单维复核", "PHINT 的取舍",
             "5 物种级参数", "评分口径", "结论 A", "结论 B", "结论 C",
             "复现命令", "说明"],
    "内容": [
        "DSSAT-CERES 玉米品种参数的完整标定过程与精度，用于对外说明参数取值依据",
        "乐农87（SD_SF）、MY73（XX_SF，共用给潍坊/新乡灌溉）、登海997（SD_DH997）" + SHARED_NOTE,
        "先物候、再冠层、最后产量（顺序不可颠倒，否则生长参数会吸收物候误差）",
        "P1（苗期热时）× P5（吐丝→成熟热时）6×6 网格，评分 = 2×|Δ吐丝| + |Δ成熟|（天）",
        "PHINT（出叶间隔）46–56，评分 = LAI RMSE + 0.03×|Δ吐丝| + 0.02×|Δ成熟|",
        "LAI RMSE 单独看偏好更大的 PHINT（叶少叶大），但实测最终叶数 20–21 把范围锁在 50–51；"
        "两者冲突时以叶数为准，故乐农87 取 51、MY73 取 50、登海997 取 50",
        "G2（单株最大粒数潜力）× G3（灌浆速率）5×5 网格，评分 = 产量 RRMSE（另记录粒数/粒重）",
        "固定其他参数，G2 = 700–1700 单维扫描，三个共用试验同时评分，检验是否为内部极小点",
        "PARSR（太阳辐射→PAR）与 SLPF（土壤生产力因子）为物种/土壤级参数，仅作敏感性对照",
        "产量：小区实测干重；生物量：08-29 前（潍坊口径）；LAI：08-04 起（登海997）",
        "三个品种的物候都能标到 0–2 天（吐丝/成熟），P1/P5 在参考范围内",
        "PHINT 50–51、G3 4.6–6.2 对 LAI 与产量都不敏感（LAI RMSE 变化 <0.3），故取整值",
        "G2 与 G3 只能定住乘积（产量），二者不可辨识；最终由“收获指数”观测决定，详见 3/4 两张表",
        "python analysis/dssat/src/s03_calibrate.py --trial <SD_SF|XX_SF|SD_DH997>；本表由 build_calib_workbook.py 一次生成",
        "G2 出界（1300 > 1170）的原因与替代方案见 4_G2单维 与 7_最终参数与精度",
    ]})

out = ROOT / "analysis/dssat/report/品种参数标定记录.xlsx"
with pd.ExcelWriter(out, engine="openpyxl") as w:
    NOTE.to_excel(w, sheet_name="0_说明", index=False)
    P1P5.to_excel(w, sheet_name="1_物候_P1xP5", index=False)
    PHINT.to_excel(w, sheet_name="2_冠层_PHINT", index=False)
    G2G3.to_excel(w, sheet_name="3_产量_G2xG3", index=False)
    G2SW.to_excel(w, sheet_name="4_G2单维", index=False)
    SPEC.to_excel(w, sheet_name="5_物种级_PARSR_SLPF", index=False)
    REF.to_excel(w, sheet_name="6_参考范围", index=False)
    LST.to_excel(w, sheet_name="6b_参考品种清单", index=False)
    FINAL.to_excel(w, sheet_name="7_最终参数与精度", index=False)
    for name, ws in w.sheets.items():
        for col in ws.columns:
            width = max(len(str(c.value)) if c.value is not None else 0 for c in col)
            ws.column_dimensions[col[0].column_letter].width = min(max(9, width * 1.5), 46)
        ws.freeze_panes = "A2"

print("written", out)
print(PHINT.to_string(index=False))
print(FINAL.to_string(index=False))
