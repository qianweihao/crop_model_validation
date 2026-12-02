# DSSAT 校验（CERES-Maize，Py_DSSATTools）

五个试验的 DSSAT 复现，**输入、输出、图、结果全部按试验分开**：

| 试验 | 地点 / 品种 | 小区 | 输入输出 | 图 |
|---|---|---|---|---|
| `SD_SF` | 山东德州 / 乐农87 | 9 | `out/SD_SF/` | `fig/SD_SF/` |
| `XX_SF` | 河南新乡 / MY73 | 9 | `out/XX_SF/` | `fig/XX_SF/` |
| `SD_MY73` | 山东潍坊 / MY73 | 4 | `out/SD_MY73/` | `fig/SD_MY73/` |
| `XX_IRR` | 河南新乡 / 金华创826 | 5 | `out/XX_IRR/` | `fig/XX_IRR/` |
| `SD_DH997` | 山东德州 / 登海997 | 5 | `out/SD_DH997/` | `fig/SD_DH997/` |

`SD_DH997` 另有一个**对照情景 `ixim`**（`--scenario ixim`）：换 IXIM-Maize + 它的
`AX 550 / ALL 1200 / G2 900 / G3 4.0`，结果写 `out/SD_DH997/sim_ixim/`、图写 `X1–X5`。
两版对比见结果文档 §2.4。

> 目录名沿用数据集的 `trial_id`（`SF` = 水肥试验，`IRR` = 灌溉试验，
> `SD_MY73` = 潍坊品种展示）。`XX_IRR` 用的是新乡 MY73 的一套品种参数
> （不重新标定），只换施肥量/灌溉量与管理方式，见结果文档 §2.4。

## 文档

| 文件 | 内容 |
|---|---|
| [`report/DSSAT_INPUTS_OUTPUTS.md`](report/DSSAT_INPUTS_OUTPUTS.md) | 模型输入（气象/土壤/初始条件/管理/品种参数）、输出文件、可移植文件包 |
| [`report/DSSAT_RESULTS.md`](report/DSSAT_RESULTS.md) | 精度、逐小区、物候、LAI、氮响应与胁迫、已知限制、图件、补充分析 |

- 模型：DSSAT 4.8（`dscsm048`），CERES-Maize
- 驱动库：[Py_DSSATTools](https://github.com/daquinterop/Py_DSSATTools) 2.1.4
- 观测与土壤/气象数据复用 `analysis/out/dataset/`

## 结果速览

| 指标 | SD_SF（乐农87） | XX_SF（MY73） | SD_MY73（MY73） | XX_IRR（金华创826） | SD_DH997（登海997） |
|---|---|---|---|---|---|
| 产量 RRMSE | **5.80%** | **4.19%** | 21.89% | 5.54% | 5.89% |
| 产量偏差 | **−0.72%** | +0.85% | −21.85% | +3.15% | +1.59% |
| 生物量 RRMSE | 7.29% | 16.31% | 35.12% | 11.45% | **7.59%** |
| 生物量偏差 | −3.34% | −13.61% | −34.74% | −10.43% | **−4.88%** |
| LAI RMSE | 0.713 | **0.501** | 1.453 | 0.772 | 0.830 |
| 吐丝 / 成熟 偏差 | +1 / −5 d | +2 / — | −1 / 0 d | 0 / +8 d | **0 / 0 d** |
| 最终叶数 模拟/实测 | **20 / 20** | 20 / 21 | 20 / 20 | 20 / 20 | 20 / 20 |

> **口径说明（2026-12，仅 `SD_DH997`）**：它的 LAI 只统计 **08-04 起**、生物量只统计
> **08-29 前**（`TrialCfg.lai_from` / `biomass_to`）——该试验 07-03~07-28 的单株叶面积被
> 系统性测小 2.5~5.5 倍（SLW 反推 97~246 g/m²，正常 40–70），09-07 起生物量又跳了 +71~91%。
> 全序列口径另存 `sim/validate_stats_full.csv`。**其余四个试验一律按全序列报，参数未动。**

> **2026-11 定稿**：
> 1. 施肥方式按记录判定（`FACD_MODE="auto"`）：与灌溉同日 → `AP005`（随水施肥），
>    播前基肥 → `AP008`（种肥同播），其余 → `AP001`。原来全按表施尿素算，会多算氨挥发。
>    灌溉水利用系数 **0.90**（记录的是毛水量，写入的是有效水量）。
> 2. 品种参数：SD_SF `P1 250 / PHINT 51 / G3 6.2`（20 片叶、吐丝 08-10）；
>    **两个 MY73 共用一套** `P1 235 / P5 980 / G2 1300 / G3 4.6 / PHINT 50`
>    （`P5` 由潍坊实测 R6 = 10-08 锚定，新乡成熟期因此为 10-12）。
> 3. 物种参数 `PARSR` 0.50 → 0.55（仅两个 MY73）；
>    德州 `CTCNP1` 1.52 → **2.00** + 初始 NO₃ 系数 0.24 → **0.65**，
>    把 N 饱和点从 110 提到 **168 kg N/ha**（田间实测 177），产量 RRMSE 同时从 7.40% 降到 **5.80%**。
> 4. 潍坊**按农事记录整套施入**（2026-12 改）：基肥复合肥 80 斤/亩（按 15-15-15 折 90 kg N/ha，
>    种肥同播 `AP008`） + 尿素 25 斤/亩 ×2（随水 `AP005`）= 262.5 kg N/ha；灌溉 15 方/亩 ×7
>    = 157.5 mm 毛水量（有效 140 mm）。有真实投入，故打开氮限制（`NITRO=Y`）。
>    结果与旧的“270 kg N/ha + 100 mm + `NITRO=N`”假设**几乎完全一致**
>    （产量 9505、生物量 20050→20048），`NSTD` 峰值从 0 变为 **0.012（4 天）**、`WSGD` 仍为 0。
>
> `SD_MY73` 的产量/生物量低估（−22% / −35%）**不是管理造成的**：两种管理下模型都无水氮胁迫，
> 已跑在潜在生产水平上。要匹配实测 12.2 t/ha，潜在生产力需提高约 28%
> （`DSSAT_SLPF=1.28` → 11.99 t/ha；生物量仍偏低）。绝对误差不能当模型精度，见结果文档 §4。
> 5. 新增 `XX_IRR`（新乡灌溉试验，金华创826，2026-12）：**品种参数直接沿用新乡 MY73，不重新标定**，
>    只把管理改成该试验的记录（基肥 28-6-6 缓控释肥 135 kg N/ha **表层撒施 `AP001`**，
>    尿素 54/54/27 kg N/ha 与灌溉同日 → **水肥一体化 `AP005`**，灌溉 13–74 mm）。
>    结果：产量 RRMSE **5.54%**（偏差 +3.15%）、生物量 RRMSE 11.45%（−10.4%）、
>    吐丝 0 d、成熟 +8 d（`P5 980` 是潍坊锚定的）。说明这套 MY73 参数**不是只能配 MY73**。
> 6. 新增 `SD_DH997`（德州外围，登海997，2026-12）：**单独标定**，`s03_calibrate.py --trial SD_DH997`。
>    `P1 255 / P5 940` → 吐丝 08-09、成熟 10-08 **0/0 d**；`G3` 4.6 → **5.4** → 产量 RRMSE **5.89%**（+1.59%）。
>    `G2` 仍 1300（无约束最优顶到 1700，等于用不现实的库容买产量，已否决）。
>    生物量 −32.6% 的原因和潍坊同一条：**09-07 观测跳变**；截至 08-29 生物量偏差只有 **−0.8%（RRMSE 11.9%）**。

## 目录

```
analysis/dssat/
  src/
    dssat_common.py        试验注册表、导入垫片、输入构建、运行器
    s01_inputs.py          写 .WTH/.SOL，导出输入审计表与管理日程
    s02_run.py             批量运行 → out/<trial>/sim/dssat_daily.csv
    s03_calibrate.py       品种参数分阶段标定 → calibration_log.csv
    s04_validate.py        精度、物候、LAI 平台期 → validate_*.csv
    s05_figures.py         D1–D4（+ N1–N4 额定密度）
    s06_nstress.py         D5 氮胁迫（+ N5）
    s07_diag.py            诊断：密度 / 单株叶面积 / 生物量·HI / 穗粒数
    s08_bundle.py          生成可直接运行的 DSSAT 文件包
    s09_my73_questions.py  MY73：密度敏感性 / IXIM / 共用品种参数
    s10_leafarea_shared.py 单株叶面积定标 + 共用品种参数（产量/生物量优先）
    s11_ixim_eval.py       IXIM vs CERES 精度对比
    s12_leafnumber.py      叶片数（L#SD）vs 实测可见叶
    s13_phint.py           PHINT × P1 扫描
    s14_sd_sf_phint55.py   SD_SF 出叶间隔优化
    s15_quadrat.py         德州 kg/亩 产量对比（小区实测 / 10 米双行 / 两种密度）
    s17_density_response.py 密度响应曲线（3 个氮水平 x 7 个密度）
    s18_nresponse_tune.py  氮响应重标定（按田间饱和点搜索 CTCNP1 x nitrate_scale）
    run_all.py             依次跑两个水肥试验
  out/<trial>/{weather,soil,mgmt,sim,bundle,diag}
  fig/<trial>/{D1..D5, N1..N5, diag/}
  report/
    DSSAT_INPUTS_OUTPUTS.md   DSSAT_RESULTS.md
```

## 运行

```bash
# 单个试验
python analysis/dssat/src/s01_inputs.py --trial SD_SF
python analysis/dssat/src/s02_run.py    --trial SD_SF
python analysis/dssat/src/s03_calibrate.py --trial SD_SF   # 可选，约 4-5 分钟
python analysis/dssat/src/s04_validate.py  --trial SD_SF
python analysis/dssat/src/s05_figures.py   --trial SD_SF
python analysis/dssat/src/s06_nstress.py   --trial SD_SF

# 两个水肥试验一起跑（s03 较慢，默认跳过）
python analysis/dssat/src/run_all.py
```

`--trial` 省略时默认 `SD_SF`。加 `--scenario nominal` 即用额定播种密度重跑，
结果写到 `out/<trial>/sim_nominal/`、图写到 `fig/<trial>/N1–N5`（D 系列不受影响）：

```bash
for s in s02_run s04_validate s05_figures s06_nstress; do
  python analysis/dssat/src/$s.py --trial SD_SF --scenario nominal
done
```

`--scenario` 还有第三个选项 `ixim`（换模型 + 品种参数），例如：

```bash
for s in s02_run s04_validate s05_figures s06_nstress; do
  python analysis/dssat/src/$s.py --trial SD_DH997 --scenario ixim
done
```

`s02_run.py` 支持临时覆盖品种参数与初始硝态氮：

```bash
python analysis/dssat/src/s02_run.py --trial XX_SF --cultivar P1=235,PHINT=50 --nitrate-scale 0.55
```

## 图件系列

| 系列 | 位置 | 内容 |
|---|---|---|
| C / L | `analysis/out/fig/` | APSIM（既有，非本目录） |
| D1–D5 | `fig/<trial>/` | DSSAT，实测留苗密度（`out/<trial>/sim/`） |
| N1–N5 | `fig/<trial>/` | DSSAT，额定播种密度（`out/<trial>/sim_nominal/`） |
| E–L | `fig/<trial>/diag/` | 补充分析图：E 诊断、F 单株叶面积、G 共用品种参数、H 叶片数、I PHINT 优化、J 叶数 20 方案、**K 产量 kg/亩 对比**、**L 密度响应** |

每张图的标题写成 `前缀｜试验｜密度　内容`，例如
`D1｜德州水肥试验 乐农87｜实测留苗密度　逐小区 LAI：实测 vs 模拟`。
`SD_MY73` 没有实测留苗、只有单一氮水平，所以只有 D1–D3；
`K`/`L` 只对 `SD_SF` 生成（需要小区实测 + 多氮水平）。

## 环境说明

DSSATTools 2.1.4 在 Windows 上有几个坑，`dssat_common.py` 已处理：

1. **导入**：库把 `static/` 镜像到 `%TEMP%/DSSAT048` 时用 `os.symlink`，
   无开发者模式会抛 `WinError 1314`。导入前清空该目录并把 `os.symlink` 降级为真实拷贝。
2. **输入格式**：土壤剖面 ID 必须 10 字符且不含下划线、`*SOILS` 描述限 18 字符、
   `@SITE` 需 `F8.3` 才装得下 113.93 的经度；`*TREATMENTS` 因子行必须是整数，
   若某处理无施肥（0 N 对照）库会写出 `0.0`，DSSAT 只输出 MgmtOps/OVERVIEW 而不报错。
3. **IXIM**：DSSATTools 硬编码了 CERES 的 6 参数品种记录，用 IXIM 时需要
   把 `CULTIVAR_HEADER_FMT/ROWS_FMT` 扩到 8 列（多 `AX`/`ALL`），
   并重绑 `_row_writer`，否则参数写不进 CUL。

另注意：模块级默认参数在 import 时绑定，切换试验后必须显式传参或在使用前解析
（`s02_run.py` 的 `--nitrate-scale` 已改为 `None` 再解析）。
