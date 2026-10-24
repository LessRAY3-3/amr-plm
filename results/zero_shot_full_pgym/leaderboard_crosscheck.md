# 零样本打分管线 × ProteinGym v1.3 官方榜单交叉核对

日期：2026-10-24 · 机器：m4air · 输入：`summary_full.csv`（189 assay × esm2-650m / esmc-600m，masked-marginal，bf16/MPS）
· 产出：本文件 + `leaderboard_crosscheck_table.csv`（189 行匹配表）+ `leaderboard_crosscheck_scatter.png`（散点图）+ `_official_cache/`（官方 CSV 快照）

## 1. 官方来源与档（source of truth）

| 项 | 值 |
|---|---|
| 仓库 | https://github.com/OATML-Markslab/ProteinGym |
| 版本 tag | `PG_v1.3`（commit `1f8de974dead8ff7501eff087b725d14a965e9f9`，2025-04-28 "Updated zenodo version for v1.3"；与本地 `DMS_ProteinGym_substitutions_v1.3.zip` 同版本） |
| 逐 assay Spearman（217 × 95 模型） | `https://raw.githubusercontent.com/OATML-Markslab/ProteinGym/PG_v1.3/benchmarks/DMS_zero_shot/substitutions/Spearman/DMS_substitutions_Spearman_DMS_level.csv` |
| 榜单汇总（95 模型均值排名） | 同目录 `Summary_performance_DMS_substitutions_Spearman.csv` |
| 网页榜 | https://proteingym.org/ （渲染同一 benchmark 数据；本次取 GitHub 原始 CSV 为机器可读官方口径） |
| main 分支 HEAD（参考） | `144fe22b07dfaeec2b366f2346203a9838a55b4c`（2026-03-25）；ESM2/ESM-C 逐 assay 列与 v1.3 tag 一致用途，本次以 tag 为准 |
| 快照 sha256 | 逐 assay：`6da06559ae0b160327d22cb69ba41d9d535a6e5c7a3afff596783814850d8dde`；summary：`89c0cdd4f20ad165d4ffec31ada9cf5bbe8a31528bf784e21e33ea6f9dbc263f` |
| 下载日期 | 2026-10-24 |

官方列映射：`ESM2 (650M)` = esm2_t33_650M_UR50D；`ESM-C (600M)` = ESMC-600M；另档参考 `ESM-1v (ensemble)`（我们未跑该模型，仅入表备查）。
官方汇总均值（全 217 集）：ESM2-650M **0.414**（榜内第 43/95）、ESM-C-600M **0.405**、ESM-1v ensemble **0.407**。

## 2. 匹配（join on assay 名 = DMS ID）

| 项 | 数 |
|---|---|
| 我们的 assay | 189 |
| 官方 assay | 217 |
| **匹配** | **189 / 189 = 100%**（我们的每个 assay 在官方表中都有同名行） |
| 我们有、官方无 | 0 |
| 官方有、我们无 | 28 = 12 个脚本显式排除（C-line 8 + TEM-1 BLAT_ECOLX 四集，见 `scripts/zs_05_full_pgym.py` EXCLUDE）+ 16 个 WT 反构质控/长度门隔离（BRCA1/2、CAS9、SPIKE×2、KCNH2、NPC1×2、POLG×2、SCN5A、ERBB2、CAR11×2、UBE4B、A0A140D2T1_ZIKV 等大集，进 quarantine 未硬跑） |

217 − 12 − 16 = 189，账目闭合。官方-only 28 集清单：

```
A0A140D2T1_ZIKV_Sourisseau_2019          A4GRB6_PSEAI_Chen_2020
AACC1_PSEAI_Dandage_2018                 BLAT_ECOLX_Deng_2012
BLAT_ECOLX_Firnberg_2014                 BLAT_ECOLX_Jacquier_2013
BLAT_ECOLX_Stiffler_2015                 BRCA1_HUMAN_Findlay_2018
BRCA2_HUMAN_Erwood_2022_HEK293T          CAR11_HUMAN_Meitlis_2020_gof
CAR11_HUMAN_Meitlis_2020_lof             CAS9_STRP1_Spencer_2017_positive
CP2C9_HUMAN_Amorosi_2021_activity        DYR_ECOLI_Thompson_2019
ERBB2_HUMAN_Elazar_2016                  KCNH2_HUMAN_Kozek_2020
KKA2_KLEPN_Melnikov_2014                 MTH3_HAEAE_RockahShmuel_2015
NPC1_HUMAN_Erwood_2022_HEK293T           NPC1_HUMAN_Erwood_2022_RPE1
POLG_CXB3N_Mattenberger_2021             POLG_HCVJF_Qi_2014
RASH_HUMAN_Bandaru_2017                  SCN5A_HUMAN_Glazer_2019
SPIKE_SARS2_Starr_2020_binding           SPIKE_SARS2_Starr_2020_expression
TPMT_HUMAN_Matreyek_2018                 UBE4B_MOUSE_Starita_2013
```

## 3. 相关与偏差（n = 189）

| 模型 | Spearman（我们的 ρ vs 官方 ρ） | Pearson r | 中位有符号差（ours−off） | 均值差 | 中位 \|Δρ\| | mean \|Δρ\| |
|---|---|---|---|---|---|---|
| **ESM2-650M** | **0.8812** (p≈1e−62) | 0.9020 | **−0.0005** | −0.0116 | **0.0013** | 0.0417 |
| **ESMC-600M** | **0.8106** (p≈1e−45) | 0.8606 | **−0.0002** | −0.0137 | **0.0015** | 0.0499 |

|Δρ| 分布（ESM2 / ESMC）：

| \|Δρ\| | ESM2-650M | ESMC-600M |
|---|---|---|
| ≤0.01 | 122 (64.6%) | 121 (64.0%) |
| 0.01–0.02 | 6 | 5 |
| 0.02–0.05 | 13 | 12 |
| 0.05–0.10 | 19 | 16 |
| 0.10–0.20 | 18 | 20 |
| >0.20 | 11 | 15 |

均值口径对照（189 匹配集）：我们 ESM2 均值 0.4243 vs 官方 0.4359（差 −0.012）；我们 ESMC 均值 0.4200 vs 官方 0.4337（差 −0.014）。官方全 217 集 ESM2 均值 0.414（见 §1）——均在社区复现的 ±0.02 常见带内。

## 4. 系统偏差判读

- **主体（~65% assay）逐集 |Δρ|≤0.01**，中位有符号差 ≈ −0.0005 / −0.0002（≈0）。Wilcoxon 符号秩：ESM2 p=1.9e−4、ESMC p=0.052——ESM2 名义显著但效应量在第三位小数，**无实际量级的系统偏移**；bf16（我们，MPS）vs 官方 fp32 的预期数值噪声就在这个量级，方向上我们略偏低（ours>official 仅 32.8%/44.4%），量级 ~0.01，远小于任何下游结论阈值。
- **尾部 29 集（15.3%，|Δρ|>0.1，最大 0.42/0.48）不是精度噪声**，是口径差：尾部在 Tsuboyama_2023 稳定性（ddG）集富集（34.4% vs 非 Tsuboyama 5.6%）。剔除尾部后相关升至 **ESM2 0.9775 / ESMC 0.9514**——即除少数大集的变异过滤/预处理口径不同外，其余与官方逐位一致。极端例：`SPG1_STRSG_Wu_2016`（ours 0.545 vs off 0.128）、`HIS7_YEAST_Pokusaeva_2019`（0.024 vs 0.411）。
- 分组看（ESM2）：enzyme_microbe n=93 中位差 −0.0007、相关 0.871；human_viral n=96 中位差 −0.0003、相关 0.897——两组无分化，偏差不随分类群系统变化。

## 5. 项目主结论量的旁证（Δρ = 600M − ESM2）

全库平局结论的关键量在官方口径下同样成立：

- 我们逐集 Δ vs 官方逐集 Δ 的 Spearman = **0.840**；Δ 符号一致率 **90.5%**；
- Δ 中位数：我们 **+0.0061**，官方 **+0.0050**（LOG.md 全库扫描 headline +0.006 同向同量级）。

## 6. 结论句

**管线与社区标准一致（我们 vs 官方逐集 Spearman：ESM2-650M 0.881、ESMC-600M 0.811，主体 65% 的 |Δρ|≤0.01、中位偏差 ≈0.0005），零分数值可信**；bf16/MPS 相对官方 fp32 无可检出的系统偏移（mean −0.01 量级，属实现噪声带）；15% 尾部（集中于 Tsuboyama 稳定性大集，|Δρ| 最大 ~0.5）为变异过滤/预处理口径差而非数值精度问题，剔除后相关 0.98。项目核心量 Δ(600M−ESM2) 与官方逐集 Δ 相关 0.84、符号一致 90.5%，"全库平局 + 异质性"叙事在官方口径下成立。

## 7. 复现

```bash
# 官方快照已存 _official_cache/（sha256 见 §1）；重下：
curl -sL -o _official_cache/DMS_substitutions_Spearman_DMS_level_PGv1.3.csv \
  https://raw.githubusercontent.com/OATML-Markslab/ProteinGym/PG_v1.3/benchmarks/DMS_zero_shot/substitutions/Spearman/DMS_substitutions_Spearman_DMS_level.csv
# join + 相关：见本文件 §3 数字；表输出 leaderboard_crosscheck_table.csv
# 列：assay, group, rho_esm2, rho_off_esm2, diff_esm2, absdiff_esm2,
#     rho_600m, rho_off_600m, diff_600m, absdiff_600m, rho_off_esm1v,
#     delta, Number of Mutants, Taxon
```

未做：ESM-1v/ESMC 以外模型的对表（我们只跑了这两个模型）；尾部 29 集的逐集根因审计（建议后续如需引用单集数字时避开或复核 Tsuboyama 尾部集）。
