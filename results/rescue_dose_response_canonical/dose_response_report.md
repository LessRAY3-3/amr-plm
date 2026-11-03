# B4-1 per-genome 剂量-反应（探索性，2026-11-02，win4070 canonical 机）

> **canonical 状态（2026-11-02）**：本目录 = win4070（canonical 机）复跑产物，rf/xgb 行为本机数值；被取代的 m4 本地代跑读数原样保留在 `results/rescue_dose_response/`。逐格差异与判据对账见 `results/rf_canonical_v20261102/`（`RECONCILIATION.md`、`diff_*.csv`、`reconcile_summary.json`）。本文件仅机器/状态标签按 canonical 改写，数值与判据定义未动。

> 性质：**探索性描述 + 回归系数照实报**；确认性判定见 `results/prereg_confirm/`（盲态预注册，计划先行）。本目录为 win4070 canonical 复跑产物（rf/xgb 即本机产出）；CSV 的 `canonical_status` 列沿用脚本硬编码标签，目录级 provenance 为准。不改任何既有数字。

## 0. fail-closed 输入自洽

| check | expected | actual | pass |
|---|---|---|---|
| family_ok_rows | 24 | 24 | PASS |
| family_flips | 10 | 10 | PASS |
| era_ok_rows | 7 | 7 | PASS |
| era_flips | 2 | 2 | PASS |
| shv_ok_rows | 9 | 9 | PASS |
| tem_ok_rows | 9 | 9 | PASS |
| pip_tazo_presence | 0.145 | 0.145 | PASS |
| pip_tazo_embedding | 0.959 | 0.959 | PASS |

per-genome 复现闸：logreg 33/33 PASS（硬门，tol 1e-06）；全部模型 97/99 PASS（m4 本地代跑期记为 cross-machine drift；本 canonical 跑的逐格复现结果见 `reproduction_gates.csv`）。

## 1. 口径

- **结局**：per-genome pairwise AUROC 贡献 `rescue_contrib`（嵌入 vs presence 的成对排序翻转，格内均值 = 该格 ΔAUROC）。
- **新颖度轴**：`mean_n_mut`（携带 bla 等位对家族 WT 的平均变异数，CTX-M-9/SHV-1/TEM-1）；`mean_seqdist`（对家族 WT 的平均 Hamming/长度）；`mean_oov_frac`（基因组特征键对格训练词表的 OOV 比例）。
- **半区分**：`sha256(genome_id)%2`，half0=探索、half1=确认（确认侧只在 B4-2 盲态跑）。
- **回归**：格内去均值 OLS 斜率 + 分层 bootstrap（格内重抽，B=10000）95% CI；Spearman 与五分位分箱为描述性。
- **形态**：`shape_verdict` 由分箱均值单调性 + Spearman 显著性归类（monotone / threshold / saturating / no_clear）。

## 2. 探索半（half0）拟合摘要

| arm | model | axis | n | cells | slope | CI | Spearman ρ | p | shape |
|---|---|---|---|---|---|---|---|---|---|
| family | logreg | mean_n_mut | 836 | 8 | -0.0056 | [-0.0064,-0.0048] | -0.260 | 2.28e-14 | inconclusive |
| family | logreg | mean_seqdist | 836 | 8 | -1.6301 | [-1.8608,-1.3979] | -0.260 | 2.28e-14 | inconclusive |
| family | logreg | mean_oov_frac | 853 | 8 | -0.1056 | [-0.1901,-0.0236] | -0.179 | 1.34e-07 | inconclusive |
| family | rf | mean_n_mut | 836 | 8 | +0.0042 | [+0.0033,+0.0052] | +0.101 | 0.0035 | inconclusive |
| family | rf | mean_seqdist | 836 | 8 | +1.2257 | [+0.9463,+1.5028] | +0.101 | 0.0035 | inconclusive |
| family | rf | mean_oov_frac | 853 | 8 | -0.1757 | [-0.3233,-0.0274] | -0.086 | 0.0121 | inconclusive |
| family | xgb | mean_n_mut | 836 | 8 | +0.0021 | [+0.0014,+0.0028] | +0.138 | 6.42e-05 | inconclusive |
| family | xgb | mean_seqdist | 836 | 8 | +0.6061 | [+0.4011,+0.8117] | +0.138 | 6.42e-05 | inconclusive |
| family | xgb | mean_oov_frac | 853 | 8 | -0.0126 | [-0.0820,+0.0568] | +0.016 | 0.645 | no_clear_dose_response |
| family_era_matched | logreg | mean_n_mut | 675 | 7 | -0.0049 | [-0.0059,-0.0040] | -0.302 | 1.05e-15 | inconclusive |
| family_era_matched | logreg | mean_seqdist | 675 | 7 | -1.4354 | [-1.7168,-1.1499] | -0.302 | 1.05e-15 | inconclusive |
| family_era_matched | logreg | mean_oov_frac | 689 | 7 | -0.5246 | [-0.6321,-0.4210] | -0.378 | 8.68e-25 | monotone_decreasing |
| family_era_matched | rf | mean_n_mut | 675 | 7 | -0.0055 | [-0.0064,-0.0047] | -0.363 | 1.8e-22 | inconclusive |
| family_era_matched | rf | mean_seqdist | 675 | 7 | -1.6139 | [-1.8597,-1.3626] | -0.363 | 1.8e-22 | inconclusive |
| family_era_matched | rf | mean_oov_frac | 689 | 7 | -0.0869 | [-0.1851,+0.0090] | -0.165 | 1.39e-05 | inconclusive |
| family_era_matched | xgb | mean_n_mut | 675 | 7 | -0.0021 | [-0.0030,-0.0012] | -0.103 | 0.00729 | inconclusive |
| family_era_matched | xgb | mean_seqdist | 675 | 7 | -0.6106 | [-0.8617,-0.3514] | -0.103 | 0.00729 | inconclusive |
| family_era_matched | xgb | mean_oov_frac | 689 | 7 | -0.0715 | [-0.1787,+0.0337] | -0.073 | 0.0571 | no_clear_dose_response |
| family_era_matched_shv | logreg | mean_n_mut | 1026 | 9 | -0.0560 | [-0.0730,-0.0400] | -0.272 | 7.56e-19 | inconclusive |
| family_era_matched_shv | logreg | mean_seqdist | 1000 | 9 | -15.2938 | [-20.1385,-10.5538] | -0.289 | 1.12e-20 | inconclusive |
| family_era_matched_shv | logreg | mean_oov_frac | 1094 | 9 | +0.0369 | [-0.0451,+0.1205] | +0.069 | 0.0225 | inconclusive |
| family_era_matched_shv | rf | mean_n_mut | 1026 | 9 | -0.0342 | [-0.0512,-0.0179] | -0.187 | 1.62e-09 | inconclusive |
| family_era_matched_shv | rf | mean_seqdist | 1000 | 9 | -9.0570 | [-13.9554,-4.3468] | -0.194 | 6.79e-10 | inconclusive |
| family_era_matched_shv | rf | mean_oov_frac | 1094 | 9 | +0.0576 | [-0.0357,+0.1509] | +0.034 | 0.262 | no_clear_dose_response |
| family_era_matched_shv | xgb | mean_n_mut | 1026 | 9 | +0.0103 | [+0.0034,+0.0172] | -0.023 | 0.468 | no_clear_dose_response |
| family_era_matched_shv | xgb | mean_seqdist | 1000 | 9 | +2.9448 | [+1.0268,+4.9179] | -0.022 | 0.492 | no_clear_dose_response |
| family_era_matched_shv | xgb | mean_oov_frac | 1094 | 9 | +0.0261 | [-0.0100,+0.0611] | +0.171 | 1.26e-08 | inconclusive |
| family_era_matched_tem | logreg | mean_n_mut | 4895 | 7 | +0.1643 | [+0.1010,+0.2389] | +0.004 | 0.768 | no_clear_dose_response |
| family_era_matched_tem | logreg | mean_seqdist | 4895 | 7 | +46.9944 | [+28.8864,+68.3209] | +0.004 | 0.768 | no_clear_dose_response |
| family_era_matched_tem | logreg | mean_oov_frac | 4990 | 7 | -0.4254 | [-0.4502,-0.4007] | -0.347 | 9.35e-141 | inconclusive |
| family_era_matched_tem | rf | mean_n_mut | 4895 | 7 | +0.0386 | [-0.0301,+0.1198] | +0.052 | 0.000262 | inconclusive |
| family_era_matched_tem | rf | mean_seqdist | 4895 | 7 | +11.0380 | [-8.6108,+34.2626] | +0.052 | 0.000262 | inconclusive |
| family_era_matched_tem | rf | mean_oov_frac | 4990 | 7 | +0.1100 | [+0.0863,+0.1337] | +0.040 | 0.00444 | inconclusive |
| family_era_matched_tem | xgb | mean_n_mut | 4895 | 7 | -0.0061 | [-0.0401,+0.0283] | +0.003 | 0.831 | no_clear_dose_response |
| family_era_matched_tem | xgb | mean_seqdist | 4895 | 7 | -1.7404 | [-11.4829,+8.1011] | +0.003 | 0.831 | no_clear_dose_response |
| family_era_matched_tem | xgb | mean_oov_frac | 4990 | 7 | -0.0384 | [-0.0576,-0.0198] | -0.030 | 0.0312 | inconclusive |

## 3. 全量（含确认半，敏感性；确认判定不依赖本表）

| arm | model | axis | n | slope | CI | Spearman ρ | shape |
|---|---|---|---|---|---|---|---|
| family | logreg | mean_n_mut | 1588 | -0.0059 | [-0.0065,-0.0053] | -0.255 | inconclusive |
| family | logreg | mean_seqdist | 1588 | -1.7060 | [-1.8832,-1.5316] | -0.255 | inconclusive |
| family | logreg | mean_oov_frac | 1638 | -0.1308 | [-0.2002,-0.0643] | -0.185 | inconclusive |
| family | rf | mean_n_mut | 1588 | +0.0044 | [+0.0037,+0.0050] | +0.192 | inconclusive |
| family | rf | mean_seqdist | 1588 | +1.2749 | [+1.0795,+1.4671] | +0.192 | inconclusive |
| family | rf | mean_oov_frac | 1638 | -0.2022 | [-0.3229,-0.0822] | -0.073 | inconclusive |
| family | xgb | mean_n_mut | 1588 | +0.0019 | [+0.0014,+0.0024] | +0.133 | inconclusive |
| family | xgb | mean_seqdist | 1588 | +0.5435 | [+0.3998,+0.6867] | +0.133 | inconclusive |
| family | xgb | mean_oov_frac | 1638 | -0.0217 | [-0.0798,+0.0371] | +0.009 | no_clear_dose_response |
| family_era_matched | logreg | mean_n_mut | 1293 | -0.0053 | [-0.0060,-0.0045] | -0.292 | inconclusive |
| family_era_matched | logreg | mean_seqdist | 1293 | -1.5316 | [-1.7435,-1.3179] | -0.292 | inconclusive |
| family_era_matched | logreg | mean_oov_frac | 1333 | -0.5544 | [-0.6443,-0.4663] | -0.353 | monotone_decreasing |
| family_era_matched | rf | mean_n_mut | 1293 | -0.0054 | [-0.0061,-0.0048] | -0.293 | inconclusive |
| family_era_matched | rf | mean_seqdist | 1293 | -1.5744 | [-1.7669,-1.3825] | -0.293 | inconclusive |
| family_era_matched | rf | mean_oov_frac | 1333 | -0.1109 | [-0.1943,-0.0300] | -0.170 | inconclusive |
| family_era_matched | xgb | mean_n_mut | 1293 | -0.0019 | [-0.0025,-0.0012] | -0.083 | inconclusive |
| family_era_matched | xgb | mean_seqdist | 1293 | -0.5489 | [-0.7391,-0.3572] | -0.083 | inconclusive |
| family_era_matched | xgb | mean_oov_frac | 1333 | -0.0525 | [-0.1438,+0.0383] | -0.051 | no_clear_dose_response |
| family_era_matched_shv | logreg | mean_n_mut | 2014 | -0.0563 | [-0.0684,-0.0448] | -0.253 | inconclusive |
| family_era_matched_shv | logreg | mean_seqdist | 1958 | -15.3567 | [-18.7859,-11.9441] | -0.275 | inconclusive |
| family_era_matched_shv | logreg | mean_oov_frac | 2146 | +0.0662 | [+0.0088,+0.1237] | +0.056 | inconclusive |
| family_era_matched_shv | rf | mean_n_mut | 2014 | -0.0275 | [-0.0396,-0.0159] | -0.127 | inconclusive |
| family_era_matched_shv | rf | mean_seqdist | 1958 | -7.1925 | [-10.6063,-3.7931] | -0.139 | inconclusive |
| family_era_matched_shv | rf | mean_oov_frac | 2146 | +0.1204 | [+0.0540,+0.1855] | +0.043 | inconclusive |
| family_era_matched_shv | xgb | mean_n_mut | 2014 | +0.0074 | [+0.0027,+0.0121] | -0.039 | no_clear_dose_response |
| family_era_matched_shv | xgb | mean_seqdist | 1958 | +2.1252 | [+0.8153,+3.4249] | -0.039 | no_clear_dose_response |
| family_era_matched_shv | xgb | mean_oov_frac | 2146 | +0.0226 | [-0.0034,+0.0487] | +0.048 | inconclusive |
| family_era_matched_tem | logreg | mean_n_mut | 10015 | +0.1628 | [+0.1273,+0.2017] | +0.052 | inconclusive |
| family_era_matched_tem | logreg | mean_seqdist | 10015 | +46.5510 | [+36.4146,+57.6749] | +0.052 | inconclusive |
| family_era_matched_tem | logreg | mean_oov_frac | 10173 | -0.4242 | [-0.4411,-0.4072] | -0.356 | inconclusive |
| family_era_matched_tem | rf | mean_n_mut | 10015 | +0.0561 | [+0.0147,+0.0991] | +0.114 | inconclusive |
| family_era_matched_tem | rf | mean_seqdist | 10015 | +16.0505 | [+4.2108,+28.3397] | +0.114 | inconclusive |
| family_era_matched_tem | rf | mean_oov_frac | 10173 | +0.1223 | [+0.1058,+0.1388] | +0.059 | inconclusive |
| family_era_matched_tem | xgb | mean_n_mut | 10015 | +0.0140 | [-0.0075,+0.0354] | +0.051 | inconclusive |
| family_era_matched_tem | xgb | mean_seqdist | 10015 | +4.0047 | [-2.1543,+10.1150] | +0.051 | inconclusive |
| family_era_matched_tem | xgb | mean_oov_frac | 10173 | -0.0390 | [-0.0517,-0.0260] | -0.037 | inconclusive |

## 4. 主读数（logreg × mean_n_mut × half0）

- **family**：β=-0.0056 [-0.0064,-0.0048]，ρ=-0.260（p=2.28e-14），形态=inconclusive——斜率 CI 全负（n=836，8 格）
- **family_era_matched**：β=-0.0049 [-0.0059,-0.0040]，ρ=-0.302（p=1.05e-15），形态=inconclusive——斜率 CI 全负（n=675，7 格）
- **family_era_matched_shv**：β=-0.0560 [-0.0730,-0.0400]，ρ=-0.272（p=7.56e-19），形态=inconclusive——斜率 CI 全负（n=1026，9 格）
- **family_era_matched_tem**：β=+0.1643 [+0.1010,+0.2389]，ρ=+0.004（p=0.768），形态=no_clear_dose_response——斜率 CI 全正（n=4895，7 格）

## 5. 限制

1. 格内基因组共享 train/test 结构，per-genome 观测非独立——推断用格内去均值 + 格内分层 bootstrap，不作独立样本 t 检验；
2. `mean_seqdist` 与 `mean_n_mut` 在同一家族内近似共线（Spearman≈1），两轴同向不构成独立证据；
3. family 折（era-unmatched）与三个 era-matched 臂的 era 结构不同，跨臂比较只作方向参照；
4. 本目录 = win4070 canonical 复跑，rf/xgb 不再是本地代跑值；聚合与判定仍以 logreg 为主读数（口径不变）；
5. 本表为探索性——确认性判定只认 `results/prereg_confirm/` 的冻结计划 + 确认半结果。

产物 sha256 sidecar 与 provenance 见本目录；未做 git commit。
