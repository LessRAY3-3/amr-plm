# era-matched 家族分层外推：把「救援=基因新颖性」升级为受控证据（B2）

> **canonical 状态（2026-11-02）**：（lane C 同机锚点）本目录 = win4070（canonical 机）用同一冻结输入复跑的**同机锚点**，供 B4b/C4 的 same-box 复现闸使用；m4 本地已发表读数原样保留在 `results/era_matched/`，两者逐格差异见 `results/rf_canonical_v20261102/`（`RECONCILE_REPORT.md`、`diff_*.csv`、`reconcile_summary.json`）。数值与容差、判据定义均未动。

**性质**：受控实验（新切分 + 既有对照臂引用），非预注册检验；post-hoc 解剖（`results/rescue_decomposition/`）的遗留②在此正面处理。**不改任何既有数字**：`data/processed/splits/` 四折、`results/embed_baseline/`、`results/ft_paired_delta/` 均只读；新切分写入 `data/processed/splits_era_matched/`（32 号脚本、15 号冻结契约），评测产物全部落本目录。协议与 G2 完全一致（21 号脚本逐格复用：seeds 42/43/44、presence DictVectorizer、冻结 ESMC-600M 基因组嵌入、grouped paired bootstrap B=10,000）。

## 0. 输入与 headline 自洽（fail-closed，先查后算）

| 检查项 | 期望（既有 headline） | 实测 | 判定 |
|---|---|---|---|
| family_ok_rows | 24 | 24 | PASS |
| family_flips | 10 | 10 | PASS |
| pip_tazo_rows | 1 | 1 | PASS |
| pip_tazo_presence | 0.145 | 0.145 | PASS |
| pip_tazo_embedding | 0.959 | 0.959 | PASS |
| time_ok_rows | 39 | 39 | PASS |
| time_flips | 6 | 6 | PASS |
| g4_time_superior | 0 | 0 | PASS |
| g4_time_equiv | 6 | 6 | PASS |
| g4_time_inferior | 1 | 1 | PASS |

## 1. 实验矩阵：两个轴独立操纵

| 臂 | 家族新颖性 | 时间/分布漂移 | 切分 | 来源 |
|---|---|---|---|---|
| A. family（既有） | 有（CTX-M 全 OOV） | 未控制（train 1996–2022+缺失年 vs test 2003–2017，year-TVD 0.45） | `splits/family.npz` | 引用 `paired_delta_vs_presence_family.csv`（24 OK / 10 翻转） |
| A'. **family_era_matched**（新） | 有（CTX-M 全 OOV） | **已匹配**：窗口 2003–2017、train 逐年 cap=5×n_test、year-TVD → 0.09 | `splits_era_matched/family_era_matched.npz` | 本实验 |
| B. time（既有） | 无（OOV 全部属已知家族，novel-family 质量 0.9%） | 有（≤2017 vs 2018–2023） | `splits/time.npz` | 引用 `paired_delta_vs_presence_time.csv`（39 OK / 6 翻转）+ G4 TOST 0/6/1 |
| C. **family_era_double_new**（新） | 有（CTX-M 基因全 OOV） | 有（train ≤2017 vs test 2018–2021，严格外推） | `splits_era_matched/family_era_double_new.npz` | 本实验（test 全为共携带体，对照被稀释，见 §5） |

![matrix](fig_era_matched_matrix.png) — `fig_era_matched_matrix.png`（dpi=200）。面板 A：四臂 year-marginal TVD；面板 B：两个新臂逐格 logreg Δ±CI；面板 C：era-matched 新臂 vs time 既有臂的翻转对照。

核心识别策略：A' 与 B 构成受控对照——A' 把时间轴压掉（test 年份完全落入 train 支撑、边际差 TVD 0.09）只留家族轴；B 只有时间轴没有家族轴（time 折全部 OOV 属已知家族）。若救援由家族新颖性驱动：A' 应显著翻转、B 应不翻转；若由分布漂移驱动：两者应同向。

## 2. 新切分构造与 era 匹配质量

- `family_era_matched`：train = pure TEM/SHV ∩ 年份∈[2003, 2017] 且逐年 cap ⌈5×n_test(year)⌉（3852 → 1635 基因组，genome_id 字典序确定性选取）；test = pure CTX-M 同窗口 （421 → 417；剔除 4 个缺失年基因组）。共携带体照旧剔除（与冻结 family 折同口径）。构造后 train/test 年份支撑互为子集——**无任何方向的时间外推**。
- `family_era_double_new`：train = pure TEM/SHV ∩ year≤2017（3570 基因组，最晚 2017）；test = 携带 CTX-M ∩ year≥2018（187 基因组，最早 2018）。pure CTX-M 的 2018+ 基因组数 = 0，故 test 侧全部为共携带体（pure=0），家族对照被稀释——该臂只作方向性佐证。

| arm | train 年份 | test 年份 | year TVD | test 质量落入 train 支撑 | 缺失年 (tr/te) |
|---|---|---|---|---|---|
| family | 1996–2022 | 2003–2017 | 0.448 | 1.000 | 140/4 |
| family_era_matched | 2003–2017 | 2003–2017 | 0.089 | 1.000 | 0/0 |
| time | 1970–2017 | 2018–2022 | 1.000 | 0.000 | 0/0 |
| family_era_double_new | 1996–2017 | 2018–2021 | 1.000 | 0.000 | 0/0 |

四件套契约（npz+csv+json+sha256 sidecar，schema_version 2、arrays_sha256、labels_sha256 与 15 号脚本一致；16.verified_split 已验收）；重跑冻结逐位一致（freeze 比对先于写入）。

novel-family 结构（fail-closed census，16 号 feature_records 词表）：
- era-matched：test 携带 novel-family OOV 比例 = 1.000（novel keys: bla_protein:blaCTX-M-15, bla_protein:blaCTX-M-27, bla_protein:blaCTX-M-14, bla_protein:blaCTX-M-1…），train 词表 239 键 / 26 家族；
- double-new：test 携带 novel-family OOV 比例 = 1.000（共携带体除 CTX-M 外还引入 OXA/OTHER 等 OOV 家族）。

## 3. 核心读数

### 3.1 臂级汇总（cell×model 行；翻转 = ΔCI_lo>0）

| arm | model | OK 行 | 翻转(ΔCI_lo>0) | Δ 中位 | presence 中位 | Δ 范围 |
|---|---|---|---|---|---|---|
| family_stored | logreg | 8 | 3 | -0.077 | 0.420 | -0.364..+0.814 |
| family_stored | rf | 8 | 4 | +0.131 | 0.486 | -0.242..+0.370 |
| family_stored | xgb | 8 | 3 | +0.005 | 0.497 | -0.158..+0.487 |
| time_stored | logreg | 13 | 1 | -0.007 | 0.983 | -0.801..+0.141 |
| time_stored | rf | 13 | 3 | +0.004 | 0.934 | -0.100..+0.250 |
| time_stored | xgb | 13 | 2 | +0.005 | 0.954 | -0.042..+0.551 |
| family_era_matched | logreg | 7 | 2 | -0.135 | 0.444 | -0.373..+0.544 |
| family_era_matched | rf | 7 | 2 | -0.012 | 0.509 | -0.555..+0.483 |
| family_era_matched | xgb | 7 | 3 | +0.155 | 0.537 | -0.195..+0.479 |
| family_era_double_new | logreg | 9 | 3 | +0.000 | 0.353 | -0.262..+0.669 |
| family_era_double_new | rf | 9 | 2 | -0.024 | 0.513 | -0.430..+0.296 |
| family_era_double_new | xgb | 9 | 4 | +0.084 | 0.167 | -0.555..+0.905 |

（family/time 两臂为**引用**既有 CSV 的 status-OK 行，未重训；三模型行数=格数×3。）

### 3.2 A'：family_era_matched 逐格（logreg 主读数）

| species | drug | n_test | R/S | presence | embedding | Δ | ΔCI | 判定 |
|---|---|---|---|---|---|---|---|---|
| Escherichia coli | ampicillin | 250 | 249/1 | 0.410 | 0.129 | -0.281 | [-0.357, -0.207] | no_rescue (小样本, 不计聚合) |
| Escherichia coli | aztreonam | 47 | 25/22 | 0.499 | 0.364 | -0.135 | [-0.345, +0.103] | no_rescue |
| Escherichia coli | cefotaxime | 304 | 298/6 | 0.792 | 0.419 | -0.373 | [-0.787, +0.057] | no_rescue |
| Escherichia coli | cefpodoxime | 2 | 2/0 | — | — | — | — | UNAVAILABLE_CLASS_COUNTS |
| Escherichia coli | ceftazidime | 272 | 166/106 | 0.594 | 0.351 | -0.243 | [-0.329, -0.152] | no_rescue |
| Escherichia coli | ceftazidime/avibactam | 5 | 0/5 | — | — | — | — | UNAVAILABLE_CLASS_COUNTS |
| Escherichia coli | ceftriaxone | 83 | 80/3 | 0.444 | 0.529 | +0.085 | [-0.506, +0.473] | no_rescue |
| Escherichia coli | ertapenem | 75 | 2/73 | 0.356 | 0.753 | +0.397 | [+0.199, +0.570] | rescued_flip |
| Escherichia coli | imipenem | 52 | 2/50 | — | — | — | — | UNAVAILABLE_CLASS_COUNTS |
| Escherichia coli | meropenem | 293 | 1/292 | — | — | — | — | UNAVAILABLE_CLASS_COUNTS |
| Escherichia coli | piperacillin/tazobactam | 302 | 2/300 | 0.087 | 0.631 | +0.544 | [+0.169, +0.903] | rescued_flip |
| Klebsiella pneumoniae | ampicillin | 0 | 0/0 | — | — | — | — | UNAVAILABLE_CLASS_COUNTS |
| Klebsiella pneumoniae | aztreonam | 0 | 0/0 | — | — | — | — | UNAVAILABLE_CLASS_COUNTS |
| Klebsiella pneumoniae | cefotaxime | 0 | 0/0 | — | — | — | — | UNAVAILABLE_CLASS_COUNTS |
| Klebsiella pneumoniae | cefpodoxime | 0 | 0/0 | — | — | — | — | UNAVAILABLE_CLASS_COUNTS |
| Klebsiella pneumoniae | ceftazidime | 0 | 0/0 | — | — | — | — | UNAVAILABLE_CLASS_COUNTS |
| Klebsiella pneumoniae | ceftazidime/avibactam | 0 | 0/0 | — | — | — | — | UNAVAILABLE_CLASS_COUNTS |
| Klebsiella pneumoniae | ceftriaxone | 0 | 0/0 | — | — | — | — | UNAVAILABLE_CLASS_COUNTS |
| Klebsiella pneumoniae | ertapenem | 0 | 0/0 | — | — | — | — | UNAVAILABLE_CLASS_COUNTS |
| Klebsiella pneumoniae | imipenem | 0 | 0/0 | — | — | — | — | UNAVAILABLE_CLASS_COUNTS |
| Klebsiella pneumoniae | meropenem | 0 | 0/0 | — | — | — | — | UNAVAILABLE_CLASS_COUNTS |
| Klebsiella pneumoniae | piperacillin/tazobactam | 0 | 0/0 | — | — | — | — | UNAVAILABLE_CLASS_COUNTS |

rf/xgb 参考：翻转格 logreg 2/7、rf 2/7、xgb 3/7。

### 3.3 C：family_era_double_new 逐格（logreg；status 照实标注）

| species | drug | n_test | R/S | presence | embedding | Δ | ΔCI | 判定 |
|---|---|---|---|---|---|---|---|---|
| Escherichia coli | ampicillin | 43 | 42/1 | 0.286 | 0.024 | -0.262 | [-0.405, -0.143] | no_rescue (小样本, 不计聚合) |
| Escherichia coli | aztreonam | 3 | 3/0 | — | — | — | — | SINGLE_CLASS_TEST |
| Escherichia coli | cefotaxime | 1 | 0/1 | — | — | — | — | SINGLE_CLASS_TEST |
| Escherichia coli | cefpodoxime | 0 | 0/0 | — | — | — | — | UNAVAILABLE_CLASS_COUNTS |
| Escherichia coli | ceftazidime | 1 | 0/1 | — | — | — | — | SINGLE_CLASS_TEST |
| Escherichia coli | ceftazidime/avibactam | 0 | 0/0 | — | — | — | — | UNAVAILABLE_CLASS_COUNTS |
| Escherichia coli | ceftriaxone | 4 | 3/1 | 0.333 | 0.333 | +0.000 | [-1.000, +1.000] | no_rescue (小样本, 不计聚合) |
| Escherichia coli | ertapenem | 3 | 0/3 | — | — | — | — | SINGLE_CLASS_TEST |
| Escherichia coli | imipenem | 40 | 39/1 | — | — | — | — | UNAVAILABLE_CLASS_COUNTS |
| Escherichia coli | meropenem | 4 | 0/4 | — | — | — | — | SINGLE_CLASS_TEST |
| Escherichia coli | piperacillin/tazobactam | 0 | 0/0 | — | — | — | — | UNAVAILABLE_CLASS_COUNTS |
| Klebsiella pneumoniae | ampicillin | 131 | 131/0 | — | — | — | — | SINGLE_CLASS_TEST |
| Klebsiella pneumoniae | aztreonam | 76 | 75/1 | 0.353 | 0.720 | +0.367 | [+0.216, +0.507] | rescued_flip (小样本, 不计聚合) |
| Klebsiella pneumoniae | cefotaxime | 13 | 13/0 | — | — | — | — | SINGLE_CLASS_TEST |
| Klebsiella pneumoniae | cefpodoxime | 0 | 0/0 | — | — | — | — | UNAVAILABLE_CLASS_COUNTS |
| Klebsiella pneumoniae | ceftazidime | 78 | 77/1 | 0.045 | 0.299 | +0.253 | [+0.158, +0.349] | rescued_flip (小样本, 不计聚合) |
| Klebsiella pneumoniae | ceftazidime/avibactam | 13 | 12/1 | — | — | — | — | UNAVAILABLE_CLASS_COUNTS |
| Klebsiella pneumoniae | ceftriaxone | 87 | 86/1 | 0.064 | 0.733 | +0.669 | [+0.560, +0.767] | rescued_flip (小样本, 不计聚合) |
| Klebsiella pneumoniae | ertapenem | 85 | 12/73 | 0.797 | 0.881 | +0.083 | [-0.114, +0.238] | no_rescue |
| Klebsiella pneumoniae | imipenem | 70 | 57/13 | 0.607 | 0.572 | -0.035 | [-0.253, +0.188] | no_rescue |
| Klebsiella pneumoniae | meropenem | 85 | 12/73 | 0.916 | 0.675 | -0.241 | [-0.481, -0.022] | no_rescue |
| Klebsiella pneumoniae | piperacillin/tazobactam | 75 | 35/40 | 0.593 | 0.553 | -0.039 | [-0.232, +0.153] | no_rescue |

### 3.4 B：time 臂（引用，未重训）

logreg 1/13 行翻转（rf 3/13、xgb 2/13；合计 6/39），全部为 presence 已饱和（logreg 中位 0.983）格上的小幅增益；G4 time TOST 0 superior / 6 equiv / 1 inferior（fail-closed 检查见 §0）。这与 time_mechanism 的结论一致：该臂没有家族级新颖性结构可救。

## 4. 受控对照结论

**主判读（era 匹配条件下的家族新颖性）**：在时间轴被压掉（窗口交集 + 逐年 cap，year-TVD 0.09、test 年份 100% 落入 train 支撑）后，family_era_matched 的 logreg 翻转 = 2/7 OK 格——**ertapenem**（presence 0.356 → embedding 0.753，Δ+0.397，CI [+0.199, +0.570]，2R/73S）；**piperacillin/tazobactam**（presence 0.087 → embedding 0.631，Δ+0.544，CI [+0.169, +0.903]，2R/300S）；且与原 family 折塌方-救援的格型一致（原折 ertapenem +0.483、pip-tazo +0.814，幅度收窄但方向与显著性保留）。平衡最好的 aztreonam 格与 presence 仍强的 cephalosporin 格照旧 no_rescue——同一格局。**救援不需要时间漂移作为前提，家族级新颖性本身即可触发**；
**era 臂不救援（对照成立）**：time 折（家族全见过、只有时间外推）三模型合计 6/39 小幅翻转 + G4 TOST 0 superior，与 A' 的塌方-救援格局形成两相对照——**受控证据支持「救援=基因新颖性」而非「救援=分布漂移」**；
**双新臂（方向性，不参与主判读）**：family_era_double_new logreg 翻转 = 3/9 OK 格，但**全部落在 min(R,S)=1 的退化格**（aztreonam 75R/1S；ceftazidime 77R/1S；ceftriaxone 86R/1S，均过不了 reportable 规则）；4 个 reportable 格（min(R,S)≥2）**0 翻转**。合理解释：test 全为共携带体，presence 仍见过 TEM/SHV/OXA 列、没有 era-matched 折那种塌方空间，于是没有可兑现的救援——与「家族新颖性提供塌方空间」的机制自洽，但因对照被稀释，只作方向性佐证。

机制注记：A' 的 presence 侧在 cephalosporin 格仍强（词表内 TEM/SHV 及共携带标记信号），塌方兑现程度由 presence 强度调制——与 rescue_decomposition §1.3 的「家族新颖性提供空间、presence 强度调制兑现」一致；本实验新增的识别力在于把时间轴从该调制关系中剥离。

## 5. 限制与遗留

1. **单一 held-out 家族**：两个新臂的家族轴都只有 TEM/SHV→CTX-M 一个方向（pure CTX-M 是唯一同时够大又够纯的 holdout 家族；SFO/OXA/SHV 等候选或纯度不够、或 species 混杂、或 2018+ 质量不足）。家族新颖性的普适性仍待第二个家族复现；
2. **era 匹配是近似不是精确**：cap=5 后 year-TVD 仍有 0.09（2015 大年两侧占比 55% vs 47% 量级）；更强匹配（cap≤2）会把 train 压到 ~844 基因组、改变数据量制度，故未作为主冻结；
3. **double-new 臂的稀释**：test 187 个 CTX-M 携带体 100% 共携带（0 pure），presence 不再全盲，该臂只可作方向性佐证；单类/小样本网格已按 status 标注，未硬凑；
4. **train 侧个别格退化**：era-matched cap 后 Ec meropenem train R=0（原 family 折也只有 1R）、Ec ertapenem train 1R——cell status 照实标 UNAVAILABLE/脆弱，不解释为救援证据；
5. ampicillin、meropenem 等 252R/1S、1R/295S 型退化 test 格沿用 family_mechanism 警示，小样本行保留在 CSV 但不计聚合（reportable 规则）；
6. 非预注册：矩阵与判读规则在看数前已写死于本脚本与 32 号契约（翻转=ΔCI_lo>0、logreg 主读数、reportable 规则），但实验本身不是盲态预注册；多重比较未校正，rf 嵌入侧跨机器漂移风险照旧（rescue_decomposition 已知），聚合以可复现 logreg 为主。

## 6. 产物与复现

- 切分：`data/processed/splits_era_matched/`（npz+csv+json+sidecar；重建：`.venv/bin/python scripts/32_era_matched_splits.py`，幂等冻结）；
- 评测：`paired_delta_era_matched.csv`(+sidecar) / `era_matching_quality.csv`(+sidecar) / `novelty_census.json`(+sidecar) / `provenance.json`；重建：`.venv/bin/python experiments/era_matched_eval.py`（先 fail-closed headline 检查，任何既有产物漂移即 abort）；
- 本目录全部文件附 sha256 sidecar；provenance.json 含全部输入文件 sha256、协议参数与 headline 检查结果。

