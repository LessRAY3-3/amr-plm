# B4a 历史回溯预警模拟：「当年有嵌入能不能提前预警 CTX-M？」

> **canonical 状态（2026-11-02）**：本目录 = win4070（canonical 机）复跑产物，rf/xgb 行为本机数值；被取代的 m4 本地代跑读数原样保留在 `results/early_warning/`。逐格差异与判据对账见 `results/rf_canonical_v20261102/`（`RECONCILIATION.md`、`diff_*.csv`、`reconcile_summary.json`）。本文件仅机器/状态标签按 canonical 改写，数值与判据定义未动。

**性质**：论文图 1 级叙事实验（受控回溯，非预注册检验）。新切分 `data/processed/splits_early_warning/`（33 号脚本、15 号冻结契约），train 信息集冻结在 ≤2009（pure TEM/SHV，绝不含 CTX-M 或 2010+ 样本），test = 2010–2017 CTX-M 流行化窗口的 pure CTX-M。评测协议与 G2/B2 完全一致（21 号 cell_rows：seeds 42/43/44、presence DictVectorizer、冻结 ESMC-600M 基因组嵌入、grouped paired bootstrap B=10,000）。对照锚 = 原 family 折 + era_matched 的 family_era_matched（只引用、不重训）。

**一句话结论**：在「只有 ≤2009 信息」的预警设定下（train 1223 个 pure TEM/SHV、test 392 个 pure CTX-M 2010–2017、year-TVD 1.0），logreg 嵌入对 presence 的显著翻转 = 2/6 OK 格，且**全部落在 min(R,S)=1 的退化格**（pip-tazo presence 0.415 → embedding 0.673，Δ+0.259 [+0.190, +0.328]；reportable 格 0/3 无翻转）——塌方格救援**方向保留但对事后明显折价**：pip-tazo Δ 链 family 折 +0.814 → era-matched +0.544 → 预警 +0.259；ertapenem 因 train 侧 0 个 R 样本不可评（UNAVAILABLE，pre-2010 的 TEM/SHV 池没有 ertapenem 耐药株）；cephalosporin 格 presence 仍强（0.76–0.87）且嵌入更差。

rf rows are CANONICAL (win4070 re-run 2026-11-02); the m4-local stand-in run is kept at results/early_warning/. Primary readings: logreg (main) and xgb.

## 0. 输入与 headline 自洽（fail-closed，先查后算）

| 检查项 | 期望（既有 headline） | 实测 | 判定 |
|---|---|---|---|
| family_ok_rows | 24 | 24 | PASS |
| family_flips | 10 | 10 | PASS |
| pip_tazo_rows | 1 | 1 | PASS |
| pip_tazo_presence | 0.145 | 0.145 | PASS |
| pip_tazo_embedding | 0.959 | 0.959 | PASS |
| era_logreg_ok_rows | 7 | 7 | PASS |
| era_logreg_flips | 2 | 2 | PASS |
| era_ertapenem_rows | 1 | 1 | PASS |
| era_ertapenem_delta | 0.397 | 0.397 | PASS |
| era_piperacillin/tazobactam_rows | 1 | 1 | PASS |
| era_piperacillin/tazobactam_delta | 0.544 | 0.544 | PASS |

## 1. 切分构造与年份结构

- `early_warning`：train = pure TEM/SHV ∩ collection_year≤2009（4888 标签行 / 1223 基因组，缺失年剔除）；test = pure CTX-M ∩ 2010–2017（1591 标签行 / 392 基因组，全为 Escherichia coli；纯度足够，不启用共携带稀释）。两侧年份支撑**按设计不相交**（时间缺口即实验本身），year-TVD = 1.0 照实记录；32 号逐年 era cap 在不相交支撑上不适用（契约已注明），默认启用完整pre-2010 信息集（`--train-cap` 0=不裁剪）。fail-closed 不变量：train 最晚年 ≤2009、test 年份 ∈[2010,2017]、train 侧无 CTX-M、基因组不重叠（freeze 前逐一断言）。

| arm | train 年份 | test 年份 | year TVD | test 质量落入 train 支撑 | 缺失年 (tr/te) | n_train 行 | n_test 行 |
|---|---|---|---|---|---|---|---|
| early_warning | 1996–2009 | 2010–2017 | 1.000 | 0.000 | 0/0 | 4888 | 1591 |
| family_era_matched | 2003–2017 | 2003–2017 | 0.089 | 1.000 | 0/0 | 6540 | 1685 |
| family | 1996–2022 | 2003–2017 | 0.448 | 1.000 | 140/4 | 16543 | 1701 |

novel-family 结构（16 号 feature_records 词表 census）：test 携带 novel-family OOV 比例 = 1.000（train 词表 225 键 / 27 家族；novel keys: bla_protein:blaCTX-M-15, bla_protein:blaCTX-M-27, bla_protein:blaCTX-M-14, bla_protein:blaCTX-M-55…）。

## 2. 核心读数

### 2.1 臂级汇总（cell×model 行；翻转 = ΔCI_lo>0）

| arm | model | OK 行 | 翻转(ΔCI_lo>0) | Δ 中位 | presence 中位 | Δ 范围 |
|---|---|---|---|---|---|---|
| early_warning | logreg | 6 | 2 | -0.274 | 0.612 | -0.429..+0.259 |
| early_warning | rf | 6 | 3 | +0.154 | 0.451 | -0.239..+0.473 |
| early_warning | xgb | 6 | 2 | -0.022 | 0.567 | -0.270..+0.417 |
| family_stored | logreg | 8 | 3 | -0.077 | 0.420 | -0.364..+0.814 |
| family_stored | rf | 8 | 4 | +0.131 | 0.486 | -0.242..+0.370 |
| family_stored | xgb | 8 | 3 | +0.005 | 0.497 | -0.158..+0.487 |
| family_era_matched_stored | logreg | 7 | 2 | -0.135 | 0.444 | -0.373..+0.544 |
| family_era_matched_stored | rf | 7 | 2 | -0.013 | 0.509 | -0.555..+0.483 |
| family_era_matched_stored | xgb | 7 | 3 | +0.155 | 0.537 | -0.195..+0.479 |

（family / family_era_matched 为**引用**既有 CSV 的 status-OK 行，未重训。）

### 2.2 预警折逐格（logreg 主读数）

| species | drug | n_test | R/S | presence | embedding | Δ | ΔCI | 判定 |
|---|---|---|---|---|---|---|---|---|
| Escherichia coli | ampicillin | 229 | 228/1 | 0.022 | 0.136 | +0.114 | [+0.079, +0.149] | 预警翻转 (小样本, 不计聚合) |
| Escherichia coli | aztreonam | 44 | 22/22 | 0.627 | 0.353 | -0.274 | [-0.430, -0.103] | no_rescue |
| Escherichia coli | cefotaxime | 279 | 274/5 | 0.868 | 0.439 | -0.429 | [-0.827, +0.102] | no_rescue |
| Escherichia coli | cefpodoxime | 2 | 2/0 | — | — | — | — | UNAVAILABLE_CLASS_COUNTS |
| Escherichia coli | ceftazidime | 247 | 146/101 | 0.762 | 0.335 | -0.427 | [-0.530, -0.323] | no_rescue |
| Escherichia coli | ceftazidime/avibactam | 5 | 0/5 | — | — | — | — | UNAVAILABLE_CLASS_COUNTS |
| Escherichia coli | ceftriaxone | 83 | 80/3 | — | — | — | — | UNAVAILABLE_CLASS_COUNTS |
| Escherichia coli | ertapenem | 71 | 2/69 | — | — | — | — | UNAVAILABLE_CLASS_COUNTS |
| Escherichia coli | imipenem | 48 | 1/47 | — | — | — | — | UNAVAILABLE_CLASS_COUNTS |
| Escherichia coli | meropenem | 288 | 1/287 | 0.598 | 0.324 | -0.274 | [-0.347, -0.199] | no_rescue (小样本, 不计聚合) |
| Escherichia coli | piperacillin/tazobactam | 295 | 1/294 | 0.415 | 0.673 | +0.259 | [+0.190, +0.328] | 预警翻转 (小样本, 不计聚合) |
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

rf/xgb 参考：翻转格 logreg 2/6、rf（win4070 canonical）3/6、xgb 2/6。

### 2.3 图 1 数据表：预警 vs 事后（logreg）

| drug | n_test (R/S) | 预警 presence | 预警 embedding | 预警 Δ [CI] | era-matched Δ | family 折 Δ | 预警折价 (Δ−era) | 判定 |
|---|---|---|---|---|---|---|---|---|
| ampicillin | 229 (228/1) | 0.022 | 0.136 | +0.114 [+0.079, +0.149] | -0.281 | +0.081 | +0.395 | 预警翻转 (小样本) |
| aztreonam | 44 (22/22) | 0.627 | 0.353 | -0.274 [-0.430, -0.103] | -0.135 | -0.121 | -0.138 | no_rescue |
| cefotaxime | 279 (274/5) | 0.868 | 0.439 | -0.429 [-0.827, +0.102] | -0.373 | -0.364 | -0.056 | no_rescue |
| ceftazidime | 247 (146/101) | 0.762 | 0.335 | -0.427 [-0.530, -0.323] | -0.243 | -0.308 | -0.185 | no_rescue |
| meropenem | 288 (1/287) | 0.598 | 0.324 | -0.274 [-0.347, -0.199] | — | -0.032 | — | no_rescue (小样本) |
| piperacillin/tazobactam | 295 (1/294) | 0.415 | 0.673 | +0.259 [+0.190, +0.328] | +0.544 | +0.814 | -0.286 | 预警翻转 (小样本) |

（完整三模型版本见 `fig1_data_table.csv`；预警折价 = 预警 Δ − era-matched Δ，负值 = 预警设定下救援变弱。）

塌方格特写：piperacillin/tazobactam: 预警 presence 0.415 → embedding 0.673（Δ+0.259 [+0.190, +0.328]，预警翻转；对照 era-matched Δ+0.544、family 折 Δ+0.814，折价 -0.285）；ertapenem: 预警侧无 OK 格（status=UNAVAILABLE_CLASS_COUNTS、train R=0、train n=84）。

## 3. 判读

- **预警期嵌入是否仍显著优于 presence**：logreg 显著翻转 2/6 OK 格——**ampicillin**（presence 0.022 → embedding 0.136，Δ+0.114，CI [+0.079, +0.149]，era 折价 +0.395，退化格不计聚合）；**piperacillin/tazobactam**（presence 0.415 → embedding 0.673，Δ+0.259，CI [+0.190, +0.328]，era 折价 -0.286，退化格不计聚合）；其中 reportable 格（min(R,S)≥2 且 n≥10）0/3 翻转——**两个翻转格都是 1 个少数类样本的退化格**（pip-tazo 1R/294S、ampicillin 228R/1S），只能作方向性证据；
- **与事后对比（预警折价）**：同为 CTX-M 全 OOV 的家族外推格型，pip-tazo 的 Δ 链 = family 折 +0.814（presence 0.145 → embedding 0.959）→ era-matched +0.544（0.087 → 0.631）→ 预警 +0.259（0.415 → 0.673）：预警折价主要来自 **presence 侧不再塌方**（预警 presence 0.415 远高于 era-matched 的 0.087——train 词表更小、特征-标签相关性结构不同，presence 在其余已见特征上仍有弱信号），嵌入绝对水平反而与事后相当（0.673 vs 0.631）；arm 级：预警折 2/6 翻转、Δ 中位 -0.274 vs era-matched 2/7、Δ 中位 -0.135 vs 原 family 折 3/8、Δ 中位 -0.077（中位数受 presence 仍强的 cephalosporin 格主导，逐格判读以图 1 数据表为准）；**ertapenem 预警折 train 侧 R=0**（pre-2010 的 TEM/SHV 池没有 ertapenem 耐药株，n_train_R=0 → UNAVAILABLE）——「当年预警」这一格连正样本都不存在，era-matched 的 +0.397 救援无法在预警设定下复现；
- **机制自洽性**：train 侧只见 TEM/SHV，CTX-M 对 presence 词表全 OOV（novel-family OOV 比例 1.000，census 已核），CTX-M 列本身对 presence 恒盲；但 presence 是否整体塌方取决于 train 词表内**其他**特征与标签的相关性——预警折 presence 未塌到 era-matched 水平正是这一调制的体现（与 rescue_decomposition「家族新颖性提供空间、presence 强度调制兑现」一致）；嵌入侧收益来自序列相似性迁移而非词表记忆，预警设定检验的是该机制在信息集更贫瘠时是否仍成立（B2 结论的预警外推）——方向成立（pip-tazo 仍显著翻转），幅度与可评性格数明显折价。

## 4. 限制与遗留

1. **rf 行 = win4070 canonical**（本目录即 2026-11-02 补跑产物）；m4 本地代跑读数保留在 `results/early_warning/`；logreg/xgb 主读数不变；
2. **单一 held-out 家族 + 单向时间外推**：仅 TEM/SHV→CTX-M 一个方向，且 train/test 年份支撑不相交（TVD=1.0 by design）——预警折价同时混入「信息集变小」与「时间外推」两个成分，无法进一步分解；
3. **test 全为 E. coli**：pure CTX-M 2010–2017 无 K. pneumoniae，KP 各格 UNAVAILABLE 照实标注；
4. presence 塌方幅度受 train 词表规模（era-matched 239 键 → 预警 225 键）与 test 年份结构调制，绝对水平与 era-matched 不可逐字对齐，判读以同格方向/显著性/折价为主；
5. 非预注册、多重比较未校正；小样本格沿用 reportable 规则（min(R,S)≥2 且 n≥10）不计聚合。

## 5. 产物与复现

- 切分：`data/processed/splits_early_warning/`（npz+csv+json+sidecar；重建：`.venv/bin/python scripts/33_early_warning_splits.py`，幂等冻结）；
- 评测：`paired_delta_early_warning.csv` / `fig1_data_table.csv` / `novelty_census.json` / `era_quality.csv` / `fig_early_warning.png` / `provenance.json`（均附 sha256 sidecar）；重建：`.venv/bin/python experiments/early_warning_eval.py`（先 fail-closed headline 检查，任何既有产物漂移即 abort）；
- 后续：ssh win4070 恢复后同脚本远端重跑 rf（+xgb 校验），覆盖 `paired_delta_early_warning.csv` 中 rf 行并更新 provenance 的 rf_canonical 标记。

