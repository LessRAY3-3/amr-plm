# B4a.2 预警折价曲线：训练窗放大到哪年，救援才长成？

> **canonical 状态（2026-11-02）**：本目录 = win4070（canonical 机）复跑产物，rf/xgb 行为本机数值；被取代的 m4 本地代跑读数原样保留在 `results/early_warning_curve/`。逐格差异与判据对账见 `results/rf_canonical_v20261102/`（`RECONCILIATION.md`、`diff_*.csv`、`reconcile_summary.json`）。本文件仅机器/状态标签按 canonical 改写，数值与判据定义未动。

**性质**：B4a 折价链（family +0.814 → era-matched +0.544 → 预警 +0.259）的曲线化（论文图 1 级叙事实验，受控回溯、非预注册）。新切分系列 `data/processed/splits_early_warning_curve/<window>/`（33 号脚本 `--splits curve`、15 号冻结契约、16 号验签）。**test 侧逐字节冻结**在 B4a 的 pure CTX-M 2010–2017（每档 test_idx 与冻结产物逐元素相等，脚本内断言）；train 侧 = pure TEM/SHV ∩ collection_year ≤ 2009/2011/2013/2015/2017（全池、不做逐年 era cap）。**每档 CTX-M 都全 OOV**（训练侧永远不含一个 CTX-M 基因组），所以沿着曲线变化的只有信息窗本身：窗大小、窗对 test 年份的覆盖、presence 词表规模。评测协议与 G2/B2/B4a 完全一致（21 号 `cell_rows`：seeds 42/43/44、presence DictVectorizer、冻结 ESMC-600M 基因组嵌入、grouped paired bootstrap B=10,000）。≤2009 档**引用不重训**（其 train_idx/test_idx/arrays_sha256 与冻结 B4a 切分逐字节相同），≥2011 档在本脚本内重训。

**一句话结论**：救援不是「窗放大就长成」——pip-tazo（logreg）Δ 曲线 ≤2009:+0.259 → ≤2011:+0.403 → ≤2013:+0.575 → ≤2015:+0.782 → ≤2017:+0.793，达 era-matched +0.544 的档位 = ≤2013（插值 2012.6 年），达 family +0.814 的档位 = 未达（到最宽窗仍差 +0.022）；logreg 可评的 8 个格中，锚为正且在窗内达 era 水平 3 个、达 family 水平 2 个；ertapenem 首次可评档 = ≤2015。更要紧的是：Δ 沿窗的增长里，presence 基线的塌陷与嵌入臂的上升各占一份（§3.3），而 ≤2015 之后训练窗已经吞掉 test 侧多数基因组（§1），所以「窗放大到某年就追平 era/family」不是预警能力的成长，而是预警口径本身被稀释。

rf rows are CANONICAL (win4070 re-run 2026-11-02). The m4-local provisional run is kept at results/early_warning_curve/ for comparison. Primary readings: logreg (main) and xgb (control).

## 0. fail-closed：先查既有 headline，再动训练

| 检查项 | 期望 | 实测 | 判定 |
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
| b4a_logreg_ok_rows | 6 | 6 | PASS |
| b4a_logreg_flips | 2 | 2 | PASS |
| b4a_pip_tazo_rows | 1 | 1 | PASS |
| b4a_pip_tazo_auroc_presence | 0.415 | 0.415 | PASS |
| b4a_pip_tazo_auroc_embedding | 0.673 | 0.673 | PASS |
| b4a_pip_tazo_delta_auroc | 0.259 | 0.259 | PASS |
| b4a_pip_tazo_delta_ci_lo | 0.19 | 0.19 | PASS |
| b4a_ertapenem_rows | 2 | 2 | PASS |
| b4a_ertapenem_train_R | [0, 0] | [0, 0] | PASS |
| b4a_ertapenem_status | all UNAVAILABLE_CLASS_COUNTS | ['UNAVAILABLE_CLASS_COUNTS'] | PASS |

### 0.1 档位可比性（16 号验签 + 逐字节 test_idx 相等 + train 嵌套）

| tier | test 行数 | test_idx == 冻结 B4a | train 嵌套 | 备注 |
|---|---|---|---|---|
| early_warning_le2009 | 1591 | PASS | PASS | arrays_sha256 与冻结 B4a 一致 ⇒ 引用不重训 |
| early_warning_le2011 | 1591 | PASS | PASS | 窗内年份重叠，TVD 照实记录 |
| early_warning_le2013 | 1591 | PASS | PASS | 窗内年份重叠，TVD 照实记录 |
| early_warning_le2015 | 1591 | PASS | PASS | 窗内年份重叠，TVD 照实记录 |
| early_warning_le2017 | 1591 | PASS | PASS | 窗内年份重叠，TVD 照实记录 |

另：train presence 词表键沿窗单调不减（否则 abort），实测见 §1。

## 1. 曲线构造：窗内到底变了什么

| tier | train 基因组 | train 标签行 | test 标签行 | year TVD | test 基因组落入窗内 | train 词表键 | train 家族 | test novel-family OOV |
|---|---|---|---|---|---|---|---|---|
| early_warning_le2009 | 1223 | 4888 | 1591 | 1.000 | 0.000 | 225 | 27 | 1.000 |
| early_warning_le2011 | 1531 | 6477 | 1591 | 0.944 | 0.056 | 258 | 28 | 1.000 |
| early_warning_le2013 | 2046 | 8657 | 1591 | 0.855 | 0.145 | 325 | 29 | 1.000 |
| early_warning_le2015 | 3190 | 12752 | 1591 | 0.562 | 0.788 | 407 | 31 | 1.000 |
| early_warning_le2017 | 3570 | 14748 | 1591 | 0.485 | 1.000 | 439 | 31 | 1.000 |

（year TVD 在最窄档 = 1.0 是设计不相交；窗放大后 TVD 下降、test 基因组落入窗内的比例上升——test 侧 2015 一年占 231/392=0.589，所以 ≤2015 档是曲线的结构性拐点，不是平滑年化。train 侧 novel-family OOV 恒为 1.000：CTX-M 永远不进训练。）

## 2. 臂级读数（status OK 格；翻转 = ΔCI_lo>0）

| tier | logreg OK/翻转/rep 翻转 | Δ 中位 | presence 中位 | xgb OK/翻转/rep 翻转 | Δ 中位 | rf OK/翻转/rep 翻转（win4070 canonical） | Δ 中位 |
|---|---|---|---|---|---|---|---|
| ≤2009 | 6/2/0 | -0.274 | 0.612 | 6/2/1 | -0.022 | 6/3/1 | +0.154 |
| ≤2011 | 7/2/0 | -0.246 | 0.599 | 7/2/1 | +0.000 | 7/3/1 | +0.050 |
| ≤2013 | 7/1/0 | -0.223 | 0.576 | 7/2/1 | +0.000 | 7/2/1 | -0.021 |
| ≤2015 | 8/3/1 | -0.061 | 0.399 | 8/3/1 | +0.090 | 8/3/1 | -0.020 |
| ≤2017 | 8/3/1 | -0.063 | 0.421 | 8/3/1 | +0.053 | 8/3/1 | -0.017 |

（reportable 格 = min(R,S)≥2 且 n≥10；OK 格数沿窗上升是因为更多格的 train 侧出现了两类样本——分母会变，跨档比较以 §3 的逐格曲线为准。）

## 3. Δ-训练窗曲线（逐格）

### 3.1 logreg（主读数）

| species | drug | 首次可评档 | Δ≤2009 | Δ≤2011 | Δ≤2013 | Δ≤2015 | Δ≤2017 | era Δ | family Δ | 首次达 era |
|---|---|---|---|---|---|---|---|---|---|---|
| Escherichia coli | ampicillin | 2009 | +0.114 | +0.132 | -0.114 | +0.070 | +0.079 | -0.281 | +0.081 | 锚≤0（-0.281，不作目标） | ≤2009 |
| Escherichia coli | aztreonam | 2009 | -0.274 | -0.246 | -0.223 | -0.031 | -0.122 | -0.135 | -0.121 | 锚≤0（-0.135，不作目标） | 锚≤0（-0.121，不作目标） |
| Escherichia coli | cefotaxime | 2009 | -0.429 | -0.432 | -0.426 | -0.430 | -0.430 | -0.373 | -0.364 | 锚≤0（-0.373，不作目标） | 锚≤0（-0.364，不作目标） |
| Escherichia coli | cefpodoxime | — | — | — | — | — | — | — | — | 无锚 | 无锚 |
| Escherichia coli | ceftazidime | 2009 | -0.427 | -0.422 | -0.433 | -0.324 | -0.267 | -0.243 | -0.308 | 锚≤0（-0.243，不作目标） | 锚≤0（-0.308，不作目标） |
| Escherichia coli | ceftazidime/avibactam | — | — | — | — | — | — | — | — | 无锚 | 无锚 |
| Escherichia coli | ceftriaxone | 2011 | — | +0.206 | -0.269 | -0.269 | -0.083 | +0.085 | -0.199 | ≤2011 | 锚≤0（-0.199，不作目标） |
| Escherichia coli | ertapenem | 2015 | — | — | — | +0.489 | +0.489 | +0.397 | +0.483 | ≤2015 | ≤2015 |
| Escherichia coli | imipenem | — | — | — | — | — | — | — | — | 无锚 | 无锚 |
| Escherichia coli | meropenem | 2009 | -0.274 | -0.334 | -0.063 | -0.091 | -0.042 | — | -0.032 | 无锚 | 锚≤0（-0.032，不作目标） |
| Escherichia coli | piperacillin/tazobactam | 2009 | +0.259 | +0.403 | +0.575 | +0.782 | +0.793 | +0.544 | +0.814 | ≤2013 | 未达 |
| Klebsiella pneumoniae | ampicillin | — | — | — | — | — | — | — | — | 无锚 | 无锚 |
| Klebsiella pneumoniae | aztreonam | — | — | — | — | — | — | — | — | 无锚 | 无锚 |
| Klebsiella pneumoniae | cefotaxime | — | — | — | — | — | — | — | — | 无锚 | 无锚 |
| Klebsiella pneumoniae | cefpodoxime | — | — | — | — | — | — | — | — | 无锚 | 无锚 |
| Klebsiella pneumoniae | ceftazidime | — | — | — | — | — | — | — | — | 无锚 | 无锚 |
| Klebsiella pneumoniae | ceftazidime/avibactam | — | — | — | — | — | — | — | — | 无锚 | 无锚 |
| Klebsiella pneumoniae | ceftriaxone | — | — | — | — | — | — | — | — | 无锚 | 无锚 |
| Klebsiella pneumoniae | ertapenem | — | — | — | — | — | — | — | — | 无锚 | 无锚 |
| Klebsiella pneumoniae | imipenem | — | — | — | — | — | — | — | — | 无锚 | 无锚 |
| Klebsiella pneumoniae | meropenem | — | — | — | — | — | — | — | — | 无锚 | 无锚 |
| Klebsiella pneumoniae | piperacillin/tazobactam | — | — | — | — | — | — | — | — | 无锚 | 无锚 |

（「首次可评档」= 该格第一次出现 status OK 的训练窗（train 侧两类齐），— = 全档不可评；锚 = 既有 CSV 的 era-matched / family 折同格同模型 Δ，引用不重训；锚≤0 的格不构成 time-to-value 目标。）

### 3.2 xgb（对照）

| species | drug | 首次可评档 | Δ≤2009 | Δ≤2011 | Δ≤2013 | Δ≤2015 | Δ≤2017 | era Δ | family Δ | 首次达 era |
|---|---|---|---|---|---|---|---|---|---|---|
| Escherichia coli | ampicillin | 2009 | -0.090 | -0.075 | +0.039 | +0.246 | +0.138 | +0.155 | +0.169 | ≤2015 | ≤2015 |
| Escherichia coli | aztreonam | 2009 | -0.044 | -0.001 | -0.001 | +0.180 | -0.053 | -0.061 | -0.158 | 锚≤0（-0.061，不作目标） | 锚≤0（-0.158，不作目标） |
| Escherichia coli | cefotaxime | 2009 | -0.270 | -0.269 | -0.369 | -0.218 | -0.275 | -0.195 | -0.096 | 锚≤0（-0.195，不作目标） | 锚≤0（-0.096，不作目标） |
| Escherichia coli | cefpodoxime | — | — | — | — | — | — | — | — | 无锚 | 无锚 |
| Escherichia coli | ceftazidime | 2009 | +0.180 | +0.183 | +0.130 | +0.240 | +0.220 | +0.220 | +0.288 | ≤2015 | 未达 |
| Escherichia coli | ceftazidime/avibactam | — | — | — | — | — | — | — | — | 无锚 | 无锚 |
| Escherichia coli | ceftriaxone | 2011 | — | +0.000 | +0.000 | -0.306 | +0.173 | +0.246 | +0.010 | 未达 | ≤2017 |
| Escherichia coli | ertapenem | 2015 | — | — | — | +0.000 | +0.000 | +0.000 | +0.000 | 锚≤0（+0.000，不作目标） | 锚≤0（+0.000，不作目标） |
| Escherichia coli | imipenem | — | — | — | — | — | — | — | — | 无锚 | 无锚 |
| Escherichia coli | meropenem | 2009 | +0.000 | +0.000 | +0.000 | +0.000 | +0.000 | — | +0.000 | 无锚 | 锚≤0（+0.000，不作目标） |
| Escherichia coli | piperacillin/tazobactam | 2009 | +0.417 | +0.422 | +0.713 | +0.296 | +0.105 | +0.479 | +0.487 | ≤2013 | ≤2013 |
| Klebsiella pneumoniae | ampicillin | — | — | — | — | — | — | — | — | 无锚 | 无锚 |
| Klebsiella pneumoniae | aztreonam | — | — | — | — | — | — | — | — | 无锚 | 无锚 |
| Klebsiella pneumoniae | cefotaxime | — | — | — | — | — | — | — | — | 无锚 | 无锚 |
| Klebsiella pneumoniae | cefpodoxime | — | — | — | — | — | — | — | — | 无锚 | 无锚 |
| Klebsiella pneumoniae | ceftazidime | — | — | — | — | — | — | — | — | 无锚 | 无锚 |
| Klebsiella pneumoniae | ceftazidime/avibactam | — | — | — | — | — | — | — | — | 无锚 | 无锚 |
| Klebsiella pneumoniae | ceftriaxone | — | — | — | — | — | — | — | — | 无锚 | 无锚 |
| Klebsiella pneumoniae | ertapenem | — | — | — | — | — | — | — | — | 无锚 | 无锚 |
| Klebsiella pneumoniae | imipenem | — | — | — | — | — | — | — | — | 无锚 | 无锚 |
| Klebsiella pneumoniae | meropenem | — | — | — | — | — | — | — | — | 无锚 | 无锚 |
| Klebsiella pneumoniae | piperacillin/tazobactam | — | — | — | — | — | — | — | — | 无锚 | 无锚 |

### 3.3 两条腿各自的走向（logreg，E. coli 可评格）

| species | drug | ≤2009 | ≤2011 | ≤2013 | ≤2015 | ≤2017 | 首→末 Δ | presence 首→末 | embedding 首→末 |
|---|---|---|---|---|---|---|---|---|---|
| Escherichia coli | ampicillin | +0.114 | +0.132 | -0.114 | +0.070 | +0.079 | +0.114→+0.079 (-0.035) | 0.022→0.057 (+0.035) | 0.136→0.136 (+0.000) |
| Escherichia coli | aztreonam | -0.274 | -0.246 | -0.223 | -0.031 | -0.122 | -0.274→-0.122 (+0.152) | 0.627→0.475 (-0.152) | 0.353→0.353 (+0.000) |
| Escherichia coli | cefotaxime | -0.429 | -0.432 | -0.426 | -0.430 | -0.430 | -0.429→-0.430 (-0.001) | 0.868→0.869 (+0.001) | 0.439→0.439 (+0.000) |
| Escherichia coli | ceftazidime | -0.427 | -0.422 | -0.433 | -0.324 | -0.267 | -0.427→-0.267 (+0.160) | 0.762→0.604 (-0.158) | 0.335→0.337 (+0.002) |
| Escherichia coli | ceftriaxone | — | +0.206 | -0.269 | -0.269 | -0.083 | +0.206→-0.083 (-0.289) | 0.323→0.613 (+0.290) | 0.529→0.529 (+0.000) |
| Escherichia coli | ertapenem | — | — | — | +0.489 | +0.489 | +0.489→+0.489 (+0.000) | 0.261→0.261 (+0.000) | 0.750→0.750 (+0.000) |
| Escherichia coli | meropenem | -0.274 | -0.334 | -0.063 | -0.091 | -0.042 | -0.274→-0.042 (+0.232) | 0.598→0.366 (-0.232) | 0.324→0.324 (+0.000) |
| Escherichia coli | piperacillin/tazobactam | +0.259 | +0.403 | +0.575 | +0.782 | +0.793 | +0.259→+0.793 (+0.534) | 0.415→0.126 (-0.289) | 0.673→0.918 (+0.245) |

（Δ 的增长可以拆成「嵌入臂上升」与「presence 基线下降」两块；两块的相对大小决定这条曲线能不能读成 pLM 的进步。）

## 4. time-to-value：什么时候到 era 水平、什么时候到 family 水平

| species | drug | logreg Δ 链（≤2009→≤2017） | 达 era 档 | era 插值年份 | 达 family 档 | ≤2017 family 缺口 |
|---|---|---|---|---|---|---|
| Escherichia coli | ampicillin | 2009:0.114;2011:0.132;2013:-0.114;2015:0.070;2017:0.079 | 锚≤0（-0.281，不作目标） | — | ≤2009 | — |
| Escherichia coli | aztreonam | 2009:-0.274;2011:-0.246;2013:-0.223;2015:-0.031;2017:-0.122 | 锚≤0（-0.135，不作目标） | — | 锚≤0（-0.121，不作目标） | — |
| Escherichia coli | cefotaxime | 2009:-0.429;2011:-0.432;2013:-0.426;2015:-0.430;2017:-0.430 | 锚≤0（-0.373，不作目标） | — | 锚≤0（-0.364，不作目标） | — |
| Escherichia coli | cefpodoxime | 2009:—;2011:—;2013:—;2015:—;2017:— | 无锚 | — | 无锚 | — |
| Escherichia coli | ceftazidime | 2009:-0.427;2011:-0.422;2013:-0.433;2015:-0.324;2017:-0.267 | 锚≤0（-0.243，不作目标） | — | 锚≤0（-0.308，不作目标） | — |
| Escherichia coli | ceftazidime/avibactam | 2009:—;2011:—;2013:—;2015:—;2017:— | 无锚 | — | 无锚 | — |
| Escherichia coli | ceftriaxone | 2009:—;2011:0.206;2013:-0.269;2015:-0.269;2017:-0.083 | ≤2011 | — | 锚≤0（-0.199，不作目标） | — |
| Escherichia coli | ertapenem | 2009:—;2011:—;2013:—;2015:0.489;2017:0.489 | ≤2015 | — | ≤2015 | — |
| Escherichia coli | imipenem | 2009:—;2011:—;2013:—;2015:—;2017:— | 无锚 | — | 无锚 | — |
| Escherichia coli | meropenem | 2009:-0.274;2011:-0.334;2013:-0.063;2015:-0.091;2017:-0.042 | 无锚 | — | 锚≤0（-0.032，不作目标） | — |
| Escherichia coli | piperacillin/tazobactam | 2009:0.259;2011:0.403;2013:0.575;2015:0.782;2017:0.793 | ≤2013 | 2012.6 | 未达 | +0.022 |
| Klebsiella pneumoniae | ampicillin | 2009:—;2011:—;2013:—;2015:—;2017:— | 无锚 | — | 无锚 | — |
| Klebsiella pneumoniae | aztreonam | 2009:—;2011:—;2013:—;2015:—;2017:— | 无锚 | — | 无锚 | — |
| Klebsiella pneumoniae | cefotaxime | 2009:—;2011:—;2013:—;2015:—;2017:— | 无锚 | — | 无锚 | — |
| Klebsiella pneumoniae | cefpodoxime | 2009:—;2011:—;2013:—;2015:—;2017:— | 无锚 | — | 无锚 | — |
| Klebsiella pneumoniae | ceftazidime | 2009:—;2011:—;2013:—;2015:—;2017:— | 无锚 | — | 无锚 | — |
| Klebsiella pneumoniae | ceftazidime/avibactam | 2009:—;2011:—;2013:—;2015:—;2017:— | 无锚 | — | 无锚 | — |
| Klebsiella pneumoniae | ceftriaxone | 2009:—;2011:—;2013:—;2015:—;2017:— | 无锚 | — | 无锚 | — |
| Klebsiella pneumoniae | ertapenem | 2009:—;2011:—;2013:—;2015:—;2017:— | 无锚 | — | 无锚 | — |
| Klebsiella pneumoniae | imipenem | 2009:—;2011:—;2013:—;2015:—;2017:— | 无锚 | — | 无锚 | — |
| Klebsiella pneumoniae | meropenem | 2009:—;2011:—;2013:—;2015:—;2017:— | 无锚 | — | 无锚 | — |
| Klebsiella pneumoniae | piperacillin/tazobactam | 2009:—;2011:—;2013:—;2015:—;2017:— | 无锚 | — | 无锚 | — |

## 5. 交叉 B4b.2 谱系目录：曲线形状由什么解释

### 5.1 救援承载谱系在语料里的流通年份（B4b.2 目录 era-matched 臂的首现年）

| 训练窗上限 | 已在语料流通的救援承载 CTX-M 等位 | 正救援质量占比 | 未流通 |
|---|---|---|---|
| ≤2009 | 6/9 | 0.964 | CTX-M-19,CTX-M-55,CTX-M-8 |
| ≤2011 | 6/9 | 0.964 | CTX-M-19,CTX-M-55,CTX-M-8 |
| ≤2013 | 7/9 | 0.965 | CTX-M-55,CTX-M-8 |
| ≤2015 | 8/9 | 0.997 | CTX-M-8 |
| ≤2017 | 9/9 | 1.000 | — |

（`year_min` 取 `rescue_lineage_catalog.csv` 里 era-matched CTX-M 臂的最小采集年，说的是这个谱系在语料里何时开始流通，不是训练暴露：训练侧永远 pure TEM/SHV。`lineage_cross.csv` 另给全语料首现年 `corpus_year_min` 与逐档 `in_corpus_by_le<cap>`，两者口径不同，引用需指明。）

### 5.2 训练窗真正新增的 TEM/SHV ESBL/IRT 等位

| tier | train 基因组 | blaTEM/blaSHV ESBL 等位 | ESBL 等位 | IRT 等位 | 新增词表键 |
|---|---|---|---|---|---|
| ≤2009 | 1223 | 9 | blaSHV-12,blaSHV-2,blaTEM-12,blaTEM-15,blaTEM-17,blaTEM-19,blaTEM-3,blaTEM-52,blaTEM-9 | blaTEM-30,blaTEM-33,blaTEM-34,blaTEM-35,blaTEM-37,blaTEM-40 | 225 |
| ≤2011 | 1531 | 10 | blaSHV-12,blaSHV-2,blaSHV-24,blaTEM-12,blaTEM-15,blaTEM-17,blaTEM-19,blaTEM-3,blaTEM-52,blaTEM-9 | blaTEM-30,blaTEM-31,blaTEM-33,blaTEM-34,blaTEM-35,blaTEM-37,blaTEM-40 | 33 |
| ≤2013 | 2046 | 14 | blaSHV-12,blaSHV-2,blaSHV-24,blaSHV-2A,blaSHV-31,blaSHV-5,blaSHV-7,blaTEM-12,blaTEM-15,blaTEM-17,blaTEM-19,blaTEM-3,blaTEM-52,blaTEM-9 | blaTEM-30,blaTEM-31,blaTEM-33,blaTEM-34,blaTEM-35,blaTEM-37,blaTEM-40 | 67 |
| ≤2015 | 3190 | 14 | blaSHV-12,blaSHV-2,blaSHV-24,blaSHV-2A,blaSHV-31,blaSHV-5,blaSHV-7,blaTEM-12,blaTEM-15,blaTEM-17,blaTEM-19,blaTEM-3,blaTEM-52,blaTEM-9 | blaSHV-52,blaTEM-30,blaTEM-31,blaTEM-33,blaTEM-34,blaTEM-35,blaTEM-37,blaTEM-39,blaTEM-40,blaTEM-79 | 82 |
| ≤2017 | 3570 | 15 | blaSHV-12,blaSHV-120,blaSHV-2,blaSHV-24,blaSHV-2A,blaSHV-31,blaSHV-5,blaSHV-7,blaTEM-12,blaTEM-15,blaTEM-17,blaTEM-19,blaTEM-3,blaTEM-52,blaTEM-9 | blaSHV-52,blaTEM-30,blaTEM-31,blaTEM-33,blaTEM-34,blaTEM-35,blaTEM-37,blaTEM-39,blaTEM-40,blaTEM-79 | 32 |

## 6. 判读

- **主格（Escherichia coli / pip-tazo / logreg）随窗放大确实在长，但两条腿不同速**：Δ 从 ≤2009 的 +0.259 到 ≤2017 的 +0.793（+0.534）；同一区间 presence 基线 0.415 → 0.126（-0.289），嵌入臂 0.673 → 0.918（+0.245）。Δ 的增长里同时装着「嵌入变好」和「presence 基线塌掉」两部分，把整段读成 pLM 进步会高估——这正是曲线要暴露的分母问题。
- **窗放大主要动的是 presence 基线，不是嵌入臂**：8 条首末可比的 logreg 格中，嵌入读数移动 ≥0.02 的只有 1 条（7 条几乎不动），presence 读数移动 ≥0.02 的有 6 条（中位：嵌入 +0.000、presence -0.076、Δ +0.076）。同一 test 侧、同一冻结嵌入，宽度只改训练窗，所以多数格的 Δ 位移是基线漂移而非表征变好；嵌入臂真正动了的那条正是主格（pip-tazo），也是唯一两腿同向的格。
- **曲线形状是模型相关的，不是窗的单一函数**：按「末档 Δ > 首档 Δ」计，logreg 4/8 条上升，xgb 3/8 条上升。对照模型在主格上根本不同形：xgb 的 pip-tazo Δ +0.417 → 峰值 +0.713（≤2013）→ +0.105，不是单调爬升，窗放大对它是先涨后塌。因此不能把 logreg 那条单调曲线当作「救援随年代自然长成」的证据。
- **time-to-value 只对正锚有意义**：logreg 有 8 个可评格，其中 era 锚为正、family 锚为正的分别 3 / 3 个；在 2017 窗前达到 era 水平 3 个、达到 family 水平 2 个。其余格的 era/family 锚本身是负的（Δ 一出生就「超过」锚），不计入达标。
- **曲线的拐点不是年化，是 test 年份被窗吞掉**：test 基因组落入训练窗的比例在 ≤2013 与 ≤2015 之间跳升，从 0.145 到 0.788（+0.643），year TVD 同期从 0.855 掉到 0.562。held-out 的 2010–2017 pure CTX-M 里 2015 一年就占 231/392（0.589），所以窗一到 ≤2015「预警」属性就破掉大半：窗内 TEM/SHV 与多数 test 基因组同年代，此时 Δ 追平 era/family 水平不再是早预警口径的成绩。
- **谱系目录解释不了这条曲线的形状**：救援承载 CTX-M 等位的「已在语料流通」质量占比在 ≤2009 已经是 0.964，到 ≤2017 才 1.000——变化不足 0.036，与 Δ 的跨度不成比例。而且这些流通年份说的是 held-out 侧（CTX-M 自身何时出现在语料里），不是训练暴露：训练侧永远是 pure TEM/SHV，test_frac_novel_family_oov 全档 1.000，没有任何一档见过 CTX-M。
- **窗放大真正买到的是 TEM/SHV 侧的类内多样性，不是 CTX-M 的曝光**：train presence 词表键 225 → 439（各档新增合计 439 键），TEM/SHV ESBL 等位净增 6 个。承载救援质量最高的近邻等位（n_mut≤2）是 CTX-M-27（n_mut=2，救援质量 128.1，语料首现 2009）、CTX-M-14（n_mut=1，救援质量 31.8，语料首现 2004）、CTX-M-19（n_mut=2，救援质量 0.5，语料首现 2013）——它们在 ≤2009 窗就已经出现在语料里，所以最窄档缺的不是「见过这个谱系」的时间，而是把近邻关系泛化出来所需的训练量与年代覆盖。
- **多数格并没有「长成」**：Δ 沿窗极差 <0.05 的近平坦格 2 个（cefotaxime（极差 0.007）、ertapenem（极差 0.000）），era 锚非正的格 5 个；ertapenem 直到 ≤2015 才有第一个 OK 格（train 侧 R 支持首次出现在 ≤2015 窗）。窗放大只对少数格（pip-tazo 最典型）改变了结论，不能写成普遍现象；负 Δ 的格到最宽窗仍然是负 Δ。
- **嵌入臂读反的格（AUROC<0.5）按模型计**：logreg 25 个，rf 15 个，xgb 1 个；最差的是 rf 在 ≤2017 的 meropenem（嵌入 AUROC 0.063）、rf 在 ≤2015 的 meropenem（嵌入 AUROC 0.070）、rf 在 ≤2013 的 piperacillin/tazobactam（嵌入 AUROC 0.082）。这些格不是「取错正类列」的工程 bug（协议按 predict_proba[:,1]、sklearn 类别序恒为 [0,1]），而是该窗下模型对稀有阳性的一致失序。以 rf 在 ≤2017 的 meropenem 为例：该格 test 侧只有 1 个 R 基因组（对 287 个 S），AUROC 完全由这一个基因组在全体中的名次决定，3-seed 均值已经低到 0.063；名次型 AUROC 在这种单阳性格上本身就极不稳定。单调性同样分裂：主格（Escherichia coli / pip-tazo）沿窗非单调的模型 = rf（≤2011→≤2013 回落 -0.799）、xgb（≤2013→≤2015 回落 -0.417）——rf 已在 win4070 canonical 复跑，所以主读数取 logreg、对照取 xgb。
- **一条被曲线掩盖的结构缺口**：Klebsiella pneumoniae（test 行数最多 0，train 侧仍有 764 行标签）——冻结的 pure CTX-M 2010–2017 test 侧在该菌里没有带标签的基因组行，所以整条曲线实际只有 E. coli 的读数；任何「两菌通用」的写法都不成立，K. pneumoniae 从头到尾不可评。
- **口径提醒**：分母沿窗变化（OK 格数从 6 升到 8），跨档比较必须逐格做（§3），臂级中位数只是概览；rf 全档为 win4070 canonical 值。

## 7. 产物与复现

- 切分：`data/processed/splits_early_warning_curve/<window>/`（npz+csv+json+sha256 sidecar；重建：`.venv/bin/python scripts/33_early_warning_splits.py --splits curve`，幂等冻结，与既有 `splits_early_warning/`、`splits_era_matched/`、`splits/` 互不触碰）；
- 评测：`paired_delta_curve.csv` / `curve_by_tier.csv` / `time_to_value.csv` / `lineage_cross.csv` / `train_side_esbl_entries.csv` / `curve_logreg_pip_tazo.csv` / `arm_summary.csv` / `fig_early_warning_curve.png` / `provenance.json`（均附 sha256 sidecar）；重建：`.venv/bin/python experiments/early_warning_curve_eval.py`；
- 后续：win4070 恢复后同脚本远端重跑 rf（canonical），logreg/xgb 主读数不受影响。

