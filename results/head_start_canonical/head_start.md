# C2 头名优势曲线：presence 攒多少个新家族标签才能追平零标签嵌入

> **canonical 状态（2026-11-02）**：（lane C 同机锚点）本目录 = win4070（canonical 机）用同一冻结输入复跑的**同机锚点**，供 B4b/C4 的 same-box 复现闸使用；m4 本地已发表读数原样保留在 `results/head_start/`，两者逐格差异见 `results/rf_canonical_v20261102/`（`RECONCILE_REPORT.md`、`diff_*.csv`、`reconcile_summary.json`）。数值与容差、判据定义均未动。

**性质**：era-matched 家族外推上的受控剂量-反应实验（post-hoc，非预注册），回答 rescue_decomposition 遗留的「presence 要攒多少个新家族标签才能追平嵌入」。**不改任何既有数字**：`data/processed/splits*/`、`results/embed_baseline/`、`results/era_matched/` 全部只读；产物全部落 `results/head_start/`。协议主体沿用 21_g2/era_matched_eval（seeds 42/43/44、per-cell DictVectorizer presence、冻结 ESMC-600M 基因组嵌入、logreg 主读数）；曲线为逐 seed AUROC 的 3-seed mean±std（data_efficiency 先例），k=0 复现与逐格 paired bootstrap（B=10,000，grouped，BOOT_SEED 42）用 mean-over-seed scores（21_g2 估计量）。

## 0. 输入与 k=0 自洽（fail-closed，先查后算）

- 存储 headline（`paired_delta_era_matched.csv`，21 个 OK 格逐一比对）：presence 最大 |Δ| = 8.33e-17，embedding 最大 |Δ| = 1.11e-16，n_train 不符行 = 0（容差 1e-09）—— **PASS**（重算 k=0 与存储逐位一致）；
- 注入池 census：全窗口 holdout-free CTX-M 共携带体按 species = Klebsiella pneumoniae 2014、Escherichia coli 845（Kp 为主但评分格全为 Ec，故池取 Ec-only）；Ec 池 = 845 基因组（holdout 剔除、与冻结 train/test 逐位不相交；窗口内 pure Ec CTX-M 417 个 = 冻结 test 417 个，逐一对应、不可注入）；每基因组标签行均值 4.31，全量 k=845 → 3639 个 genome×drug 标签行；
- 完整案例格集（k=0 已 OK、macro 全程固定，n=7）：Escherichia coli/ampicillin、Escherichia coli/aztreonam、Escherichia coli/cefotaxime、Escherichia coli/ceftazidime、Escherichia coli/ceftriaxone、Escherichia coli/ertapenem、Escherichia coli/piperacillin/tazobactam。

## 1. 协议

- 主战场：冻结 `family_era_matched`（train=纯 TEM/SHV 1635 基因组，test=纯 CTX-M 417 基因组，era 窗口 [2003, 2017]、year-TVD 0.09）；test 全程不动；
- 注入系列：k ∈ {0, 2, 5, 10, 20, 50, 100, 全量=845}，k 计 **CTX-M 共携带体基因组数**（每基因组贡献其持有的全部 drug 标签行）；每个 seed 内嵌套（前缀子集），k=0=纯外推、k=全量=整池（三 seed 同池同序 → 该点 std 仅来自模型随机性）；
- 对照线 = **嵌入模型 k=0（零标签基准）**；嵌入随 k 的曲线同跑（同一注入、同一 seed）；
- 核心读数：追平点 N（presence 曲线均值首次 ≥ embed0 线的最小 k）——macro（全部完整案例格，基准 = 全部完整案例格的 embed0 macro）与 **leading 集**（本切分 k=0 存储值上 embed>presence 的格，看扫描前已定；基准 = 该 leading 集自己的 embed0 macro，同一细胞群上的零标签线）双口径；外加领先面积 AUC = ∫(embed0 − presence(k)) dlog10(k+1) / log-span。

### 1.1 Ec-only 注入池按 drug 构成（池以 Kp 为主、评分格全 Ec，故逐 drug 核查）

| drug | 池内标签行 | 池内基因组 | R | S |
|---|---|---|---|---|
| ampicillin | 625 | 625 | 621 | 4 |
| cefotaxime | 589 | 589 | 581 | 8 |
| ceftazidime | 582 | 582 | 440 | 142 |
| piperacillin/tazobactam | 540 | 540 | 117 | 423 |
| meropenem | 510 | 510 | 24 | 486 |
| ceftriaxone | 203 | 203 | 198 | 5 |
| ertapenem | 203 | 203 | 58 | 145 |
| imipenem | 185 | 185 | 8 | 177 |
| aztreonam | 154 | 154 | 132 | 22 |
| cefpodoxime | 40 | 40 | 40 | 0 |
| ceftazidime/avibactam | 8 | 8 | 0 | 8 |

（注入按基因组计 k；某基因组在某 drug 无标签行则该格不吸收它——逐格实现行数见 `curves.csv` 的 `n_injected_rows`。池内 cefpodoxime 全 R、ceftazidime/avibactam 全 S 等退化构成照实记录，不作平衡化处理。）

## 2. 核心读数

### 2.1 追平点（macro 与 leading 集；3-seed 均值口径）

| model | 完整案例格 macro N | leading 集 | leading 格数 | leading embed0 线 | leading 集 N | leading AUC（log 轴归一） | 全量点 presence | 全量点 embed(k) |
|---|---|---|---|---|---|---|---|---|
| logreg | 0 | ceftriaxone、ertapenem、piperacillin/tazobactam | 3 | 0.638 | 未追平 | +0.889 | 0.604 | 0.501 |
| rf | 0 | ampicillin、ertapenem、piperacillin/tazobactam | 3 | 0.566 | 全量(845) | +0.399 | 0.692 | 0.510 |
| xgb | 未追平 | ampicillin、ceftazidime、ceftriaxone、piperacillin/tazobactam | 4 | 0.746 | 未追平 | +0.602 | 0.617 | 0.452 |

### 2.2 逐格追平点（logreg 主读数；embed0 线 = 存储 k=0 嵌入 AUROC）

| cell | presence k=0 | embed0 线 | 追平点 N_cell | 全量 presence | 全量是否追平 | ΔCI@全量 |
|---|---|---|---|---|---|---|
| ampicillin | 0.410 | 0.129 | 0 | 0.727 | 是 | [+0.518, +0.679] |
| aztreonam | 0.499 | 0.364 | 0 | 0.782 | 是 | [+0.172, +0.653] |
| cefotaxime | 0.792 | 0.419 | 0 | 0.930 | 是 | [+0.188, +0.776] |
| ceftazidime | 0.594 | 0.351 | 0 | 0.889 | 是 | [+0.438, +0.636] |
| ceftriaxone | 0.444 | 0.529 | 未追平 | 0.348 | 否 | [-0.640, +0.426] |
| ertapenem | 0.356 | 0.753 | 未追平 | 0.452 | 否 | [-0.655, +0.096] |
| piperacillin/tazobactam | 0.087 | 0.631 | 未追平 | 0.100 | 否 | [-0.900, -0.145] |

（ΔCI = presence(k) − embed0 的逐格 grouped paired bootstrap 95% CI，完整逐 k 值在 `paired_delta_vs_embed0.csv`。）

### 2.3 macro 曲线摘要（3-seed mean±std）

- logreg presence：k=0: 0.454±0.000; k=2: 0.465±0.025; k=5: 0.511±0.020; k=10: 0.525±0.041; k=20: 0.580±0.034; k=50: 0.609±0.022; k=100: 0.597±0.024; k=845: 0.604±0.000；
- logreg embedding：k=0: 0.454±0.000; k=2: 0.454±0.000; k=5: 0.420±0.047; k=10: 0.384±0.045; k=20: 0.368±0.055; k=50: 0.392±0.037; k=100: 0.403±0.031; k=845: 0.501±0.000；
- rf presence：k=0: 0.505±0.017; k=2: 0.529±0.007; k=5: 0.544±0.020; k=10: 0.541±0.021; k=20: 0.570±0.053; k=50: 0.615±0.031; k=100: 0.627±0.039; k=845: 0.692±0.005；
- xgb presence：k=0: 0.498±0.000; k=2: 0.460±0.002; k=5: 0.513±0.059; k=10: 0.492±0.047; k=20: 0.598±0.007; k=50: 0.546±0.031; k=100: 0.575±0.047; k=845: 0.617±0.000。

![curves](fig_head_start.png) — `fig_head_start.png`（dpi=200；三模型面板，presence/embedding 曲线 ±3-seed std，虚线 = embed0 零标签基准）。

## 3. 一句话结论（嵌入买到前 N 个标签的领先）

**logreg（主读数）**：macro 尺度（全部 7 个完整案例格）presence 的追平点 N = 0；嵌入的领先其实只存在于其救回的 leading 格（ceftriaxone、ertapenem、piperacillin/tazobactam）上——在这 3 格的 macro 上，presence **到全量注入（k=845）仍未追平**零标签嵌入。即：嵌入买到的领先集中在 presence 塌方格上，且在本实验全部标签预算（直至 k=845）内 presence 都未能买回——这段领先在测试范围内非卖品（对数预算轴上面积 +0.889 AUROC）。

## 4. 限制与遗留

1. **注入的是共携带体标签**：窗口内纯 CTX-M 全部是冻结 test（417/417），唯一合法的 train 侧 CTX-M 携带体是共携带体（CTX-M+TEM/SHV/OXA/KPC 等）——presence 在学到 CTX-M 列的同时也看到共携带的已知家族列，这是真实标注过程的形状，但不是「纯新家族单标签」的理想化；
2. **小 k 方差如实报**：k≤10 的 3-seed std 反映子集抽取方差（对数轴前段每个 decade 只有 2–3 个网格点），追平点落在小 k 时应读作区间而非点；k=全量三 seed 同池同序，std 只剩模型随机性（logreg 为 0）；
3. **无 bootstrap 的 macro 差**：扫描本身沿用 data_efficiency 先例不做 macro 级 bootstrap；每个 k 的逐格 Δ CI（vs embed0）在 `paired_delta_vs_embed0.csv`，macro 级推断留待预注册复验；
4. **单一家族、单一切分**：CTX-M→TEM/SHV 一个方向、family_era_matched 一个切分；追平点 N 不外推到第二个家族或 time/random 折（原 family 折对照未跑，见遗留）；
5. **leading 集是数据定义的**（k=0 存储值 embed>presence），看扫描前已固定、但仍是 post-hoc 分组，多重比较未校正；
6. rf/xgb 嵌入侧跨机器漂移风险照旧（rescue_decomposition 已知）——本机 k=0 重算已逐位复现存储值（§0），跨机引用需带敏感性注记；
7. **遗留**：原 family 折（未 era 匹配）的同款剂量-反应对照未跑；注入池 Kp 侧 2014 个共携带体因该切分 Kp 格全无 test 行而未使用（评分格全为 Ec，注入 Kp 不进入任何被评分格）。

## 5. 产物与复现

- 重建：`.venv/bin/python experiments/head_start_eval.py`（先 fail-closed 校验存储 headline 与 k=0 重算，任一漂移即 abort，不落盘）；
- `curves.csv` / `summary.csv` / `catchup_points.csv` / `paired_delta_vs_embed0.csv` / `fig_head_start.png` / `provenance.json` 均附 sha256 sidecar；provenance.json 含全部输入哈希、注入池 census、协议参数与 anchor 检查结果。

