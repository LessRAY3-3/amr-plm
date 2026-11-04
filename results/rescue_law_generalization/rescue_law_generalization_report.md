# 救援规律的泛化验证：把 era-matched 家族留出推出 β-内酰胺酶空间

> **canonical 对账（2026-11-04）**：本目录数字为 **m4 本地代跑原值**（rf 含跨机漂移），逐字未改写；win4070 canonical 复跑读数见 `results/rescue_law_generalization_canonical/`，逐格差异见 `results/rf_canonical_v20261104/`（`RECONCILE_H2H3.md`、`diff_*.csv`、`reconcile_summary.json`）。

生成时间：2026-11-03 17:44:01（UTC）  
产物目录：`results/rescue_law_generalization/`  
管线：`scripts/37_nonbla_amr_calls.py` → `scripts/38_nonbla_space.py` → `scripts/39_nonbla_embeddings.py` → `scripts/40_nonbla_holdout_splits.py` → `experiments/rescue_law_generalization_eval.py`  
评测协议：`experiments/21_g2_paired_delta.py` 的 cell 计算被**逐字复用**；flip / reportable / train_fragile / credible_flip 与臂级复现判定复用 `experiments/multi_family_holdout_eval.py` 与 `experiments/era_matched_eval.py` 的同一实现（无第二套判据）。

## 0. 一页结论

- **判断：这条规律不是普适原理，而是条件性成立。** 救援只在“被留出的家族内部仍保有可观序列多样性”时兑现——
  本轮证据支持这是**必要**条件（多样性最低的符号嵌入直接退化），但不支持它是**充分**条件（见第 6 节）。
  三个被引用的 bla 臂，其被留出家族各有 40–80 个不同观测等位；本次五个非 bla 臂的留出符号只有 1–52 个不同观测蛋白，145 个可嵌入符号的中位数是 **1**。
- **臂级判定：5 个新臂中 1 个复现**（`amg_era_matched_aac-3-iie`，留出符号 `aac(3)-IIe`），其余 4 个 `not_replicated`。
  logreg 主口径的 30 个非 bla 格里，Δ 的 95% CI 整体在 0 以下的共 6 格，分布：`fq_era_matched_qnrs1` 3 格、`sul_dfr_era_matched_dfra14` 2 格、`sul_dfr_era_matched_sul1` 1 格。
- **对照没有失效：** 同一实现、同一判据下，被引用的三个 bla 臂全部 replicated
  （按臂依次：7 OK / 2 flips / 1 credible；9 OK / 2 flips / 2 credible；9 OK / 2 flips / 2 credible）。
  所以“非 bla 不复现”不是判据被改写或管线退化造成的。
- **最强负面对照在 `fq_era_matched_qnrs1`：** 留出符号只有 1 个不同观测蛋白，
  测试侧嵌入退化为同一个向量，AUROC 恒为 0.500；
  而 presence 在同类格上是 0.906–0.980。
- **主口径：** 3 seed × 分层 logistic 回归 + paired grouped bootstrap（genome 为单位，B=10,000）。
  rf / xgb 的本地数字为 m4 本地值，**2026-11-04 已由 win4070 canonical 复跑取代**（`results/rescue_law_generalization_canonical/`，逐格对账见 `results/rf_canonical_v20261104/`），聚合判断仍以 logreg 为准。

## 1. 阶段 A：可行性盘点（先确认非 bla 空间能不能做这种留出）

重聚合 AMRFinder 输出：共 247,381 行位点级调用，按 call_kind 分别为 bla_protein 43,256、acquired_amr_protein 144,756、chromosomal_point 58,688、bla_promoter_point 681。
交叉核对 cross_check.json：ok=True，与 audit_v3 的分组行数逐项一致。
提取蛋白序列：45,306 个 loci 入选，45,302 个成功提取（4 个排除），覆盖 8,397 个基因组；去重后 801 条不同蛋白序列。
标签行（genome x drug）：sul_dfr 9,756 -> 可提取子集 5,523、amg 21,270 -> 可提取子集 13,311、fq 15,106 -> 可提取子集 6,934。
嵌入成本：去重后 801 条不同蛋白序列送入 biohub/ESMC-600M，在 win4070 上单次 run 实测 48 秒完成（含模型加载）。

按“留出整个符号家族 + 与 bla 臂同款的 era 匹配与体量约束”扫描三个药物空间，得到可行性矩阵
（每格 = 留出符号 × 药物 × 物种，要求测试侧两类标签都够、且训练侧能撑住分层切分）：

| drug space | candidate symbols | cells (symbol x drug x species) | feasible cells | symbols with >=1 feasible cell |
|---|---|---|---|---|
| amg | 13 | 78 | 15 | 8 |
| fq | 6 | 36 | 8 | 4 |
| sul_dfr | 10 | 60 | 12 | 7 |
| TOTAL | 28 | 174 | 35 | 18 |

结论：35/174 格可行，覆盖 19 个“空间 x 符号”组合（去重后 18 个符号名）。据此冻结 5 个臂（每个空间至少 1 个）。
其中 5 个冻结符号（aac(3)-IIe、dfrA14、qnrS1、sul1、sul2）占 12 个可行格，其余 23 个可行格属于未跑臂的 13 个符号。

## 2. 阶段 B：五个臂的设计（与 bla 实验的类比与差异）

保持不变的：同一套 21 号 cell 计算实现；3 seed；
paired grouped bootstrap B=10,000（按 genome 抽样）；
基线是 presence 词表，对照特征是冻结的 ESMC-600M 蛋白嵌入；
flip / reportable / train_fragile / credible_flip 与臂级复现判定
全部复用 multi_family 与 era_matched 的同一实现（不另写判据）。

表 1：五个臂的切分设计（train/test 行数取自 availability_*.json）：
| arm | space | holdout symbol | train rows | test rows | era window | year TVD | pure-carrier genomes | distinct obs. proteins |
|---|---|---|---|---|---|---|---|---|
| amg_era_matched_aac-3-iie | amg | aac(3)-IIe | 1894 | 511 | 2006-2018 | 0.000 | 211 | 12 |
| fq_era_matched_qnrs1 | fq | qnrS1 | 1134 | 201 | 2004-2021 | 0.026 | 159 | 1 |
| sul_dfr_era_matched_dfra14 | sul_dfr | dfrA14 | 1246 | 248 | 2003-2017 | 0.000 | 250 | 6 |
| sul_dfr_era_matched_sul1 | sul_dfr | sul1 | 1273 | 232 | 1999-2021 | 0.043 | 236 | 52 |
| sul_dfr_era_matched_sul2 | sul_dfr | sul2 | 1354 | 345 | 1998-2021 | 0.149 | 364 | 22 |

表 2：留出符号在训练词表里彻底缺席（novelty census），五臂一致：
| arm | test carries held | test has any OOV | held is only in-space gene | test rows w/o features | train vocab keys | median known-key share | median out-of-space genes/genome |
|---|---|---|---|---|---|---|---|
| amg_era_matched_aac-3-iie | 1.00 | 1.00 | 1.00 | 0.00 | 345 | 0.909 | 4.0 |
| fq_era_matched_qnrs1 | 1.00 | 1.00 | 1.00 | 0.00 | 260 | 0.833 | 6.0 |
| sul_dfr_era_matched_dfra14 | 1.00 | 1.00 | 1.00 | 0.00 | 361 | 0.909 | 4.0 |
| sul_dfr_era_matched_sul1 | 1.00 | 1.00 | 1.00 | 0.00 | 318 | 0.714 | 3.0 |
| sul_dfr_era_matched_sul2 | 1.00 | 1.00 | 1.00 | 0.00 | 403 | 0.750 | 3.0 |


### 2.1 必须承认的差异（决定类比的强度）

1. 家族粒度不同。bla 臂留的是等位基因家族（一个基因内几十到上百个等位）。
   非 bla 空间只有符号级标签，没有等位目录，也没有对应的 DMS 数据，
   所以这里留出的其实是“一个符号当作一个家族”。
2. 域内序列变异的量级差得多（见第 5 节诊断表）。
   五个留出符号的不同观测蛋白数是 1–52；145 个可嵌入符号的中位数是 1；
   bla 三个被引用家族是 40–80。
3. presence 基线的口径更强、也更保守。这里的 presence 不只有“是否携带该耐药基因”，
   还包含全部非 bla 的获得性耐药基因调用，以及染色体点突变调用，
   即基线看到的信息比 bla 臂更多，留给嵌入“翻盘”的空间更小。
4. 机制不对称。非 bla 空间没有启动子点突变这类顺式调控通道，
   所以 bla 臂上“启动子 + 家族新颖性”的双通道解释在这里无法平移过来。

## 3. 阶段 B：逐臂读数（logreg 主口径，B=10,000）

每格给出：训练/测试行数、测试侧两类标签数、presence AUROC、嵌入 AUROC、
Δ=嵌入−presence 及其 95% CI、状态位、以及三个判定标记
（flip / reportable / credible_flip）。

### 3.1 sul_dfr_era_matched_sul2（留出 sul2）

| species | drug | n_tr | n_te | R/S | presence AUROC | embedding AUROC | delta | 95% CI | status | flip | reportable | train fragile | credible flip |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| Escherichia coli | sulfamethoxazole | 37 | 9 | 6/3 | 0.833 | 0.417 | -0.417 | -0.750 to 0.000 | OK | False | False | False | False |
| Escherichia coli | trimethoprim | 217 | 57 | 5/52 | 0.481 | 0.592 | 0.112 | -0.040 to 0.272 | OK | False | True | False | False |
| Escherichia coli | trimethoprim/sulfamethoxazole | 570 | 252 | 17/235 | 0.419 | 0.486 | 0.066 | -0.111 to 0.247 | OK | False | True | False | False |
| Klebsiella pneumoniae | sulfamethoxazole | 0 | 0 | 0/0 | n/a | n/a | n/a | n/a to n/a | UNAVAILABLE_CLASS_COUNTS | False | False | True | False |
| Klebsiella pneumoniae | trimethoprim | 28 | 5 | 1/4 | 0.000 | 0.500 | 0.500 | 0.500 to 0.500 | OK | True | False | True | False |
| Klebsiella pneumoniae | trimethoprim/sulfamethoxazole | 502 | 22 | 13/9 | 0.568 | 0.500 | -0.068 | -0.326 to 0.192 | OK | False | True | False | False |

### 3.2 sul_dfr_era_matched_sul1（留出 sul1）

| species | drug | n_tr | n_te | R/S | presence AUROC | embedding AUROC | delta | 95% CI | status | flip | reportable | train fragile | credible flip |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| Escherichia coli | sulfamethoxazole | 94 | 1 | 1/0 | n/a | n/a | n/a | n/a to n/a | SINGLE_CLASS_TEST | False | False | False | False |
| Escherichia coli | trimethoprim | 241 | 24 | 0/24 | n/a | n/a | n/a | n/a to n/a | SINGLE_CLASS_TEST | False | False | False | False |
| Escherichia coli | trimethoprim/sulfamethoxazole | 729 | 115 | 9/106 | 0.577 | 0.505 | -0.072 | -0.279 to 0.149 | OK | False | True | False | False |
| Klebsiella pneumoniae | sulfamethoxazole | 0 | 0 | 0/0 | n/a | n/a | n/a | n/a to n/a | UNAVAILABLE_CLASS_COUNTS | False | False | True | False |
| Klebsiella pneumoniae | trimethoprim | 0 | 2 | 0/2 | n/a | n/a | n/a | n/a to n/a | UNAVAILABLE_CLASS_COUNTS | False | False | True | False |
| Klebsiella pneumoniae | trimethoprim/sulfamethoxazole | 209 | 90 | 29/61 | 0.647 | 0.462 | -0.185 | -0.340 to -0.023 | OK | False | True | False | False |

### 3.3 sul_dfr_era_matched_dfra14（留出 dfrA14）

| species | drug | n_tr | n_te | R/S | presence AUROC | embedding AUROC | delta | 95% CI | status | flip | reportable | train fragile | credible flip |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| Escherichia coli | sulfamethoxazole | 23 | 1 | 0/1 | n/a | n/a | n/a | n/a to n/a | SINGLE_CLASS_TEST | False | False | True | False |
| Escherichia coli | trimethoprim | 121 | 10 | 9/1 | 0.500 | 0.500 | 0.000 | -0.333 to 0.312 | OK | False | False | False | False |
| Escherichia coli | trimethoprim/sulfamethoxazole | 635 | 20 | 14/6 | 0.655 | 0.333 | -0.321 | -0.625 to -0.018 | OK | False | True | False | False |
| Klebsiella pneumoniae | sulfamethoxazole | 0 | 0 | 0/0 | n/a | n/a | n/a | n/a to n/a | UNAVAILABLE_CLASS_COUNTS | False | False | True | False |
| Klebsiella pneumoniae | trimethoprim | 3 | 4 | 4/0 | n/a | n/a | n/a | n/a to n/a | UNAVAILABLE_CLASS_COUNTS | False | False | True | False |
| Klebsiella pneumoniae | trimethoprim/sulfamethoxazole | 464 | 213 | 172/41 | 0.645 | 0.491 | -0.154 | -0.264 to -0.041 | OK | False | True | False | False |

### 3.4 amg_era_matched_aac-3-iie（留出 aac(3)-IIe）

| species | drug | n_tr | n_te | R/S | presence AUROC | embedding AUROC | delta | 95% CI | status | flip | reportable | train fragile | credible flip |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| Escherichia coli | amikacin | 112 | 0 | 0/0 | n/a | n/a | n/a | n/a to n/a | UNAVAILABLE_CLASS_COUNTS | False | False | False | False |
| Escherichia coli | gentamicin | 539 | 10 | 10/0 | n/a | n/a | n/a | n/a to n/a | SINGLE_CLASS_TEST | False | False | False | False |
| Escherichia coli | tobramycin | 113 | 4 | 4/0 | n/a | n/a | n/a | n/a to n/a | SINGLE_CLASS_TEST | False | False | False | False |
| Klebsiella pneumoniae | amikacin | 339 | 191 | 1/190 | 0.468 | 0.503 | 0.034 | -0.026 to 0.093 | OK | False | False | False | False |
| Klebsiella pneumoniae | gentamicin | 445 | 188 | 187/1 | 0.417 | 0.497 | 0.080 | 0.019 to 0.140 | OK | True | False | False | False |
| Klebsiella pneumoniae | tobramycin | 346 | 118 | 39/79 | 0.373 | 0.506 | 0.134 | 0.020 to 0.242 | OK | True | True | False | True |

### 3.5 fq_era_matched_qnrs1（留出 qnrS1）

| species | drug | n_tr | n_te | R/S | presence AUROC | embedding AUROC | delta | 95% CI | status | flip | reportable | train fragile | credible flip |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| Escherichia coli | ciprofloxacin | 306 | 147 | 59/88 | 0.943 | 0.500 | -0.443 | -0.484 to -0.388 | OK | False | True | False | False |
| Escherichia coli | levofloxacin | 67 | 27 | 12/15 | 0.906 | 0.500 | -0.406 | -0.500 to -0.214 | OK | False | True | False | False |
| Escherichia coli | nalidixic acid | 37 | 23 | 17/6 | 0.980 | 0.500 | -0.480 | -0.500 to -0.408 | OK | False | True | False | False |
| Klebsiella pneumoniae | ciprofloxacin | 438 | 2 | 1/1 | 0.000 | 0.500 | 0.500 | 0.500 to 0.500 | OK | True | False | False | False |
| Klebsiella pneumoniae | levofloxacin | 258 | 2 | 0/2 | n/a | n/a | n/a | n/a to n/a | SINGLE_CLASS_TEST | False | False | False | False |
| Klebsiella pneumoniae | nalidixic acid | 28 | 0 | 0/0 | n/a | n/a | n/a | n/a to n/a | UNAVAILABLE_CLASS_COUNTS | False | False | True | False |

## 4. 臂级复现判定：新五臂与 cited bla 三臂并列

判定口径与 multi_family 实验一致：臂内“翻转且可报告且可信”的格 ≥1 → `replicated`。
表 3：logreg 主口径，8 个臂（前 3 个为引用值，后 5 个为本轮新跑）。

| arm | domain | holdout family | cells | OK | flips | credible flips | arm verdict |
|---|---|---|---|---|---|---|---|
| family_era_matched | bla (cited) | CTX-M | 22 | 7 | 2 | 1 | replicated |
| family_era_matched_shv | bla (cited) | SHV | 22 | 9 | 2 | 2 | replicated |
| family_era_matched_tem | bla (cited) | TEM | 22 | 9 | 2 | 2 | replicated |
| amg_era_matched_aac-3-iie | non-bla (new) | aac(3)-IIe | 6 | 3 | 2 | 1 | replicated |
| fq_era_matched_qnrs1 | non-bla (new) | qnrS1 | 6 | 4 | 1 | 0 | not_replicated |
| sul_dfr_era_matched_dfra14 | non-bla (new) | dfrA14 | 6 | 3 | 0 | 0 | not_replicated |
| sul_dfr_era_matched_sul1 | non-bla (new) | sul1 | 6 | 2 | 0 | 0 | not_replicated |
| sul_dfr_era_matched_sul2 | non-bla (new) | sul2 | 6 | 5 | 1 | 0 | not_replicated |

要点：

- `amg_era_matched_aac-3-iie`：最大 Δ Klebsiella pneumoniae x tobramycin：0.373 -> 0.506，Δ=0.134，CI [0.020, 0.242]，n_test=118（R39/S79），标记 flip/reportable/credible_flip；最小 Δ Klebsiella pneumoniae x amikacin：0.468 -> 0.503，Δ=0.034，CI [-0.026, 0.093]，n_test=191（R1/S190），标记 无；credible_flip: Klebsiella pneumoniae x tobramycin，Δ=0.134，CI [0.020, 0.242]。
- `amg_era_matched_aac-3-iie` 另有正向但不可报告的格：Klebsiella pneumoniae x gentamicin：Δ=0.080，CI [0.019, 0.140]，n_test=188（R187/S1）；Klebsiella pneumoniae x amikacin：Δ=0.034，CI [-0.026, 0.093]，n_test=191（R1/S190）。
- `sul_dfr_era_matched_sul2`：最大 Δ Klebsiella pneumoniae x trimethoprim：0.000 -> 0.500，Δ=0.500，CI [0.500, 0.500]，n_test=5（R1/S4），标记 flip/train_fragile；最小 Δ Escherichia coli x sulfamethoxazole：0.833 -> 0.417，Δ=-0.417，CI [-0.750, 0.000]，n_test=9（R6/S3），标记 无。
- `sul_dfr_era_matched_sul1`：最大 Δ Escherichia coli x trimethoprim/sulfamethoxazole：0.577 -> 0.505，Δ=-0.072，CI [-0.279, 0.149]，n_test=115（R9/S106），标记 reportable；最小 Δ Klebsiella pneumoniae x trimethoprim/sulfamethoxazole：0.647 -> 0.462，Δ=-0.185，CI [-0.340, -0.023]，n_test=90（R29/S61），标记 reportable。
- `sul_dfr_era_matched_dfra14`：最大 Δ Escherichia coli x trimethoprim：0.500 -> 0.500，Δ=0.000，CI [-0.333, 0.312]，n_test=10（R9/S1），标记 无；最小 Δ Escherichia coli x trimethoprim/sulfamethoxazole：0.655 -> 0.333，Δ=-0.321，CI [-0.625, -0.018]，n_test=20（R14/S6），标记 reportable。
- `fq_era_matched_qnrs1`：最大 Δ Klebsiella pneumoniae x ciprofloxacin：0.000 -> 0.500，Δ=0.500，CI [0.500, 0.500]，n_test=2（R1/S1），标记 flip；最小 Δ Escherichia coli x nalidixic acid：0.980 -> 0.500，Δ=-0.480，CI [-0.500, -0.408]，n_test=23（R17/S6），标记 reportable。
- 引用臂复核（同一实现、同一份输入）：family_era_matched：OK 7，flip 2，credible_flip 1；family_era_matched_shv：OK 9，flip 2，credible_flip 2；family_era_matched_tem：OK 9，flip 2，credible_flip 2。

## 5. 机理诊断：为什么“不复现”，以及为什么这不能算证伪

表 4：留出符号在观测数据里到底有多少种不同蛋白序列（本轮提取清单）。

| arm | holdout symbol | distinct obs. proteins (all loci) | distinct obs. proteins on test genomes | test genomes |
|---|---|---|---|---|
| amg_era_matched_aac-3-iie | aac(3)-IIe | 12 | 4 | 205 |
| fq_era_matched_qnrs1 | qnrS1 | 1 | 1 | 154 |
| sul_dfr_era_matched_dfra14 | dfrA14 | 6 | 3 | 243 |
| sul_dfr_era_matched_sul1 | sul1 | 52 | 9 | 230 |
| sul_dfr_era_matched_sul2 | sul2 | 22 | 7 | 333 |

表 5：同口径下 bla 三个被引用家族的“家族内多样性”。

| bla family (cited arms) | distinct observed alleles | non-bla comparison | feature-eligible bla_protein rows |
|---|---|---|---|
| CTX-M | 47 | median of non-bla symbols: 1 | 8780 |
| SHV | 80 | median of non-bla symbols: 1 | 9718 |
| TEM | 40 | median of non-bla symbols: 1 | 9981 |

解读：

- 五个留出符号的不同观测蛋白数降序：`sul_dfr_era_matched_sul1` 52、`sul_dfr_era_matched_sul2` 22、`amg_era_matched_aac-3-iie` 12、`sul_dfr_era_matched_dfra14` 6、`fq_era_matched_qnrs1` 1；复现的 `amg_era_matched_aac-3-iie` 排第 3。
- 救援要成立，嵌入必须在“留出家族内部”还认得出差异。bla 臂的被留出家族内部有 40–80 种观测等位，
  嵌入空间里家族内仍有结构；本轮五个符号里最高的一个也只有 52 种，且多数格子的测试基因组只覆盖到其中 1–9 种。
- CI 整体在 0 以下的格按臂列出 —— `fq / qnrs1`：Escherichia coli x nalidixic acid Δ=-0.480，CI [-0.500, -0.408]，n_test=23；Escherichia coli x ciprofloxacin Δ=-0.443，CI [-0.484, -0.388]，n_test=147；Escherichia coli x levofloxacin Δ=-0.406，CI [-0.500, -0.214]，n_test=27 ｜ `sul_dfr / dfra14`：Escherichia coli x trimethoprim/sulfamethoxazole Δ=-0.321，CI [-0.625, -0.018]，n_test=20；Klebsiella pneumoniae x trimethoprim/sulfamethoxazole Δ=-0.154，CI [-0.264, -0.041]，n_test=213 ｜ `sul_dfr / sul1`：Klebsiella pneumoniae x trimethoprim/sulfamethoxazole Δ=-0.185，CI [-0.340, -0.023]，n_test=90。
- fq_era_matched_qnrs1 的留出符号只有 1 条不同观测蛋白，测试基因组全部映射到同一个嵌入向量，因此模型无法区分正负样本，所有 OK 格的嵌入 AUROC 恰为 0.500；同期 presence 值为 0.943, 0.906, 0.980, 0.000。
- 反向解读同样重要：`sul_dfr_era_matched_sul1` 的域内变异是五臂里最多的（52 条观测蛋白），但它仍判 not_replicated，且出现 CI 整体在 0 以下的格（见上一条按臂列表）。所以“家族内还有变异”不能单独保证救援，嵌入在测试样本量小的格上是净损失；反过来它也说明本轮的负向结果不是“留出符号完全无变异”这一种情形能解释的。
- 同时，这五个臂也不能被当成“规律被证伪”的证据：
  它们检验的是“符号级新颖性 + 家族内几乎无变异”的组合，
  而不是 bla 臂检验的“家族级新颖性 + 家族内大量等位变异”。
  真正与 bla 同构的非 bla 实验需要等位级标签（本轮没有：既无等位目录，也无对应 DMS）。

## 6. 判断：普适原理，还是 bla 空间特异？

- **在现有证据下：不作为普适原理成立。** 五条臂里只有 `amg_era_matched_aac-3-iie` 走到与 bla 臂同一判定线（1/5），
  它恰好也是留出符号带有可观域内变异的那一类（3/5，见第 5 节排序）。
  logreg 主口径的 30 个非 bla 格里，Δ 的 95% CI 整体在 0 以下的共 6 格，分布：`fq_era_matched_qnrs1` 3 格、`sul_dfr_era_matched_dfra14` 2 格、`sul_dfr_era_matched_sul1` 1 格。
  多样性最高的 `sul_dfr_era_matched_sul1`（52 条不同观测蛋白）判 `not_replicated`，且其中 1 格 CI 整体在 0 以下；多样性最低的 `fq_era_matched_qnrs1`（1 条）嵌入退化为常向量。所以本轮证据只支持“家族内仍有变异是救援的必要条件”，不支持它是充分条件——变异多不等于能翻盘，还要看测试侧两类标签的体量与符号内的实际结构。
- 因此更准确的说法是：
  **“家族新颖性触发救援”要补一个必要前提——被留出的家族内部必须仍有可用变异；
  而这个前提并不充分。** bla 空间之所以能兑现，是因为它的家族内多样性极高（40–80 等位），
  本轮的非 bla 符号达不到那个量级；但即使到了本轮最高的 52 条（`sul_dfr_era_matched_sul1`），
  也只是把结果推向负向而不是翻盘，说明单靠“多样性”这一个变量不能预测救援。
  把这理解为“普适原理被限定在高多样性空间”比“bla 特异”更保守、也更贴近本轮数据。
- **因此：本轮结论不构成对原规律的否证，而是划出它的适用边界。**
  原规律（在 bla 空间）依旧成立；把它写成一般性原理是不被本轮数据支持的。

## 7. 口径、红线与限制声明

- 本实验不是预注册实验。
- 未对多重比较做额外校正（判读请看效应量与 95% CI，不看 p 值门限）。
- 判定线沿用既有实现，本轮没有第二套判据：
  flip / reportable / train_fragile / credible_flip 与臂级复现判定
  来自 multi_family 与 era_matched 的同一段代码。
- 统计口径：3 seed；paired grouped bootstrap B=10,000，抽样单位为 genome。
- presence 词表口径比 bla 臂更强、也更保守：
  除“是否携带该获得性耐药基因”外，
  还包含全部非 bla 的获得性耐药基因调用与染色体点突变调用。
  基线看到的信息更多，留给嵌入翻盘的空间更小。
- D179Y 与 Ω-loop 红线本轮不触发：
  该红线约束的是 bla 等位级训练数据的构造方式；
  本轮留出的对象是非 bla 基因与染色体点突变调用，
  不涉及 bla 等位的选择或改写，因此不构成冲突。
- 写入范围：所有产物都落在 results/rescue_law_generalization/ 下；
  既有 splits 与 results 目录未被改动；data/processed/audit_v3 全程只读；
  未执行 git commit / push；未写 experiments/LOG.md。
- rf 与 xgb 的数字为 m4 本地跑通值，**已由 win4070 canonical 复跑取代**（2026-11-04，见
  `results/rescue_law_generalization_canonical/`）；
  聚合与判读以 logreg 为主口径。

## 8. 产物清单与复现

产物（sha256 前 12 位；每个文件同目录有 .sha256 sidecar）：

| path | sha256[:12] | bytes |
|---|---|---|
| gene_inventory_nonbla.csv | b823338b48bd | 56,051,036 |
| feasibility_matrix.csv | 7486e30f170a | 14,267 |
| cross_check.json | a873b7099d15 | 1,170 |
| paired_delta_nonbla.csv | bbab23db1f64 | 19,641 |
| paired_delta_nonbla.json | ebd2f17ddf6c | 9,806 |
| cross_domain_replication.csv | a16de8808607 | 80,327 |
| era_matching_quality_nonbla.csv | a82f4f526662 | 686 |
| novelty_census_nonbla.json | 832a5e3e2ee1 | 6,300 |
| provenance_generalization.json | 9d1e92ca3f1e | 38,876 |
| labels_sul_dfr_extractable_genome_drug.csv | 31de8815ea99 | 480,233 |
| labels_amg_extractable_genome_drug.csv | 88a3b57dafc9 | 1,130,415 |
| labels_fq_extractable_genome_drug.csv | dec37b60dc64 | 540,947 |
| embeddings/esmc600m_nonbla_protein.npz | f3fb02138d7f | 3,897,674 |
| embeddings/genome_features_nonbla_amg_esmc600m.npz | b3976a5b53f5 | 64,217,920 |
| embeddings/genome_features_nonbla_sul_dfr_esmc600m.npz | e25f4654bc17 | 47,955,113 |
| embeddings/genome_features_nonbla_fq_esmc600m.npz | 43ccd8624fd3 | 42,946,851 |
| splits/amg_era_matched_aac-3-iie.npz | 6c78b06dcaf9 | 640,468 |
| splits/fq_era_matched_qnrs1.npz | f65c328fcef6 | 334,372 |
| splits/sul_dfr_era_matched_dfra14.npz | 014fe89257dc | 266,644 |
| splits/sul_dfr_era_matched_sul1.npz | a203cd3f1131 | 266,644 |
| splits/sul_dfr_era_matched_sul2.npz | 90a3238a80e4 | 266,644 |

上表列出的文件都有同目录 `.sha256` sidecar 且校验通过；`work/`、`embeddings/` 下的中间汇总文件（
`dedupe_summary.json`、`pool_summary_*.json`、`*.summary.json`、`provenance_38.json` 等）不单独签名。
本报告本身由 `work/report_generator.py` + `work/report_template.md` 生成，
所有数字与标识符都从上表文件插值，可逐字节重生成。

复现顺序（本地 venv；嵌入补跑在 win4070）：

```bash
# 1) 位点级调用重建（win4070，输入为各基因组的 AMRFinder 报告目录）
.venv/bin/python scripts/37_nonbla_amr_calls.py aggregate --raw-dir <amr_reports_dir> --out <nonbla_calls.tsv>
# 2) 提取观测蛋白 + 清单
.venv/bin/python scripts/37_nonbla_amr_calls.py extract --raw-dir <fna_dir> --calls <nonbla_calls.tsv> ...
# 3) 三个药物空间的标签、可行性矩阵、与 audit_v3 交叉核对
.venv/bin/python scripts/38_nonbla_space.py
# 4) 去重蛋白清单 -> 嵌入（win4070）-> 按 genome x space 池化
.venv/bin/python scripts/39_nonbla_embeddings.py dedupe
.venv/bin/python scripts/39_nonbla_embeddings.py pool --space sul_dfr
# 5) 冻结 era-matched 家族留出切分
.venv/bin/python scripts/40_nonbla_holdout_splits.py --space sul_dfr
# 6) 评测（logreg 主口径；rf/xgb 可选）
.venv/bin/python experiments/rescue_law_generalization_eval.py --models logreg
```

## 9. 遗留事项

- 其余可行符号（13 个符号、23 个可行格，属于 amg / fq / sul_dfr 三个空间）尚未跑臂，
  可用同一管线补齐，用于检验“家族内多样性”与救援幅度的剂量-响应关系。
- 染色体点突变带来的“位点/谱系新颖性”本轮未做：
  它与“家族新颖性”是两种不同新颖性，需要位点级切分而非符号级留出。
- presence_class（按 Subclass 粒度的词表）对照未做，用于检查结论是否对词表粒度敏感。
- “家族内多样性”的直接实验未做：可构造强制留出≥N 种观测序列的符号子集，
  把第 5 节的解释变成可检验的设计变量。
- rf / xgb 的 canonical 复跑（win4070）已于 2026-11-04 完成并交付（`results/rescue_law_generalization_canonical/`）；本目录保留 m4 本地原值。
- 39 号 pool npz 的键名已对齐 20 号契约（ids/embedding + genome_ids/features），
  旧版 pool 的替换记录在 availability_*.json 的 pool_npz_refreshed 字段。
