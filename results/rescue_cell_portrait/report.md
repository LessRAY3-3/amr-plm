# 救援格画像：V≥2 阈上 49 格，谁翻谁不翻

> **定位（descriptive）**：本报告是对既有 `results/rescue_law_generalization_v2/` 产物的逐格描述性汇总。不训练新模型、不改任何判据、不做新推断检验、不设 gate；所有比例、分桶与秩相关均为描述性数字，小样本（6 个翻盘格）不支撑任何确定性结论。

## 1. 数据与口径

- 单元格全集：`dose_response_cells.csv` 的 69 个 OK 格；按机制闸门 `n_vec_cell ≥ 2` 取 **49 格**（排除 20 个退化格）。
- 其中可信翻盘 **6 格，12.2%**（Wilson 95% CI 5.7%–24.2%），与 v2 报告锚点一致。
- 逐格标注：家族、种×药、presence/embedding AUROC、Δ 及 CI、`n_vec_cell`、测试侧基因组数、era 窗与 year TVD、bla 侧谱系类（AMRFinder `allele_name` 解析）、以及 rf/xgb 次模型读数（v1 臂来自 v1 canonical，v2 新臂来自 canonical v2 回放）。
- 翻盘判据沿用冻结规则：`credible_flip = flip ∧ reportable ∧ ¬train_fragile`，本脚本不重算、不重调。

## 2. 画像主发现

1. **翻盘格的 presence 基线系统地更低**：6 个翻盘格 presence AUROC 中位 0.405（范围 0.087–0.595），43 个不翻格中位 0.594（范围 0.110–1.000）。**6/6 翻盘格的 presence 都不超过 0.595（翻盘侧最大值）**，presence ≥ 0.60 的 21 格中翻盘数为 0。
2. **但 presence 低远不充分**：presence < 0.60 的 28 格中仍只有 6 格翻（21.4%），另 22 格同样 presence 低却不翻。presence 低是翻盘格的共性，不是区分它们的充分条件。
3. **嵌入侧不是越高越好、也非普遍强**：翻盘格 embedding AUROC 中位 0.589（0.506–0.922），其中 1 格仅 0.506；不翻格 embedding 最高 1.000。因此区分翻/不翻的不是任一通道的绝对水平，而是**两通道的相对排序**（Δ = embedding − presence）。
4. **翻盘集中但不由单一药物/家族决定**：非 bla 仅 1/26 格翻，bla 5/23 格翻；5 个 bla 翻盘全部落在 E. coli，K. pneumoniae 的 bla 格（4 个）0 翻。药物侧 pip-tazo 4 格中 2 翻（唯一 >1 翻的药物），其余翻盘分散在 aztreonam / cefotaxime / ceftazidime / tobramycin 各 1 格。
5. **谱系构成给出一个弱信号**：bla 侧 5 个翻盘格中 4 个的测试侧等位以 broad-spectrum（SHV-1/TEM-1 型近 WT）为主（share 0.76–0.96），其余是纯 ESBL CTX-M 臂。即翻盘更像发生在“家族已留出、但测试侧等位接近 WT”的格——与 B4b.2 “近 WT 但功能已变”的谱系观察同向，但 K. pneumoniae 的 SHV broad 格并不翻，故谱系单独不区分。
6. **可辨识性（样本量）是第二道闸**：Δ>0 有 20/49 格，CI 过零只剩 9/49，再过冻结的 reportable/train_fragile 规则剩 6/49。翻盘格测试侧中位 n=210，不翻格 83；3 个 CI 过零但未计入可信翻盘的格中 1 个 train_fragile、2 个 not_reportable。
7. **`n_vec_cell` 在阈上不区分翻/不翻**：翻盘格中位 6.5（范围 2–21），不翻格中位 4.0（2–48）；与 v2 的 ρ≈0.02 一致，画像不再重复该结论。

## 3. 6 个翻盘格逐格

(descriptive；`Δ` 与 CI 为 logreg 主模型)
| 家族 | 谱系 | 种 | 药 | V | n_test | presence | embedding | Δ | ΔCI | 驱动 | 翻盘模型数 | era 窗 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| CTX-M | ESBL | Escherichia coli | piperacillin/tazobactam | 11 | 302 | 0.087 | 0.631 | 0.544 | [0.169, 0.903] | presence_led | 3 | 2003–2017 |
| SHV | broad_spectrum | Escherichia coli | cefotaxime | 3 | 100 | 0.554 | 0.833 | 0.279 | [0.096, 0.442] | embedding_led | 2 | 2000–2019 |
| SHV | broad_spectrum | Escherichia coli | ceftazidime | 3 | 100 | 0.595 | 0.922 | 0.327 | [0.218, 0.428] | embedding_led | 3 | 2000–2019 |
| TEM | broad_spectrum | Escherichia coli | aztreonam | 10 | 377 | 0.274 | 0.532 | 0.258 | [0.122, 0.348] | presence_led | 2 | 2000–2020 |
| TEM | broad_spectrum | Escherichia coli | piperacillin/tazobactam | 21 | 1980 | 0.438 | 0.547 | 0.109 | [0.048, 0.170] | presence_led | 2 | 2000–2020 |
| aac(3)-IIe | n_a_nonbla | Klebsiella pneumoniae | tobramycin | 2 | 118 | 0.373 | 0.506 | 0.134 | [0.020, 0.242] | presence_led | 1 | 2006–2018 |

### 3.1 两通道分解：Δ 是 presence 塌方还是嵌入抬升？

恒等式 `Δ = (embedding − 0.5) + (0.5 − presence)`。两项谁大记为驱动侧（descriptive，不是因果归因）。

| 家族 | 药 | presence | embedding | presence 短板 | embedding 超出 | 驱动 |
|---|---|---|---|---|---|---|
| CTX-M | piperacillin/tazobactam | 0.087 | 0.631 | +0.413 | +0.131 | presence_led |
| SHV | cefotaxime | 0.554 | 0.833 | -0.054 | +0.333 | embedding_led |
| SHV | ceftazidime | 0.595 | 0.922 | -0.095 | +0.422 | embedding_led |
| TEM | aztreonam | 0.274 | 0.532 | +0.226 | +0.032 | presence_led |
| TEM | piperacillin/tazobactam | 0.438 | 0.547 | +0.062 | +0.047 | presence_led |
| aac(3)-IIe | tobramycin | 0.373 | 0.506 | +0.127 | +0.006 | presence_led |

- 6 个翻盘格平均：presence 短板 **+0.113**、embedding 超出 **+0.162**（中位 +0.095 / +0.089）；**4/6 为 presence 主导**，2/6 为 embedding 主导。均值受单个 presence 大塌方格（pip-tazo/CTX-M，短板 +0.413）拉动，故均值上 embedding 项更大而逐格计数上 presence 主导更多。
- SHV × E. coli 的 cefotaxime/ceftazidime 两格是 embedding 主导：presence 本身接近随机（0.554/0.595），是嵌入通道把 AUROC 抬到 0.83/0.92。其余 4 格主要是 presence 塌方（presence 0.087–0.438）。

## 4. 阈上 49 格的分层（descriptive；翻盘格也在分层内）

### 4.1 按 presence 基线强度
| presence 桶 | 格数 | Δ>0 | CI>0 | 可信翻 | 翻盘率 | Wilson 95% | embedding 中位 |
|---|---|---|---|---|---|---|---|
| <0.40 | 7 | 5 | 5 | 3 | 42.9% | 15.8%–75.0% | 0.506 |
| 0.40-0.60 | 21 | 14 | 4 | 3 | 14.3% | 5.0%–34.6% | 0.521 |
| 0.60-0.80 | 12 | 1 | 0 | 0 | 0.0% | 0.0%–24.2% | 0.479 |
| >=0.80 | 9 | 0 | 0 | 0 | 0.0% | 0.0%–29.9% | 0.492 |

### 4.2 按域 / 药物类别 / 家族
**域**

| 域 | 格数 | 可信翻 | 翻盘率 | presence 中位 | Δ 中位 |
|---|---|---|---|---|---|
| bla | 23 | 5 | 21.7% | 0.567 | -0.115 |
| nonbla | 26 | 1 | 3.9% | 0.577 | -0.113 |

**药物类别**

| 药物类别 | 格数 | 可信翻 | 翻盘率 | presence 中位 | Δ 中位 |
|---|---|---|---|---|---|
| cephalosporin_3g | 10 | 2 | 20.0% | 0.606 | -0.179 |
| penicillin+inhibitor | 4 | 2 | 50.0% | 0.433 | 0.127 |
| aminoglycoside | 16 | 1 | 6.2% | 0.562 | -0.065 |
| monobactam | 4 | 1 | 25.0% | 0.533 | 0.061 |
| folate_pathway | 10 | 0 | 0.0% | 0.611 | -0.113 |
| carbapenem | 3 | 0 | 0.0% | 0.658 | -0.131 |
| penicillin | 2 | 0 | 0.0% | 0.439 | -0.188 |

**家族**

| 家族 | 格数 | 可信翻 | 翻盘率 | presence 中位 | Δ 中位 |
|---|---|---|---|---|---|
| SHV | 9 | 2 | 22.2% | 0.763 | -0.224 |
| TEM | 7 | 2 | 28.6% | 0.564 | -0.096 |
| CTX-M | 7 | 1 | 14.3% | 0.444 | -0.136 |
| aac(3)-IIe | 3 | 1 | 33.3% | 0.417 | 0.080 |
| aadA2 | 4 | 0 | 0.0% | 0.936 | -0.478 |
| aadA1 | 3 | 0 | 0.0% | 0.548 | 0.073 |
| sul2 | 3 | 0 | 0.0% | 0.481 | 0.066 |
| aac(3)-IId | 2 | 0 | 0.0% | 0.186 | -0.186 |
| aac(6')-Ib | 2 | 0 | 0.0% | 0.675 | -0.065 |
| aadA5 | 2 | 0 | 0.0% | 0.664 | -0.175 |
| dfrA1 | 2 | 0 | 0.0% | 0.547 | -0.022 |
| dfrA14 | 2 | 0 | 0.0% | 0.650 | -0.238 |
| sul1 | 2 | 0 | 0.0% | 0.612 | -0.129 |
| dfrA17 | 1 | 0 | 0.0% | 0.489 | -0.072 |

### 4.3 按多样性与样本量
**n_vec_cell 桶**

| n_vec_cell 桶 | 格数 | 可信翻 | 翻盘率 | presence 中位 | Δ 中位 |
|---|---|---|---|---|---|
| 2 | 11 | 1 | 9.1% | 0.489 | -0.200 |
| 3-5 | 17 | 2 | 11.8% | 0.577 | -0.042 |
| 6-9 | 7 | 0 | 0.0% | 0.499 | 0.073 |
| 10-19 | 7 | 2 | 28.6% | 0.469 | -0.131 |
| 20+ | 7 | 1 | 14.3% | 0.763 | -0.270 |

**n_test 桶**

| n_test 桶 | 格数 | 可信翻 | 翻盘率 | presence 中位 | Δ 中位 |
|---|---|---|---|---|---|
| <50 | 12 | 0 | 0.0% | 0.661 | -0.182 |
| 50-99 | 12 | 0 | 0.0% | 0.514 | -0.051 |
| 100-299 | 13 | 3 | 23.1% | 0.554 | 0.034 |
| 300-999 | 7 | 2 | 28.6% | 0.763 | -0.224 |
| >=1000 | 5 | 1 | 20.0% | 0.617 | -0.115 |

### 4.4 presence × embedding 四象限

| 象限 | 格数 | 可信翻 | 翻盘率 |
|---|---|---|---|
| presence<0.6 & embedding>=0.6 | 7 | 3 | 42.9% |
| presence<0.6 & embedding<0.6 | 21 | 3 | 14.3% |
| presence>=0.6 & embedding>=0.6 | 2 | 0 | 0.0% |
| presence>=0.6 & embedding<0.6 | 19 | 0 | 0.0% |

切点 presence 0.6 / embedding 0.6 是事后显示用整数（descriptive），不是预注册阈值。

## 5. 秩相关（descriptive，B=2000 bootstrap 区间，不作检验）

| x | y | ρ | 95% 区间 | n |
|---|---|---|---|---|
| auroc_presence | delta_auroc | -0.733 | [-0.872, -0.518] | 49 |
| auroc_presence | auroc_embedding | -0.038 | [-0.346, 0.270] | 49 |
| auroc_embedding | delta_auroc | 0.614 | [0.382, 0.789] | 49 |
| n_vec_cell | delta_auroc | 0.024 | [-0.269, 0.311] | 49 |
| n_vec_cell | delta_ci_lo | 0.164 | [-0.115, 0.411] | 49 |
| n_test | delta_auroc | 0.127 | [-0.178, 0.409] | 49 |
| n_test | delta_ci_lo | 0.345 | [0.055, 0.584] | 49 |
| n_test_S | delta_auroc | 0.204 | [-0.066, 0.444] | 49 |
| n_vec_cell | credible_flip | 0.038 | [-0.237, 0.316] | 49 |

注：`presence ↔ Δ` 的负相关部分由恒等式 `Δ = embedding − presence` 带来，信息量有限；更可读的是 `presence ↔ embedding`（≈0）与 `embedding ↔ Δ`（正）：presence 高时 Δ 被压成负，embedding 越能排序 Δ 越大。

## 6. 模型稳健性（49/49 格三模型俱全）

- 三模型格 49 个，logreg-only 格 0 个。v1 臂的 rf/xgb 取自 v1 canonical win4070 表；v2 新臂取自 2026-11-05 的 `rescue_law_generalization_v2_canonical` 回放（该回放的两门均 PASS，14 个 v2 新臂 rf/xgb 全为 not_replicated）。
- 可信翻盘数：logreg 6 / rf 5 / xgb 3；三模型同时翻的格 **2** 个（family_era_matched|Escherichia_coli|piperacillin_tazobactam, family_era_matched_shv|Escherichia_coli|ceftazidime）。
- logreg 独有翻盘：amg_era_matched_aac-3-iie|Klebsiella_pneumoniae|tobramycin——唯一非 bla 救援（tobramycin/aac(3)-IIe）在此列，与 v2 报告“换模型后非 bla 可信翻盘可能为 0”一致。
- 次模型独有翻盘（logreg 不翻）：family_era_matched|Escherichia_coli|ceftazidime (xgb)。

## 7. 定律精细化（供讨论章）

v2 已确立：`V ≥ 2` 是机制级必要、阈上可信翻盘率 12.2% 的低平台、阈值区间 (1,2]。本画像给出阈上“兑现 vs 不兑现”的描述性分层，可写成三联（**全部为事后描述，6 个正例，不得当预注册条件**）：

1. **机制闸**：`V ≥ 2`（已有确定性证明，本画像只作为入选条件）。
2. **presence 侧闸**：本样本 6/6 翻盘格的 presence AUROC ≤ 0.60；presence ≥ 0.60 的 21 格 0 翻。presence 不塌方时，嵌入再强也只能把 Δ 推到 0 附近，凑不出 CI_lo>0。但该闸远不充分（同层 22/28 不翻）。
3. **可辨识性闸**：Δ>0 的 20 格中仅 9 格 CI 过零、6 格过 reportable/train_fragile；翻盘格集中在测试侧较大的格（中位 n_test 210 vs 83）。因此“翻不翻”同时取决于效应与样本量，而不是第三个生物学变量。

换言之，**阈上平台不是“随机 12%”**：不翻格里有相当一部分是“presence 基线仍然太强”（21 格 presence ≥ 0.60，0 翻）或“方向对但 CI 未过零”（11 格 Δ>0 但 CI 含 0）。真正与翻盘格最接近的对照是 presence 低、Δ>0 但样本不足的格。

与既有观察的接口：
- pip-tazo 是本画像唯一 >1 翻的药物（2/4），其 CTX-M 格 presence 仅 0.087、Δ=0.544，是“presence 塌方型”救援的极端样本。注意这与 A4.1 路由表里的“pip-tazo/logreg 0.724 未回升”不是同一指标（那是路由臂 AUROC），不可直接对照。
- 唯一非 bla 翻盘（tobramycin/aac(3)-IIe）是 presence 主导、embedding 仅 0.506、n_vec=2 的最小格，且为 logreg 独有——它是“闸门刚打开”的边界样本，不宜当作非 bla 域可复制的证据。
- bla 侧 K. pneumoniae 0 翻、E. coli 5 翻：与“种内 presence 词表强度/共携带”有关，但本画像无因果分解，仅作描述。

## 8. 限制

- descriptive only: 6 flips in 49 cells, so every flip-side proportion has a wide Wilson interval (6/49 = 12.2%, 95% CI 5.7-24.2%)
- the 0.60 presence/embedding cuts and the bucket edges are post-hoc display choices, not pre-registered thresholds and not criteria
- no multiplicity correction and no new inferential test; rank correlations are reported with bootstrap intervals only
- all 49 gate cells carry three models (v1 arms: v1 canonical win4070; v2 arms: canonical v2 replay of 2026-11-05, whose two secondary models yield 0 credible flips on the 14 extension arms); no cell was re-fitted
- the cell universe is the frozen v2 dose-response table; cells whose status is not OK or whose n_vec_cell is 1 are outside this portrait by construction
- lineage composition is parsed from AMRFinder allele_name for bla cells only and is a call-count share, not a genome-weighted or fitness-weighted share
- 逐格谱系类来自 AMRFinder 注释字符串的粗分类，`other/unclassified` 未单列（见 `lineage_other_share`）；非 bla 格无 bla 谱系概念。
- era 窗为臂级（不是格级独立匹配）；year TVD 由冻结 split 表按同一 TVD 定义重算，并与已发布 era 质量表逐臂核对一致。

## 9. 产物

| 文件 | 内容 |
|---|---|
| `cells_annotated.csv` | 49 个阈上格全列标注（outcome、两通道、家族、谱系、era、样本量、次模型） |
| `bucket_stats.csv` | 13 个分区的翻盘率/威尔逊区间/中位数（descriptive） |
| `portrait_stats.json` | 全部分布、阶梯、四象限、秩相关、分解、稳健性 |
| `fig_rescue_cell_portrait.png` | 两通道散点 + presence/样本量分桶翻盘率 |
| `provenance.json` | 输入/输出 sha256、锚点核对、运行参数 |

每个产物均带 `.sha256` sidecar；本脚本不写任何既有 results 目录。

---

生成：`experiments/rescue_cell_portrait.py`，2026-11-04T16:31:12+00:00；输入 dose 表 sha256 `60be470cb8aec8ba…`。
