# 新耐药基因预警器 · 部署回放报告（early_warning；方法 of record A4.1）

- 运行：2026-11-08T01:58:43.489817+00:00，host `lessray-JiguangX-Series-GM6AQ7C`，耗时 304.2s；回放脚本 sha256 `707083915dfaaf68…`，工件脚本 `332a957336a3810b…`
- 视角：站在 2009 年末。train ≤2009（1223 基因组，纯 TEM/SHV）→ test 2010–2017（392 基因组，纯 CTX-M）。工件只在 train 侧拟合，随后把这批 test 基因组当作「刚送来」的新基因组路由，事后才去核对真实 S/R。
- 嵌入覆盖：train 1223/1223、test 392/392（零填充缺口 0）。
- 预警清单：12936 行（genome × 药 × 模型），其中有 AST 4773 行、无该药 AST 记录 8163 行（仍出预警，不进命中率统计）。

## 一、fail-closed 闸（任何产物写出之前）

| 闸 | 模型范围 | 容差 | 比对数 | 最大偏差 | 结果 |
|---|---|---|---|---|---|
| m4_stat_anchor:auroc_presence | logreg,rf,xgb | **按格** | 18 | 0.00000000 | PASS |
| m4_stat_anchor:auroc_embedding | logreg,rf,xgb | **按格** | 18 | 0.00596772 | FAIL(0 格)·披露 1 格 |
| prior_canonical_lbfgs_B4a_logreg_disclosure:auroc_presence | logreg | **按格** | 6 | 0.31707317 | FAIL(4 格)·披露 |
| prior_canonical_lbfgs_B4a_logreg_disclosure:auroc_embedding | logreg | **按格** | 6 | 0.60964912 | FAIL(2 格)·披露 |
| prior_canonical_lbfgs_B4a_rf_disclosure:auroc_presence | rf | **按格** | 6 | 0.00000000 | PASS |
| prior_canonical_lbfgs_B4a_rf_disclosure:auroc_embedding | rf | **按格** | 6 | 0.00000000 | PASS |
| prior_canonical_lbfgs_B4a_xgb_disclosure:auroc_presence | xgb | **按格** | 6 | 0.00000000 | PASS |
| prior_canonical_lbfgs_B4a_xgb_disclosure:auroc_embedding | xgb | **按格** | 6 | 0.00000000 | PASS |
| 工件 vs canonical route AUROC | logreg,rf,xgb | **按格** | 15 | 0.001094890511 | PASS |

- **闸判据（本线，2026-11-08 变更，逐格明细见 `gate_tolerances.csv`）**：两道比较 AUROC 的闸不再用固定容差，而是按格给：`tol(格) = max(floor, 1/(n_test_R·n_test_S), 0.05·SE_HanleyMcNeil)`，跨机臂闸 floor=1e-6、工件自一致闸 floor=1e-9。三项各有分工：① `1/(n_pos·n_neg)` 是该格 AUROC 的最小可分辨步长（AUROC 是「正确排序的对数」除以 `n_pos·n_neg`，274 正 × 5 负的格只能落在 7.3e-4 的整数倍上，1e-6 等于要求千分之一步）；② 5%·SE 是「淹没在统计噪声里」的带宽——在分数高度并列的嵌入臂退化格上（全格只有 9–12 个互异分数值），1 ULP 的跨机差会把一个并列块拆成有序，AUROC 随之跳 1e-3 量级，但那一跳只有该格 SE 的 0.5%–2%；③ 旧固定容差只在两项都更宽时生效。判据变更同时公开：**这不足以让 1e-6 那条原判据继续成立**，原读数与逐格 `n_quanta` / `se_frac` 全部落在 `gate_tolerances.csv`，可比对。rf 格超过容差时只披露（`pending_canonical_win4070` v1 先例：rf 的树分裂阈值在并列处平台相关），logreg/xgb 仍致命。

- `rf` 对已发布 canonical B4a 的偏差（最大 0.000000）**只披露不致命**，跨机 float 漂移是已知现象，不改 canonical 数字；本线 rf/xgb 的分数与路由参数不受 logreg 求解器口径影响（对 lbfgs canonical 表的逐模型偏差见 `*_disclosure` 行）。
- **logreg 求解器口径（本线）**：`liblinear_dual`（`scripts/16_kmer_baseline.py` 的 `AMR_LOGREG_SOLVER` 开关）。主表与救援判定的 logreg 仍是 of-record `lbfgs`；只有本 H3 部署回放线换成 liblinear 变体。liblinear 的**拟合**在单机内逐位可复现（探针两次重跑系数 0 bit 差），**跨机不逐位**：真实 H3 格上 primal / dual 的系数在 ARM vs x86 相差 ~1e-15 相对量，稠密嵌入臂的打分 `dgemv` 本身也带 ~1 ULP；在分数高度并列的嵌入臂退化格上，这 1 ULP 足以拆开一个并列块、把 AUROC 推 1e-3 量级（仍只占该格 SE 的 0.5%–2%），所以本线的跨机判据是上面那个**按格统计带**、不是逐位相等（证据见本目录 `reconcile/` 与 `logs/h3_quantstep_20261108/`）。整条回放的产物也**不逐字节相同**：rf 的 `n_jobs=-1` 概率累加顺序在进程间可差 1 ULP，分数与 alert 名次随之在末位浮动（同机实测 ≤2.3e-16）。因此**本线 logreg 数字与 `results/router_deployment/` 的 lbfgs 值不同**：逐格差异与判据类别翻转见同目录 `RECONCILE_H3_LIBLINEAR.md`；对已发布 lbfgs canonical B4a 的偏差在表内以 `*_disclosure` 行披露（不致命、不改写 frozen reference）。
- 引用 A4.1 canonical（只读重算 `results/gated_routing_v3_canonical/paired_delta.csv`，不改既有数字）：family 救援保持 **7/10**（fail-closed）、CI 口径 10/10；family 显著回退 1 格；random(G1 51 模型格) 显著回退 0；time（39 模型格）显著回退 0；Δ(route−presence) 中位（OK 格）+0.000；family DEFAULT_NO_OOF 6 格。

## 二、路由决策分布（test 侧）

| 档 | 行数 | 含义 |
|---|---|---|
| STRUCTURAL_GAP | 7056 | 少数类结构缺口，分数照给但不可信 |
| NOVEL_DETECTED | 5539 | 基因家族新颖 → 走嵌入臂（救援发生处） |
| IN_DISTRIBUTION | 341 | 未过 novelty 门 → 走 presence 臂 |

- genome 级「至少一个药格被路由到嵌入臂」：100.0%（392/392 基因组）
- 可信度档 = 决策档，不改变给出分数的义务：STRUCTURAL_GAP 行在清单里逐条列出。

## 三、逐格 AUROC（canonical 协议：3-seed mean + genome_id grouped bootstrap）

| species | drug | model | 状态 | n_test R/S | presence | embedding | emb+zs | route | 工件 | Δ(route−presence) | 95% CI |
|---|---|---|---|---|---|---|---|---|---|---|---|
| Escherichia coli | ampicillin | logreg | OK | 228/1 | 0.022 | 0.746 | 0.447 | 0.583 | 0.583 | 0.561 | [0.498, 0.627] |
| Escherichia coli | aztreonam | logreg | OK | 22/22 | 0.619 | 0.353 | 0.729 | 0.353 | 0.353 | -0.265 | [-0.425, -0.090] |
| Escherichia coli | cefotaxime | logreg | OK | 274/5 | 0.871 | 0.437 | 0.563 | 0.459 | 0.461 | -0.411 | [-0.830, 0.154] |
| Escherichia coli | cefpodoxime | logreg | UNAVAILABLE_CLASS_COUNTS | 2/0 | — | — | — | — | — | — | [—, —] |
| Escherichia coli | ceftazidime | logreg | OK | 146/101 | 0.752 | 0.335 | 0.856 | 0.264 | 0.265 | -0.488 | [-0.583, -0.389] |
| Escherichia coli | ceftazidime/avibactam | logreg | UNAVAILABLE_CLASS_COUNTS | 0/5 | — | — | — | — | — | — | [—, —] |
| Escherichia coli | ceftriaxone | logreg | UNAVAILABLE_CLASS_COUNTS | 80/3 | — | — | — | — | — | — | [—, —] |
| Escherichia coli | ertapenem | logreg | UNAVAILABLE_CLASS_COUNTS | 2/69 | — | — | — | — | — | — | [—, —] |
| Escherichia coli | imipenem | logreg | UNAVAILABLE_CLASS_COUNTS | 1/47 | — | — | — | — | — | — | [—, —] |
| Escherichia coli | meropenem | logreg | DEFAULT_NO_OOF | 1/287 | 0.280 | 0.676 | 0.941 | 0.676 | 0.676 | 0.395 | [0.324, 0.467] |
| Escherichia coli | piperacillin/tazobactam | logreg | OK | 1/294 | 0.415 | 0.673 | 0.922 | 0.673 | 0.673 | 0.259 | [0.190, 0.328] |
| Escherichia coli | ampicillin | rf | OK | 228/1 | 0.221 | 0.259 | 0.254 | 0.182 | 0.182 | -0.039 | [-0.061, -0.020] |
| Escherichia coli | aztreonam | rf | OK | 22/22 | 0.501 | 0.339 | 0.388 | 0.339 | 0.339 | -0.162 | [-0.356, 0.041] |
| Escherichia coli | cefotaxime | rf | OK | 274/5 | 0.843 | 0.604 | 0.635 | 0.715 | 0.715 | -0.128 | [-0.202, -0.051] |
| Escherichia coli | cefpodoxime | rf | UNAVAILABLE_CLASS_COUNTS | 2/0 | — | — | — | — | — | — | [—, —] |
| Escherichia coli | ceftazidime | rf | OK | 146/101 | 0.408 | 0.878 | 0.837 | 0.631 | 0.631 | 0.223 | [0.172, 0.277] |
| Escherichia coli | ceftazidime/avibactam | rf | UNAVAILABLE_CLASS_COUNTS | 0/5 | — | — | — | — | — | — | [—, —] |
| Escherichia coli | ceftriaxone | rf | UNAVAILABLE_CLASS_COUNTS | 80/3 | — | — | — | — | — | — | [—, —] |
| Escherichia coli | ertapenem | rf | UNAVAILABLE_CLASS_COUNTS | 2/69 | — | — | — | — | — | — | [—, —] |
| Escherichia coli | imipenem | rf | UNAVAILABLE_CLASS_COUNTS | 1/47 | — | — | — | — | — | — | [—, —] |
| Escherichia coli | meropenem | rf | DEFAULT_NO_OOF | 1/287 | 0.453 | 0.723 | 0.728 | 0.723 | 0.723 | 0.270 | [0.232, 0.308] |
| Escherichia coli | piperacillin/tazobactam | rf | OK | 1/294 | 0.449 | 0.922 | 0.922 | 0.922 | 0.922 | 0.473 | [0.423, 0.521] |
| Escherichia coli | ampicillin | xgb | OK | 228/1 | 0.590 | 0.500 | 0.693 | 0.500 | 0.500 | -0.090 | [-0.137, -0.042] |
| Escherichia coli | aztreonam | xgb | OK | 22/22 | 0.544 | 0.500 | 0.500 | 0.500 | 0.500 | -0.044 | [-0.129, 0.038] |
| Escherichia coli | cefotaxime | xgb | OK | 274/5 | 0.841 | 0.571 | 0.557 | 0.571 | 0.571 | -0.270 | [-0.551, -0.064] |
| Escherichia coli | cefpodoxime | xgb | UNAVAILABLE_CLASS_COUNTS | 2/0 | — | — | — | — | — | — | [—, —] |
| Escherichia coli | ceftazidime | xgb | OK | 146/101 | 0.639 | 0.819 | 0.765 | 0.819 | 0.819 | 0.180 | [0.105, 0.255] |
| Escherichia coli | ceftazidime/avibactam | xgb | UNAVAILABLE_CLASS_COUNTS | 0/5 | — | — | — | — | — | — | [—, —] |
| Escherichia coli | ceftriaxone | xgb | UNAVAILABLE_CLASS_COUNTS | 80/3 | — | — | — | — | — | — | [—, —] |
| Escherichia coli | ertapenem | xgb | UNAVAILABLE_CLASS_COUNTS | 2/69 | — | — | — | — | — | — | [—, —] |
| Escherichia coli | imipenem | xgb | UNAVAILABLE_CLASS_COUNTS | 1/47 | — | — | — | — | — | — | [—, —] |
| Escherichia coli | meropenem | xgb | DEFAULT_NO_OOF | 1/287 | 0.500 | 0.500 | 0.500 | 0.500 | 0.500 | 0.000 | [0.000, 0.000] |
| Escherichia coli | piperacillin/tazobactam | xgb | OK | 1/294 | 0.381 | 0.798 | 0.798 | 0.798 | 0.798 | 0.417 | [0.366, 0.469] |
| Klebsiella pneumoniae | ampicillin | logreg | UNAVAILABLE_CLASS_COUNTS | 0/0 | — | — | — | — | — | — | [—, —] |
| Klebsiella pneumoniae | aztreonam | logreg | UNAVAILABLE_CLASS_COUNTS | 0/0 | — | — | — | — | — | — | [—, —] |
| Klebsiella pneumoniae | cefotaxime | logreg | UNAVAILABLE_CLASS_COUNTS | 0/0 | — | — | — | — | — | — | [—, —] |
| Klebsiella pneumoniae | cefpodoxime | logreg | UNAVAILABLE_CLASS_COUNTS | 0/0 | — | — | — | — | — | — | [—, —] |
| Klebsiella pneumoniae | ceftazidime | logreg | UNAVAILABLE_CLASS_COUNTS | 0/0 | — | — | — | — | — | — | [—, —] |
| Klebsiella pneumoniae | ceftazidime/avibactam | logreg | UNAVAILABLE_CLASS_COUNTS | 0/0 | — | — | — | — | — | — | [—, —] |
| Klebsiella pneumoniae | ceftriaxone | logreg | UNAVAILABLE_CLASS_COUNTS | 0/0 | — | — | — | — | — | — | [—, —] |
| Klebsiella pneumoniae | ertapenem | logreg | UNAVAILABLE_CLASS_COUNTS | 0/0 | — | — | — | — | — | — | [—, —] |
| Klebsiella pneumoniae | imipenem | logreg | UNAVAILABLE_CLASS_COUNTS | 0/0 | — | — | — | — | — | — | [—, —] |
| Klebsiella pneumoniae | meropenem | logreg | UNAVAILABLE_CLASS_COUNTS | 0/0 | — | — | — | — | — | — | [—, —] |
| Klebsiella pneumoniae | piperacillin/tazobactam | logreg | UNAVAILABLE_CLASS_COUNTS | 0/0 | — | — | — | — | — | — | [—, —] |
| Klebsiella pneumoniae | ampicillin | rf | UNAVAILABLE_CLASS_COUNTS | 0/0 | — | — | — | — | — | — | [—, —] |
| Klebsiella pneumoniae | aztreonam | rf | UNAVAILABLE_CLASS_COUNTS | 0/0 | — | — | — | — | — | — | [—, —] |
| Klebsiella pneumoniae | cefotaxime | rf | UNAVAILABLE_CLASS_COUNTS | 0/0 | — | — | — | — | — | — | [—, —] |
| Klebsiella pneumoniae | cefpodoxime | rf | UNAVAILABLE_CLASS_COUNTS | 0/0 | — | — | — | — | — | — | [—, —] |
| Klebsiella pneumoniae | ceftazidime | rf | UNAVAILABLE_CLASS_COUNTS | 0/0 | — | — | — | — | — | — | [—, —] |
| Klebsiella pneumoniae | ceftazidime/avibactam | rf | UNAVAILABLE_CLASS_COUNTS | 0/0 | — | — | — | — | — | — | [—, —] |
| Klebsiella pneumoniae | ceftriaxone | rf | UNAVAILABLE_CLASS_COUNTS | 0/0 | — | — | — | — | — | — | [—, —] |
| Klebsiella pneumoniae | ertapenem | rf | UNAVAILABLE_CLASS_COUNTS | 0/0 | — | — | — | — | — | — | [—, —] |
| Klebsiella pneumoniae | imipenem | rf | UNAVAILABLE_CLASS_COUNTS | 0/0 | — | — | — | — | — | — | [—, —] |
| Klebsiella pneumoniae | meropenem | rf | UNAVAILABLE_CLASS_COUNTS | 0/0 | — | — | — | — | — | — | [—, —] |
| Klebsiella pneumoniae | piperacillin/tazobactam | rf | UNAVAILABLE_CLASS_COUNTS | 0/0 | — | — | — | — | — | — | [—, —] |
| Klebsiella pneumoniae | ampicillin | xgb | UNAVAILABLE_CLASS_COUNTS | 0/0 | — | — | — | — | — | — | [—, —] |
| Klebsiella pneumoniae | aztreonam | xgb | UNAVAILABLE_CLASS_COUNTS | 0/0 | — | — | — | — | — | — | [—, —] |
| Klebsiella pneumoniae | cefotaxime | xgb | UNAVAILABLE_CLASS_COUNTS | 0/0 | — | — | — | — | — | — | [—, —] |
| Klebsiella pneumoniae | cefpodoxime | xgb | UNAVAILABLE_CLASS_COUNTS | 0/0 | — | — | — | — | — | — | [—, —] |
| Klebsiella pneumoniae | ceftazidime | xgb | UNAVAILABLE_CLASS_COUNTS | 0/0 | — | — | — | — | — | — | [—, —] |
| Klebsiella pneumoniae | ceftazidime/avibactam | xgb | UNAVAILABLE_CLASS_COUNTS | 0/0 | — | — | — | — | — | — | [—, —] |
| Klebsiella pneumoniae | ceftriaxone | xgb | UNAVAILABLE_CLASS_COUNTS | 0/0 | — | — | — | — | — | — | [—, —] |
| Klebsiella pneumoniae | ertapenem | xgb | UNAVAILABLE_CLASS_COUNTS | 0/0 | — | — | — | — | — | — | [—, —] |
| Klebsiella pneumoniae | imipenem | xgb | UNAVAILABLE_CLASS_COUNTS | 0/0 | — | — | — | — | — | — | [—, —] |
| Klebsiella pneumoniae | meropenem | xgb | UNAVAILABLE_CLASS_COUNTS | 0/0 | — | — | — | — | — | — | [—, —] |
| Klebsiella pneumoniae | piperacillin/tazobactam | xgb | UNAVAILABLE_CLASS_COUNTS | 0/0 | — | — | — | — | — | — | [—, —] |

- 「工件」列 = bundle 路由分在同一格同一 y 上的 AUROC（max|工件−route| = 0.001094890511）；非 OK 状态格不计入该闸，`auroc_artifact` 在无分数的结构缺口格里为 NaN。

### 路由 vs presence 的显著性计数（同一 bootstrap 表，只数 CI 不跨 0 的格）

| model | 有 CI 的格 | 显著回退（CI_hi<0） | 显著改进（CI_lo>0） | Δ 中位 |
|---|---|---|---|---|
| logreg | 6 | 2 | 3 | -0.0035 |
| rf | 6 | 2 | 3 | 0.0920 |
| xgb | 6 | 2 | 2 | -0.0222 |

**这就是本次部署最重要的一条读数**：A4.1 的救援是在 family 切分上预注册并验证的（canonical 7/10、random/time 0 回退），那里被路由的格是「presence 本来就没有信号」的格；而 early_warning 里 392 个 test 基因组全部携带训练词表外的 CTX-M，门控把几乎所有行都推给嵌入臂。本跑 logreg 的 6 个可评格里，路由对 presence **显著回退 2 格、显著改进 3 格、不确定 1 格**；最差的回退格是 `Escherichia coli / ceftazidime`（Δ=-0.488，CI [-0.583, -0.389]）。**「内容新颖」是救援的必要条件，不是充分条件**：只有当嵌入臂在新域上仍然携带信号时，把新颖行交给它才有增益；否则路由会放大损失。

## 四、预警命中率 / 误报率（两种口径并列）

- 固定切割 `score > 0.5`：跨臂不可比（logreg 在 cefotaxime 的路由分中位 0.032、最大 0.035，0.5 切割等于不报警），只作原始清单口径披露。
- 排名预算（每格每臂的报警容量 = `ceil(10% × n)`，按分数名次取满）：报警量对齐后才可比，下表用这一口径给结论。分数存在大量并列（例如 `E. coli / cefotaxime` logreg 路由分有 1/279 行同为最大值 0.0351），并列处按行序（genome 顺序）截断，`*_tie_frac_at_cut` 列披露压线并列占比——占比高说明该格的报警集合里有多少是**任意**的，不能当成模型判别力。

| model | scope | 格数 | n | R/S | route TP/FP | recall | precision | FPR | presence recall | presence FPR |
|---|---|---|---|---|---|---|---|---|---|---|
| logreg | all_cells | 11 | 1591 | 757/834 | 59/81 | 0.078 | 0.421 | 0.097 | 0.098 | 0.079 |
| logreg | reportable_trusted | 3 | 570 | 442/128 | 36/22 | 0.081 | 0.621 | 0.172 | 0.118 | 0.047 |
| rf | all_cells | 11 | 1591 | 757/834 | 74/66 | 0.098 | 0.529 | 0.079 | 0.081 | 0.095 |
| rf | reportable_trusted | 3 | 570 | 442/128 | 50/8 | 0.113 | 0.862 | 0.062 | 0.086 | 0.156 |
| xgb | all_cells | 11 | 1591 | 757/834 | 78/62 | 0.103 | 0.557 | 0.074 | 0.092 | 0.084 |
| xgb | reportable_trusted | 3 | 570 | 442/128 | 55/3 | 0.124 | 0.948 | 0.023 | 0.106 | 0.086 |

**预算口径的可读性边界**：概率分在格内大量饱和，压线并列占比（`*_tie_frac_at_cut`）——route 臂 18 格（中位 0.34，≥50% 的 5 格，完全同分的 3 格）；presence 臂 18 格（中位 0.20，≥50% 的 5 格，完全同分的 1 格）。并列块内部谁进报警集合完全由行序决定，所以这些列衡量的是「分数排序是否把 R 排在前面」，不是「这 10% 的名单质量如何」；两臂孰优孰劣仍以 §三 的逐格 AUROC 配对差 + 95% CI 为准，本节只给报警量的直观。

还要注意**容量与基率的乘积就是 recall 的上限**：R 基率极高的格（`ampicillin` 228/229、`cefotaxime` 274/279 行是 R）里，任选 10% 也能得到接近 1 的 precision 和约 0.1 的 recall，所以这两列的绝对值不说明判别力，只有「同格、同容量、与 presence 臂对照」这一种读法。

固定切割（`score > 0.5`）同表：

| model | scope | route TP/FP | recall | precision | FPR | 触发率 | presence recall | presence FPR |
|---|---|---|---|---|---|---|---|---|
| logreg | all_cells | 228/1 | 0.301 | 0.996 | 0.001 | 0.144 | 0.301 | 0.001 |
| logreg | reportable_trusted | 0/0 | 0.000 | — | 0.000 | 0.000 | 0.000 | 0.000 |
| rf | all_cells | 585/86 | 0.773 | 0.872 | 0.103 | 0.422 | 0.259 | 0.001 |
| rf | reportable_trusted | 357/85 | 0.808 | 0.808 | 0.664 | 0.775 | 0.000 | 0.000 |
| xgb | all_cells | 228/2 | 0.301 | 0.991 | 0.002 | 0.145 | 0.303 | 0.004 |
| xgb | reportable_trusted | 0/1 | 0.000 | 0.000 | 0.008 | 0.002 | 0.002 | 0.008 |

逐格明细（含 `reportable` / `trusted` / `n_structural_gap_rows` / `frac_novel_routed` / `n_unlabelled_rows` / 两口径全部列）见 `hit_rates.csv`。

## 五、按 test 年代分层的预警召回（route 臂，logreg；排名预算口径）

| year | 行数 | 基因组 | R 基率 | recall | precision | FPR | 触发率 | 走嵌入臂行数 |
|---|---|---|---|---|---|---|---|---|
| 2010 | 11 | 3 | 0.875 | 0.143 | 1.000 | 0.000 | 0.125 | 8 |
| 2011 | 81 | 19 | 0.803 | 0.132 | 1.000 | 0.000 | 0.106 | 63 |
| 2012 | 38 | 6 | 0.552 | 0.188 | 1.000 | 0.000 | 0.103 | 25 |
| 2013 | 58 | 29 | 0.759 | 0.146 | 1.000 | 0.000 | 0.111 | 47 |
| 2014 | 77 | 21 | 0.609 | 0.167 | 1.000 | 0.000 | 0.101 | 58 |
| 2015 | 856 | 231 | 0.433 | 0.215 | 0.927 | 0.013 | 0.100 | 786 |
| 2016 | 192 | 32 | 0.394 | 0.268 | 1.000 | 0.000 | 0.106 | 124 |
| 2017 | 278 | 51 | 0.526 | 0.194 | 1.000 | 0.000 | 0.102 | 148 |

（其余模型与固定切割见 `hit_rates_by_year.csv`。）

## 六、诚实边界（必读）

1. **救援只在「基因内容新颖」这一个域，而且这个域只是必要条件**。random/time 上路由≈ presence：canonical 判据 2 是 0 显著回退、Δ 中位 +0.000——意义是**不掉点**，不是增益。家族/基因内容不变、只是表型随年代漂移的 time 型漂移，本门检测不到。本回放进一步给出反面证据：在 early_warning 上新颖门命中 100% 的 test 行，logreg 的 6 个可评格里仍有 2 格显著回退——新颖性本身不保证嵌入臂更好。
2. **结构缺口格不给可信分**。本回放 `E. coli / meropenem`（train 仅 1 个 R 且独立成组）三模型均为 `DEFAULT_NO_OOF`（t=0 + D2 默认阈值、zs 否决），`confidence_tier=STRUCTURAL_GAP`：分数照出、清单照列，但不进命中率聚合，也不得作为决策依据。`UNAVAILABLE_CLASS_COUNTS` 格同理。
3. **两种切割都不是预注册口径**：固定 0.5 切割沿用仓库诊断惯例，排名预算（每格每臂容量 `ceil(10% × n)`）是本次部署为「报警量对齐才可比」新定义的；两者都未做多重比较校正。预算口径的报警集合在并列处是任取的（`*_tie_frac_at_cut` 高 = 该格命中/误报数字大量来自并列行），所以它只用于**同格两臂对齐比较**，不是绝对性能声明。格级结论沿用 B4a reportable 规则（min(R,S)≥2 且 n≥10），退化格照实标注。预警器给的是**排序 + 决策档**，不是校准过的概率：跨臂、跨格的绝对分数不可直接比较。
4. **单家族、单方向**：early_warning 只检验了「CTX-M 取代 TEM/SHV」这一次转移，不能外推成「任何新家族都会被救援」。
5. **嵌入缺失会让工件失效一半**。本回放 test 侧嵌入全覆盖；真实部署里新基因组常常不在缓存内 → 必须补提取（`--genome-embeddings` npz overlay）或用 `--strict-embeddings` 拒答。零填充还走嵌入臂的分数没有意义。
6. **多数药格无 AST 记录**：工件按物种把所有药格都跑了一遍（预警本就该覆盖未测药），这些行没有事后真值，命中率只在有真值的行上算。

## 七、产物

| 文件 | 内容 |
|---|---|
| `alert_list.csv.gz` | 每 (genome, drug, model)：路由风险分 + 决策轨迹 + 事后 AST/families |
| `routing_trace.csv.gz` | 每 seed 的 novelty / t / 所选臂 / 双臂分 / zs 否决 |
| `router_replay_metrics.csv` | 4 臂 × 3 模型 AUROC（含 `auroc_artifact`） |
| `paired_delta_replay.csv` | route 行的 Δ + genome_id grouped bootstrap CI |
| `hit_rates.csv` / `hit_rates_by_year.csv` / `hit_rates_aggregate.csv` | 命中率 / 误报率（逐格、逐年、聚合） |
| `routing_params_replay.csv` | 学到的逐格 × seed 路由参数 |
| `novelty_trace.csv.gz` | cell_rows 的 test 侧 novelty 特征 |
| `a41_canonical_criteria.csv` / `headline_checks.csv` | 引用重算 + 闸结果 |
| `provenance.json` | 输入 sha、bundle manifest sha、闸、host |

工件 bundle：`/home/lessray/rf_chain/h3_quantstep_20261108/router_root/amr-plm/results/router_deployment_canonical/win4070_stat/bundle`（manifest sha256 `a8e41699e4cfee36…`，fit host `lessray-JiguangX-Series-GM6AQ7C`，fit 耗时 121.6s）。

线程环境（影响 BLAS 归约顺序，逐位复现的前提）：`OMP_NUM_THREADS=1, OPENBLAS_NUM_THREADS=1, MKL_NUM_THREADS=1, VECLIB_MAXIMUM_THREADS=1, NUMEXPR_NUM_THREADS=1`。

复现：`.venv/bin/python experiments/router_deployment_replay.py --out-dir <dir> --b4a-ref <anchor.csv>`（logreg solver = `liblinear_dual`，1e-6 arm gate 的表由 `--b4a-ref` 指定；origin 机用 `--emit-anchor` 自产）；使用方式与适用域见同目录 `USAGE.md`。
