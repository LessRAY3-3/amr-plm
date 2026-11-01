# 救援解剖：嵌入救了谁、为什么 time 救不动（post-hoc）

**性质**：对既有产物 `results/embed_baseline/paired_delta_vs_presence_{family,time}.csv` 与 frozen splits 的边界证据分解；post-hoc 探索，非预注册检验；**不改任何既有数字**，不覆盖 `embed_baseline/` 下任何文件。产物：本目录两份分解表 + sha256 sidecar + provenance。

## 0. 输入与 headline 自洽（fail-closed，先查后算）

| 检查项 | 期望（既有 headline） | 实测（存储 CSV） | 判定 |
|---|---|---|---|
| family_ok_rows | 24 | 24 | PASS |
| family_flips | 10 | 10 | PASS |
| family_rf_median_delta | 0.131 | 0.131 | PASS |
| family_logreg_presence_median | 0.42 | 0.42 | PASS |
| pip_tazo_rows | 1 | 1 | PASS |
| pip_tazo_presence | 0.145 | 0.145 | PASS |
| pip_tazo_embedding | 0.959 | 0.959 | PASS |
| family_delta_definition_max_diff | 0.0 | 0.0 | PASS |
| time_ok_rows | 39 | 39 | PASS |
| time_flips | 6 | 6 | PASS |
| time_delta_definition_max_diff | 0.0 | 0.0 | PASS |
| g4_time_superior | 0 | 0 | PASS |
| g4_time_equiv | 6 | 6 | PASS |
| g4_time_inferior | 1 | 1 | PASS |

重训复现（协议=21_g2_paired_delta：seeds 42/43/44、presence DictVectorizer、ESMC-600M 基因组嵌入、grouped paired bootstrap B=10,000）：8 个 family OK 格逐格重算，与 CSV 逐位一致（|ΔAUROC|≤1e-09）的行：21/24；漂移行：Escherichia coli/aztreonam/rf；Escherichia coli/cefotaxime/rf；Escherichia coli/ceftazidime/rf（rf 嵌入侧跨机器漂移，**均非 10 个翻转行**——全部翻转行逐位可复现，分解结论不依赖漂移行）。presence 侧 24/24 全部逐位一致。

结构事实（fail-closed 陈述）：presence 特征是 `call_kind:gene_symbol` 的 one-hot，训练词表外的基因没有列、对 presence 向量贡献恒为零（OOV 全零）；嵌入侧对未见基因按序列池化给出非零向量。因此 family 折的 presence 塌方（logreg 中位 AUROC 0.42）与嵌入的救援空间都来自这一结构差。

## 1. family 折：救援按 OOV 基因家族分解

### 1.1 cell 词表外家族的分布（8 个 OK 格）

OOV 家族 = 测试基因组携带的词表外基因按家族归并（inventory `family` 列优先，其余按 `gene_symbol` 解析：blaCTX-M-15→CTX-M、点突变→CHR:<基因>）。**训练未见家族（家族级新颖性）在全部 8 格压倒性地是 CTX-M**（ampicillin、ceftriaxone 另各有 1 例 CHR 单例家族，测试子集过小不参与判定）；其余 OOV 家族（CHR:nfsB、CHR:cirA、OXA-x、TEM-x 等）在 cell train 词表中已有同家族成员——属于「已知家族的新等位/新点突变」，不构成家族级新颖性。

### 1.2 按家族聚合（logreg 口径；聚合只计 score_reproduced 且 reportable 的行）

| OOV 家族 | 训练未见 | 携带格数 | reportable 格数 | 翻转格数(ΔCI_lo>0) | 塌方→>0.8 格数 | 子集Δ范围 | 判定 |
|---|---|---|---|---|---|---|---|
| CTX-M | 是 | 8 | 6 | 2 | 1 | -0.364..+0.814 | 救回 |
| CHR:acrR | 否 | 8 | 0 | 0 | 0 | N/A | 救不动 |
| CHR:cirA | 否 | 8 | 1 | 0 | 0 | -0.179..-0.179 | 救不动 |
| CHR:marR | 否 | 5 | 0 | 0 | 0 | N/A | 救不动 |
| CHR:nfsA | 否 | 6 | 1 | 0 | 0 | -0.275..-0.275 | 救不动 |
| CHR:nfsB | 否 | 6 | 0 | 0 | 0 | N/A | 救不动 |
| CHR:ompC | 是 | 1 | 0 | 0 | 0 | N/A | 救不动 |
| CHR:ompF | 否 | 7 | 0 | 0 | 0 | N/A | 救不动 |
| CHR:parC | 否 | 3 | 0 | 0 | 0 | N/A | 救不动 |
| CHR:parE | 否 | 6 | 0 | 0 | 0 | N/A | 救不动 |
| CHR:pmrB | 否 | 5 | 0 | 0 | 0 | N/A | 救不动 |
| CHR:rpoB | 是 | 1 | 0 | 0 | 0 | N/A | 救不动 |

reportable = 子集 status OK 且 min(R,S)≥2 且 n≥10；退化子集（ampicillin CTX-M 252R/1S、meropenem CTX-M 1R/295S——沿用 family_mechanism 的退化格警示）与 n<10 的小样本行保留在 CSV（`reportable=False`），不计入聚合（单阳性小样本的 ΔCI 极端退化，如 CHR:acrR n=4–7 的假翻转）。

### 1.3 CTX-M 子集逐格（logreg）

| drug | n_subset | R/S | cell presence | cell embedding | cell Δ | 子集 presence | 子集 embedding | 子集Δ | ΔCI | 判定 |
|---|---|---|---|---|---|---|---|---|---|---|
| ampicillin | 253 | 252/1 | 0.048 | 0.129 | +0.081 | 0.048 | 0.129 | +0.081 | [+0.044, +0.118] | rescued_flip |
| aztreonam | 47 | 25/22 | 0.485 | 0.364 | -0.121 | 0.485 | 0.364 | -0.121 | [-0.344, +0.120] | no_rescue |
| cefotaxime | 304 | 298/6 | 0.783 | 0.419 | -0.364 | 0.783 | 0.419 | -0.364 | [-0.775, +0.064] | no_rescue |
| ceftazidime | 275 | 169/106 | 0.661 | 0.353 | -0.308 | 0.661 | 0.353 | -0.308 | [-0.400, -0.212] | no_rescue |
| ceftriaxone | 86 | 83/3 | 0.727 | 0.528 | -0.199 | 0.727 | 0.528 | -0.199 | [-0.298, -0.088] | no_rescue |
| ertapenem | 75 | 2/73 | 0.271 | 0.753 | +0.483 | 0.271 | 0.753 | +0.483 | [+0.365, +0.597] | rescued_flip |
| meropenem | 296 | 1/295 | 0.356 | 0.324 | -0.032 | 0.356 | 0.324 | -0.032 | [-0.121, +0.060] | no_rescue |
| piperacillin/tazobactam | 302 | 2/300 | 0.145 | 0.959 | +0.814 | 0.145 | 0.959 | +0.814 | [+0.636, +0.973] | rescued_flip |

### 1.4 对照桶：novel-family union vs known-family-only（logreg）

| drug | 桶 | n_subset | R/S | presence | embedding | Δ | ΔCI | 判定 |
|---|---|---|---|---|---|---|---|---|
| ampicillin | __NOVEL_FAMILY_UNION__ | 253 | 252/1 | 0.048 | 0.129 | +0.081 | [+0.044, +0.118] | rescued_flip |
| aztreonam | __NOVEL_FAMILY_UNION__ | 47 | 25/22 | 0.485 | 0.364 | -0.121 | [-0.344, +0.120] | no_rescue |
| cefotaxime | __NOVEL_FAMILY_UNION__ | 304 | 298/6 | 0.783 | 0.419 | -0.364 | [-0.775, +0.064] | no_rescue |
| ceftazidime | __NOVEL_FAMILY_UNION__ | 275 | 169/106 | 0.661 | 0.353 | -0.308 | [-0.400, -0.212] | no_rescue |
| ceftriaxone | __NOVEL_FAMILY_UNION__ | 86 | 83/3 | 0.727 | 0.528 | -0.199 | [-0.298, -0.088] | no_rescue |
| ertapenem | __NOVEL_FAMILY_UNION__ | 75 | 2/73 | 0.271 | 0.753 | +0.483 | [+0.365, +0.597] | rescued_flip |
| meropenem | __NOVEL_FAMILY_UNION__ | 296 | 1/295 | 0.356 | 0.324 | -0.032 | [-0.121, +0.060] | no_rescue |
| piperacillin/tazobactam | __NOVEL_FAMILY_UNION__ | 302 | 2/300 | 0.145 | 0.959 | +0.814 | [+0.636, +0.973] | rescued_flip |
| ampicillin | __KNOWN_FAMILY_ONLY__ | 0 | 0/0 | nan | nan | +nan | [+nan, +nan] | unevaluable |
| aztreonam | __KNOWN_FAMILY_ONLY__ | 0 | 0/0 | nan | nan | +nan | [+nan, +nan] | unevaluable |
| cefotaxime | __KNOWN_FAMILY_ONLY__ | 0 | 0/0 | nan | nan | +nan | [+nan, +nan] | unevaluable |
| ceftazidime | __KNOWN_FAMILY_ONLY__ | 0 | 0/0 | nan | nan | +nan | [+nan, +nan] | unevaluable |
| ceftriaxone | __KNOWN_FAMILY_ONLY__ | 0 | 0/0 | nan | nan | +nan | [+nan, +nan] | unevaluable |
| ertapenem | __KNOWN_FAMILY_ONLY__ | 0 | 0/0 | nan | nan | +nan | [+nan, +nan] | unevaluable |
| meropenem | __KNOWN_FAMILY_ONLY__ | 0 | 0/0 | nan | nan | +nan | [+nan, +nan] | unevaluable |
| piperacillin/tazobactam | __KNOWN_FAMILY_ONLY__ | 0 | 0/0 | nan | nan | +nan | [+nan, +nan] | unevaluable |

rf/xgb 在可复现行中的翻转家族：rf/ertapenem/CTX-M、rf/piperacillin/tazobactam/CTX-M、xgb/ceftazidime/CTX-M、xgb/piperacillin/tazobactam/CTX-M——与 logreg 同样集中在 CTX-M。

注：family 折 8 个格的测试基因组**全部携带 CTX-M**（known-family-only 桶为空），CTX-M 子集≈全格测试集——家族级新颖性在 family 折是切分造成的**格级属性**，格内没有「携带未见家族 vs 只有已知家族新等位」的对照组；对照证据来自已知家族 OOV 子集（CHR:*，logreg Δ 全部 ≤0）与 time 折（全部 OOV 均属已知家族）。

## 2. time 折：为什么没有救援

### 2.1 presence 强度分布（39 个 OK 行）

logreg presence AUROC 中位 **0.983**（最低 0.625），Δ 中位 -0.007——presence 本身已接近饱和，没有留给嵌入的增量空间；这与 family 折 presence 中位 0.42 的塌方形成直接对照。

### 2.2 变体新颖性：time 的新变体属于已知家族

time 测试格 cell 词表外键 distinct 各格为 0–30 个，其中**训练未见家族的键**各格 0–1 个；全折仅 SFO（blaSFO-1）一个未见家族，split 级携带 24/2745（0.9%），格内占比最高 13.7%（Ec imipenem，10/73）。其余 OOV 全部是**已知家族的新等位/新点突变**（TEM/SHV/CTX-M/CMY 新等位、ompK35/parC 等点突变）——presence 词表虽对单个新等位失明，但家族级判别信号（同家族已知等位、共携带标记）仍在。

split 级对照（全测试集 census）：

| split | 测试基因组携带≥1 novel-family OOV | novel-family OOV 键 |
|---|---|---|
| family | 1701/1701 (100.0%) | bla_protein:blaCTX-M-15(755); bla_protein:blaCTX-M-27(424); bla_protein:blaCTX-M-14(227); bla_protein:blaCTX-M-1(116); bla_protein:blaCTX-M-55(99); bla_protein:blaCTX-M(57) |
| time | 24/2745 (0.9%) | bla_protein:blaSFO-1(24) |

### 2.3 结果口径

G2 embed-baseline time：6/39 行 ΔCI_lo>0（全 Kp，presence 已 0.86–1.00 的格上的小幅增益）；G4 time TOST：0 superior / 6 equiv / 1 inferior（21 uncertain、11 not_eval）。**嵌入没有失效**：同一冻结 ESMC-600M、同一协议在 family 折把 pip-tazo presence 0.145 救到 embedding 0.959（Δ+0.814，CI_lo 0.636）；time 折只是没有可供救援的家族级新颖性结构（novel-family 质量 0.9% vs family 折的压倒性 CTX-M 覆盖），Δ 的残余波动由构成漂移解释（既有 time_mechanism 的 TVD 结论），不是救援信号。

## 3. 结论

**救援=基因新颖性维度**（救援=基因新颖性的救援，不是分布漂移的救援）：

（1）family 折的救援**集中在训练未见的基因家族**——8 个 OK 格的 novel-family OOV 几乎全部是 CTX-M（TEM+SHV→CTX-M 的家族外推），presence one-hot 对这些基因恒为零向量（OOV 全零）；10 个翻转行与塌方→>0.8 的救援（pip-tazo 0.145→0.959）全部落在 CTX-M 携带子集上，而携带同一未见家族但 presence 仍强的 cephalosporin 格（CTX-M 子集 presence 0.66–0.78）Δ 为负——家族级新颖性提供救援空间，presence 强度调制其兑现；
（2）**已知家族的新等位/新点突变不产生救援**——family 折可评估的已知家族 OOV 子集（CHR:* 点突变家族）logreg Δ 全部 ≤0（xgb 在 ceftazidime/CHR:ompF 有一个 n=6 的小样本例外，logreg/rf 同子集为负，视为多比较噪声）；time 折的全部 OOV 结构都属于这一类，同样无救援。family 折的 known-family-only 桶为空——每个测试基因组都携带 CTX-M，家族级新颖性是切分赋予的格级属性；
（3）time 折（已知家族的新临床变体）presence 中位 0.98 已饱和、novel-family 质量仅 0.9%，G4 TOST 0 superior/6 equiv/1 inferior 与 G2 6/39 行小幅翻转都发生在这一无 OOV 家族结构的制度内——**不是嵌入失效，是任务没有 OOV 家族结构可救**。

口径警示：post-hoc 分解，未做多重比较校正；subset CI 与 cell CI 共用 seed 42；rf 嵌入侧 3 格跨机器漂移（aztreonam/cefotaxime/ceftazidime，非翻转行）已在分解表以 score_reproduced=False 标记，聚合与结论只用可复现行；chr 单例家族子集过小（1 个基因组）不参与判定；ampicillin 格（252R/1S）的翻转沿用 family_mechanism 的退化格警示，不宜作为「嵌入有效」的正面证据。建议后续以预注册的按家族分层外推实验作为正式验证。
