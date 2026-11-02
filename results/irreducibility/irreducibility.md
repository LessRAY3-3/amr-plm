# C4 非卖品的理论解释：标签通道的表达上限

> **canonical 对账（2026-11-02）**：本文件数字为 **m4 本地代跑原值**；win4070 canonical 复跑**未产出 `results/irreducibility_canonical/`**（步骤状态与原因见 `results/rf_canonical_v20261102/CANONICAL_PROGRESS.md` 与 `RECONCILIATION.md`）。

**性质**：对 C2 head_start「845 标签追不平零标签嵌入」的可量化解释（post-hoc oracle + 消融实验，非预注册）。**不改任何既有数字**：`data/processed/splits*/`、`results/embed_baseline/`、`results/era_matched/`、`results/head_start/` 全部只读；产物全部落 `results/irreducibility/`。oracle 定义 = 逐格在 {k0, k845, oracle_all} × {logreg, rf, xgb, knn1, knn5, svc_rbf} 上取 mean-over-seed AUROC 最大值（**在测试 AUROC 上择优——刻意乐观**，对 presence 是上界）。rf 行标注 `pending_canonical_win4070`（win4070/m3 SSH 断连，本机 m4 跑，SSH 恢复后可远端复核）；logreg/xgb 为主读数。

## 0. 输入与锚检验（fail-closed，先查后算）

- 存储 headline（`paired_delta_era_matched.csv`，21 个 OK 格）：presence 最大 |Δ| = 8.33e-17，embedding 最大 |Δ| = 1.11e-16，n_train 不符 = 0 — **PASS**（容差 1e-09）；
- 本脚本 k=0 重算 vs 存储逐位一致、OK 格集与存储完全相等（n=21）— **PASS**；
- 本脚本 k=0/k=845 逐 seed AUROC vs `results/head_start/curves.csv`：n=288 行，最大 |Δ| = 1.11e-16，key 集合相等 — **PASS**；
- C4-2 探针（embedding×logreg 协议臂 k=5/10/20 逐 seed）vs 同文件：n=63 行，最大 |Δ| = 5.55e-17 — **PASS**；
- oracle 池 ⊇ C2 845 池、与冻结 train/test 逐位不相交、全部为评分物种 Ec — **PASS**；
- 家族恒常性：全部完整案例格测试基因组 families 恒为 `CTX-M`（格级常数）— **PASS**（家族通道格内判别力结构性为 0 的依据）；
- 嵌入冻结断言：同一测试基因组两次 lookup 的特征矩阵逐位相等 — **PASS**（k 只改拟合头，不存在「嵌入被新标签扰动」的通道）；
- C4.3 等位序列重建：`allele_seqs.fa` + `bla_variant_labels.csv` 的确定性重建 vs 存储 `reconstructed_allele_seqs.fa` **逐字节一致**（sha256 `690ab33d7e6a…`，354 等位、0 无序列）— **PASS**；`gene_sequences.fa` 状态 = **已建成（2026-11-02 补）**——原文写作 blocked（当时无仓内生产者），现由 `scripts/35_extract_gene_sequences.py` 从远端 assemblies + AMRFinder 坐标产出 19,698 个真·逐位点观察蛋白，序列通道以 27 号等位重建为代理的结论已用正式通道复验，见 §5.4。

## 1. 表达上限（oracle presence vs embed0）

- oracle 池：C2 窗口内共携带体 k=845 → oracle_all = 6890 个 holdout-free Ec 基因组（较 C2 +6045；增量构成 other 4268、TEM_SHV_containing 1704、co_CTXM 70、pure_CTXM 3）；
- 逐格 ceiling 三层（full = 全模型类测试上择优；protocol = logreg/rf/xgb；logreg = 主读数仅预算择优）vs embed0（logreg 零标签）；ΔCI 为 full 层（protocol/logreg 层逐格 ΔCI 见 `oracle_ceiling_delta.csv`）：

| cell | full ceiling | 择优 budget | 择优模型 | protocol | logreg | embed0 | gap (embed0−full) | ΔCI full (ceiling−embed0) |
|---|---|---|---|---|---|---|---|---|
| ampicillin | 0.859 | k0 | knn5 | 0.759 | 0.727 | 0.129 | -0.731 | [+0.693, +0.769] |
| ceftazidime | 0.893 | oracle_all | logreg | 0.893 | 0.893 | 0.351 | -0.541 | [+0.443, +0.640] |
| aztreonam | 0.851 | oracle_all | svc_rbf | 0.828 | 0.811 | 0.364 | -0.487 | [+0.227, +0.725] |
| cefotaxime | 0.930 | k845 | logreg | 0.930 | 0.930 | 0.419 | -0.511 | [+0.188, +0.776] |
| ceftriaxone | 0.592 | oracle_all | knn1 | 0.555 | 0.515 | 0.529 | -0.062 | [-0.287, +0.280] |
| piperacillin/tazobactam | 0.745 | k845 | knn1 | 0.581 | 0.188 | 0.631 | -0.114 | [-0.460, +0.703] |
| ertapenem | 0.842 | oracle_all | svc_rbf | 0.691 | 0.479 | 0.753 | -0.089 | [-0.189, +0.392] |

- **macro（全部 7 格）**：full 0.816 / protocol 0.748 / logreg 0.649，embed0 = 0.454；
- **C2 leading 集（logreg：ceftriaxone、ertapenem、piperacillin/tazobactam）**：full 0.726（gap -0.089）、protocol 0.609（gap +0.029）、logreg 0.394（gap +0.244），leading embed0 线 = 0.638；
- **结论**：**协议模型类与 logreg 主读数的 oracle 在任何合法标签量下仍低于 embed0 线**——C2 的「非卖品」对协议估计量在标签量维度上不可购买；全模型类乐观 oracle 点估计越线，但 leading 逐格 ΔCI 全部含 0——越线是测试上择优的次序统计量，不构成可用预测器的证据。
- 全模型类择优的胜出分布：logreg×2、svc_rbf×2、knn1×2、knn5×1（knn/svc 在小少数类格上主导乐观上界——单样本秩即可决定 AUROC）。

## 2. 信息通道逐项消融（vs embed0）

变体：`presence`（协议基线）；`+family`（基因组家族 multi-hot）；`+seq`（inventory 结构标量 log1p：bla/点突变/启动子计数、家族数、跨度、符号数）；`+mgene`（抹除位置的突变基因键 MGENE:*）；`presence_all`（全部修补叠加）；`coarse_only`（只留家族+突变基因+标量、去掉等位基因符号）。
C4.3 新增四臂：`pooled_kmer`（等位蛋白 k-mer 池化，27 号重建代理，零 dict 键）；`coarse_pooled`（coarse_only + k-mer）；`coarse_fampost`（coarse_only + train 标签拟合的家族后验标量）；`coarse_pooled_fampost`（三者叠加）——通道成本与差距见 §2.3，full 模型类复检见 §2.4。

### 2.1 逐格 AUROC（logreg；ΔCI = 变体 − embed0，逐格 paired bootstrap B=10,000）

| cell | presence | +family | +seq | +mgene | presence_all | coarse_only | pooled_kmer | coarse_pooled | coarse_fampost | coarse_pooled_fampost | embed0 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| ampicillin | 0.590 | 0.253 | 0.803 | 0.622 | 0.618 | 0.090 | 0.257 | 0.110 | 0.094 | 0.094 | 0.129 |
| aztreonam | 0.811 | 0.673 | 0.669 | 0.745 | 0.451 | 0.725 | 0.695 | 0.765 | 0.725 | 0.765 | 0.364 |
| cefotaxime | 0.928 | 0.898 | 0.914 | 0.913 | 0.826 | 0.640 | 0.556 | 0.677 | 0.654 | 0.710 | 0.419 |
| ceftazidime | 0.893 | 0.859 | 0.891 | 0.890 | 0.857 | 0.631 | 0.846 | 0.649 | 0.609 | 0.648 | 0.351 |
| ceftriaxone | 0.515 | 0.544 | 0.408 | 0.525 | 0.458 | 0.448 | 0.396 | 0.483 | 0.444 | 0.487 | 0.529 |
| ertapenem | 0.479 | 0.466 | 0.630 | 0.616 | 0.623 | 0.589 | 0.863 | 0.610 | 0.596 | 0.610 | 0.753 |
| piperacillin/tazobactam | 0.188 | 0.198 | 0.345 | 0.428 | 0.437 | 0.754 | 0.951 | 0.753 | 0.754 | 0.753 | 0.631 |

### 2.2 消融结论（macro，logreg，7 格）

| variant | k0 macro | oracle macro | oracle − embed0 |
|---|---|---|---|
| presence | 0.454 | 0.629 | +0.176 |
| presence_family | 0.450 | 0.556 | +0.102 |
| presence_seq | 0.532 | 0.666 | +0.212 |
| presence_mgene | 0.588 | 0.677 | +0.224 |
| presence_all | 0.619 | 0.610 | +0.156 |
| coarse_only | 0.689 | 0.554 | +0.100 |
| pooled_kmer | 0.524 | 0.652 | +0.198 |
| coarse_pooled | 0.696 | 0.578 | +0.125 |
| coarse_fampost | 0.690 | 0.554 | +0.100 |
| coarse_pooled_fampost | 0.695 | 0.581 | +0.127 |

（rf 行见 `ablation_channels.csv`，标注 `pending_canonical_win4070`；xgb 行同表；ΔCI 逐格值在同 CSV。）

- **presence + 家族 ID 能否救回？** 不能——且是结构性的：family 折每格测试基因组全部为纯 CTX-M（families 恒等），家族特征在测试集内是**常数**，格内直接判别力恒为 0；+family 的逐格变化只来自训练侧重排的间接效应（oracle macro：presence 0.629 → +family 0.556；k0：0.454 → 0.450）；
- **presence + 简单序列特征（长度/突变数）/位置抹除突变键？** k0 macro 从 presence 0.454 抬到 +seq 0.532、+mgene 0.588、coarse_only 0.689——这些通道零标签下即可用（MGENE 键在 train 词表内、标量无需标签）且信息量显著；但 **leading 三格上即使最粗通道 coarse_only@k0 也只到 0.631 vs embed0 线 0.638**；
- **全部修补（presence_all）能否越过 embed0？** 不能：**leading 集** presence_all oracle = 0.506、k0 = 0.503，均低于 embed0 线 0.638；全 7 格尺度 presence_all oracle = 0.610 虽高于 embed0 全格线 0.454，但全格尺度 presence 基线本就追平嵌入（C2 N=0），非本问；
- **补通道（等位序列上下文 / 家族后验）后呢？** leading 集全部 10 臂最佳：k0 = `coarse_pooled` 0.634、oracle = `pooled_kmer` 0.737，vs 线 0.638——**越线臂**：`pooled_kmer`@oracle_all leading 0.737（逐格 logreg ΔCI：ceftriaxone 0.396 [-0.556, +0.568]、ertapenem 0.863 [-0.123, +0.375]、piperacillin/tazobactam 0.951 [+0.037, +0.621]）；k0 最佳 `coarse_pooled` 0.634 仍低于线——越线要求 oracle 全预算（全部合法标签 × 序列上下文），budget 在测试上取优（§1 logreg 层同款乐观选择），绝对值不可当泛化引用；
- k0（零标签）时 FAM:CTX-M 列在 train 中不存在，family 通道在 k0 完全惰性（表中 +family≈presence 即其证）；标量与 MGENE 键无需注入即可用。

### 2.3 通道-成本-差距表（logreg 主读数；leading embed0 线 = 0.638）

| 通道 | 所需输入 | 成本类 | k0 macro | leading k0 | 差距 k0 | leading oracle | 差距 oracle |
|---|---|---|---|---|---|---|---|
| presence | AMRFinder gene/point-mutation presence | annotation | 0.454 | 0.296 | -0.342 | 0.394 | -0.244 |
| presence_family | presence + genome families column | annotation | 0.450 | 0.290 | -0.348 | 0.403 | -0.235 |
| presence_seq | presence + inventory structure scalars | annotation | 0.532 | 0.419 | -0.219 | 0.461 | -0.177 |
| presence_mgene | presence + position-stripped mutation keys | annotation | 0.588 | 0.428 | -0.209 | 0.523 | -0.115 |
| presence_all | presence + family + scalars + mgene | annotation | 0.619 | 0.503 | -0.135 | 0.506 | -0.132 |
| coarse_only | family + mgene + scalars (no allele symbols) | annotation | 0.689 | 0.631 | -0.007 | 0.597 | -0.041 |
| pooled_kmer | allele protein k-mer pooling (27-recon proxy) | +allele_sequences | 0.524 | 0.452 | -0.186 | 0.737 | +0.099 |
| coarse_pooled | coarse_only + allele protein k-mer pooling | annotation+allele_sequences | 0.696 | 0.634 | -0.004 | 0.615 | -0.022 |
| coarse_fampost | coarse_only + train-label family posterior | annotation+train_labels | 0.690 | 0.631 | -0.007 | 0.598 | -0.040 |
| coarse_pooled_fampost | coarse_only + k-mer pooling + family posterior | annotation+allele_sequences+train_labels | 0.695 | 0.634 | -0.004 | 0.617 | -0.021 |
| embed0 | frozen ESMC-600M embeddings (zero label) | reference | 0.454 | 0.638 | +0.000 | 0.638 | +0.000 |

- 成本类 = 相对 `presence`（annotation）之外该臂额外需要的输入；`embed0` 为零标签参考行（线与预算无关）；差距 = 通道 leading macro − 0.638（正 = 越线）；逐行值在 `channel_cost_gap.csv`；
- **最便宜的通道离 embed0 还差多少？** leading @k0：`coarse_only` 0.631（-0.007）、`coarse_fampost` 0.631（-0.007）、`pooled_kmer` 0.452（-0.186）、`coarse_pooled` 0.634（-0.004）、`coarse_pooled_fampost` 0.634（-0.004）——差距最小臂见上条（动态）；annotation-only 臂不需任何额外输入，其余通道的额外输入见「成本类」列，越线与否见 §2.4；

### 2.4 full 层越线 = 单样本秩噪声？（补通道后复检）

- §1 full 层 oracle 扫描按构造**只含 presence**（通道臂不进入 §1），补通道不改变其输入；重跑锚检验后 §1 逐格数字与 ΔCI 逐位不变，leading 胜出格 ΔCI 仍全部含 0；
- 对全部通道臂（`coarse_only`、`pooled_kmer`、`coarse_pooled`、`coarse_fampost`、`coarse_pooled_fampost`）在 leading 三格做同款 full 六模型类 × {k0, oracle_all} 测试上择优（`channel_fullscan.csv`；protocol 分数复用消融、knn/svc 新拟合；AUROC = mean-over-seed，ΔCI vs embed0×logreg——§1 同一参照线、逐格 grouped bootstrap B=10,000）：

| arm | full leading ceiling | gap vs 线 | 择优 winner（格:模型@预算[测试R/S]） | 胜出格 ΔCI 全含 0 |
|---|---|---|---|---|
| coarse_only | 0.778 | +0.140 | ceftriaxone:svc_rbf@oracle_all[R80/S3]、ertapenem:rf@oracle_all[R2/S73]、piperacillin/tazobactam:rf@oracle_all[R2/S300] | 否 |
| pooled_kmer | 0.794 | +0.156 | ceftriaxone:knn5@oracle_all[R80/S3]、ertapenem:logreg@oracle_all[R2/S73]、piperacillin/tazobactam:svc_rbf@oracle_all[R2/S300] | 否 |
| coarse_pooled | 0.823 | +0.185 | ceftriaxone:svc_rbf@k0[R80/S3]、ertapenem:rf@oracle_all[R2/S73]、piperacillin/tazobactam:rf@oracle_all[R2/S300] | 是 |
| coarse_fampost | 0.808 | +0.171 | ceftriaxone:svc_rbf@oracle_all[R80/S3]、ertapenem:rf@oracle_all[R2/S73]、piperacillin/tazobactam:rf@oracle_all[R2/S300] | 否 |
| coarse_pooled_fampost | 0.851 | +0.213 | ceftriaxone:svc_rbf@k0[R80/S3]、ertapenem:rf@oracle_all[R2/S73]、piperacillin/tazobactam:rf@oracle_all[R2/S300] | 是 |

- **复检结论**：最高通道臂 `coarse_pooled_fampost` = 0.851（gap +0.213）——最高臂胜出格 ΔCI 全含 0（秩噪声）；但 `coarse_only`、`pooled_kmer`、`coarse_fampost` 存在 ΔCI 不含 0 的胜出格——见表 winner 的 [R/S]，照实报告、需单独审查；
- **证据强度上限**：全部胜出格的少数类仅 2–3 个样本（winner 行 [R/S]），单样本秩即可决定符号——即使某格 ΔCI 不含 0，该 CI 也建立在2–3 个少数类样本的重采样上，与 §1 的秩噪声论证同源，不构成可用预测器证据；

## 3. C4-2 嵌入 k 曲线下探归因（照实报）

### 3.1 结构事实与逐格分解

- 嵌入矩阵 = 冻结 ESMC-600M 查表（断言通过），k 不可能「扰动嵌入」——下探只能来自**拟合头**（训练行/标签构成变化）；
- 下探是 **logreg 特异**的——同注入下三模型 embedding macro（head_start 存储，7 完整案例格，逐 k 均值）：

- logreg：k=0: 0.454; k=5: 0.420; k=10: 0.384; k=20: 0.368；
- rf：k=0: 0.501; k=5: 0.672; k=10: 0.660; k=20: 0.690；
- xgb：k=0: 0.619; k=5: 0.588; k=10: 0.556; k=20: 0.577——rf 在 k=5–20 反而上移、xgb 缓降，排除「样本噪声整体压低」的单一解释；

- 逐格分解（embedding×logreg，存储值，k=0 → k=20）：

| cell | k=0 | k=10 | k=20 | 方向 |
|---|---|---|---|---|
| ceftriaxone | 0.529 | 0.486 | 0.435 | ↓ |
| ertapenem | 0.753 | 0.548 | 0.240 | ↓ |
| piperacillin/tazobactam | 0.631 | 0.376 | 0.451 | ↓ |

### 3.2 少数类秩诊断 + balanced 复跑

- leading 三格测试集少数类极小（ertapenem 2R/73S、pip-tazo 2R/300S、ceftriaxone 80R/3S）——AUROC 在此类格上由 **1–3 个少数类样本的排序**主导（单个样本的秩移动即可摆动 ~0.3–0.5 AUROC）；`k_dip.csv` 逐 seed 记录`minority_ranks`（k=0→20 秩移动与 AUROC 下探逐格对应）；
- 注入构成与 base train（见 `k_dip.csv` 的 `n_injected_R/S`、`n_train`）：base train 本身极小且 R 稀缺（ertapenem 1R/147S、ceftriaxone 6R/94S），k=5–20 的共携带体注入直接改写线性边界；
- class_weight=balanced 复跑（同池同 seed）：k=20 macro protocol 0.368 → balanced 0.405——**缓解成立**（+>0.02），下探以类不平衡为主因；逐格与逐 k 值见 `k_dip.csv` 与 `fig_irreducibility.png` 右栏。

macro 摘要（7 完整案例格，3-seed mean±std）：

- protocol：k=0: 0.454±0.000; k=5: 0.420±0.047; k=10: 0.384±0.045; k=20: 0.368±0.055；
- balanced：k=0: 0.421±0.000; k=5: 0.433±0.043; k=10: 0.399±0.048; k=20: 0.405±0.052；

## 4. 可直接进论文 Discussion 的论证

在冻结的 family_era_matched 家族外推切分上，我们把 C2 的「845 标签追不平零标签嵌入」定价为标签通道的表达上限：把标签预算放宽到全部合法 holdout-free 大肠杆菌基因组（6890 个，较 C2 的 845 个共携带体再增），并逐格在测试 AUROC 上扫描 budget×模型类（含非参 kNN/SVC）取最大值——这是对 presence 刻意乐观的上界。结果分三层：logreg 主读数（仅预算择优）在 leading 格 macro 上只有 0.394，协议模型类（logreg/rf/xgb）0.609，均低于同一细胞群的零标签嵌入线 0.638——C2 的「非卖品」对协议估计量在任何合法标签量下成立，不是标签量不足或协议模型类不对；全模型类乐观上界 0.726在点估计上越线，但 leading 逐格 ΔCI 全部含 0，胜出者是在 1–3 个少数类样本的格上由单样本秩决定 AUROC 的测试集择优 kNN/SVC——越线是次序统计量而非可用预测器。逐通道消融定位了缺什么：家族身份在该切分测试集内是格级常数（每个测试基因组均为纯 CTX-M），格内直接判别力结构性为零；位置抹除突变键与结构标量在零标签下即可把 presence macro 从 0.454 抬到 0.588（coarse_only 0.689），但零注入（k0）预算下最便宜组合仍差 +0.004（最佳 coarse_pooled 0.634 vs 线 0.638），但等位序列通道在 oracle 全预算（6890 个合法标签）下越线：pooled_kmer 0.737——「非卖品」的准确边界是 presence/annotation 通道不可购买，序列上下文在最大标签量下可越线（测试择优的乐观口径）（presence_all 旧臂最佳 0.506）；补通道后的 full 六模型类复检在 leading 三格得乐观择优 0.851——最高臂胜出格 ΔCI 全含 0（秩噪声）；但 `coarse_only`、`pooled_kmer`、`coarse_fampost` 存在 ΔCI 不含 0 的胜出格——见表 winner 的 [R/S]，照实报告、需单独审查。因此「非卖品」的可量化形式是：对协议估计量，标签通道的表达上限低于嵌入零标签线且不随标签量闭合；剩余不确定性全部集中在测试集上择优的非参数学习器上，而它们的越线在这些 1–3 个少数类样本的格上与零不可区分。

## 5. 限制与遗留

1. **oracle 是测试上择优的乐观上界**：budget×（full/protocol 层含模型类）在测试 AUROC 上取 max，有选择偏差——若某层仍低于 embed0，其结论方向保守（更难得出「不可约」）；logreg 层只择预算、偏差最小；任何层的绝对数值都不可当作泛化性能引用；
2. **rf 全部行 pending canonical（win4070 SSH 断连）**：本机 m4 数字可复现（锚检验覆盖 logreg/xgb/嵌入侧），rf 的跨机 canonical 复核留待 SSH 恢复；
3. **单切分单方向**：family_era_matched、CTX-M→TEM/SHV 一个方向；结论不外推到 time/random 或第二家族（原 family 折同款 oracle 未跑）；
4. **`gene_sequences.fa`：canonical 通道已建成并复验（2026-11-02，状态由 blocked 转为可用）**：win4070 上以 04 的 13,502 个 assemblies（`~/bvbrc_assemblies/*.fna`，labels 全命中）+ 05 的 AMRFinder 4.2.7 per-locus 坐标（`~/bvbrc_assemblies/amrfinder/<gid>.tsv`，22,866 份）经 `scripts/35_extract_gene_sequences.py` 逐位点切片+反向互补+翻译，产出 `data/processed/gene_sequences.fa`（**19,698/19,701 位点，3 个因歧义碱基翻译失败**，sha256 `cae21a648e8f…`，产物与 sidecar 在 `results/gene_sequences/`）；坐标/链方向/翻译经独立交叉验证（`nt_length == 3×aa_length` 全真、翻译长度对 report `Target length` 100% 一致）。用它以 `16_kmer_baseline --feature-mode pooled_kmer` 重跑 leading 三格（family_era_matched，logreg，3-seed，B=10,000）：**canonical 逐格 0.356/0.205/0.755，macro 0.439**；同一 loci 集上把 27 号等位重建表达为 per-locus FASTA（`scripts/35b_proxy_loci_fasta.py`，对存储重建产物逐字节锚定）作代理对照：**0.402/0.205/0.755，macro 0.454**（与该臂原报告 0.452 一致，差异来自被排除的 3 个位点）；两者均低于 embed0 线 0.638，**C4.3「序列通道在协议估计量下不可购买」的结论在正式通道下复验通过、方向不变**。代理与真序列的差 = 19,698 个位点中 **403 个（2.0459%）蛋白质序列不同**，唯一序列数 405（canonical）vs 239（代理），折叠比 1.6946——即代理确实抹平了 identity<100% 的真实观察变异，但抹平后的乐观偏差不足以改变结论；遗留：AMRProt 100% identity 交叉验证未做（参考库未定位）、该 3 个失败位点所在基因组在 random/time/genome_clonal 的 train（`573.1722` 在 genome_clonal 的 **test**），故正式通道在这些切分上因 `pooled_features` 缺 sid 即 ValueError 而不可跑（fail-closed，不顶替）；整套 `experiments/irreducibility_eval.py` 未重跑（其 `anchors["gene_sequences_fa"]` 仍硬编码 blocked，仅作状态注记、未改代码与任何数字）；
5. **消融 CI 只覆盖 logreg/xgb 主读数**（rf 仅点估计，pending canonical）；macro 级不做 bootstrap（沿用 head_start 先例），逐格 ΔCI 在 CSV；§2.4 的 full 扫描对六模型类逐格算了 ΔCI，但 rf 行仍 pending canonical；
6. **注入池含非 CTX-M 基因组**（oracle_all 较 C2 多 6045 个）：这是「最优标签量」的故意放宽（对 presence 更有利）；其中纯 CTX-M 新基因组仅个位数——CTX-M 列的增量主要仍来自共携带体，与 C2 的真实标注形状一致。

## 6. 产物与复现

- 重建：`.venv/bin/python experiments/irreducibility_eval.py`（先 fail-closed 校验全部锚，任一漂移即 abort、不落盘）；
- `oracle_ceiling.csv` / `oracle_summary.csv` / `oracle_ceiling_delta.csv` / `ablation_channels.csv` / `channel_cost_gap.csv` / `channel_fullscan.csv` / `k_dip.csv` / `fig_irreducibility.png` / `irreducibility.md` / `provenance.json` 均附 sha256 sidecar；
- provenance.json 含全部输入哈希、池 census、协议参数与全部 anchor 结果；
- 纯逻辑 helper 经 `tests/test_irreducibility.py` 的 `--self-check` subprocess 双 hash-seed 覆盖（不动 test_ci_hygiene.py 白名单）。

