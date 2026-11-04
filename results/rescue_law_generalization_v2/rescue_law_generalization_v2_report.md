# H2 扩展（v2）：非 bla 符号的 era-matched 留出 + 多样性↔救援剂量-响应

- 日期：2026-11-04（主读数）/ 2026-11-05（rf/xgb canonical 补跑）　机器：**m4air**（logreg 主读数）+ **win4070**（14 臂 rf/xgb canonical）

> **canonical 补注（2026-11-05）**：14 个新臂的 rf/xgb 已在 win4070 补跑（`results/rescue_law_generalization_v2_canonical/`），两道闸全过（drift 1e-6 / artifact_match 1e-9）。臂级：rf 14/14、xgb 14/14 `not_replicated`，可信翻盘合计 **0**，可评价单元格 rf 27 / xgb 27。数值与判定见 `provenance_generalization_v2.json` 的 `secondary_canonical` 块与 canonical 树 `gates/GATES.md`。
- 范围：`amr-plm` 仓库 H2 泛化实验的 v2 扩展。四步全部完成：① 逐符号建 era-matched 留出切分；② 逐臂评测（21 号协议、3-seed、B=10,000、logreg 主读数）；③ 跨臂剂量-响应（主交付）；④ 产物落 `results/rescue_law_generalization_v2/`。
- 红线遵守：不覆盖任何 v1 冻结产物（新臂只写 v2 目录与 `*_v2` 文件名）；不做 git commit/push；不写 `experiments/LOG.md`；本目录主读数**只跑 logreg**（v1 五臂的三模型 win4070 canonical 读数已由并行批次落盘，见 §6）；14 个新臂的 rf/xgb 于 2026-11-05 补 canonical（`results/rescue_law_generalization_v2_canonical/`，logreg 未重跑）；全链 fail-closed（锚点校验失败即 `SystemExit`）。

## 0. 一句话结论

13 个可行非 bla 符号（实际 **14 个 空间×符号 臂**，因 `aac(6')-Ib-cr5` 在 amg 与 fq 两个空间各成一臂）**全部未复现救援**（14/14 `not_replicated`，其中 2 臂 0 个可评价单元格 → 单列 `NOT_EVALUABLE`）。把旧 5 臂 + 新 14 臂 + bla 3 引用臂（共 22 臂、可评价 20 臂、69 个 OK 单元格）放到同一个剂量-响应坐标系上后，H2 的"必要不充分"得到一个**台阶形**的定量形态，而不是斜线：

> **救援多样性律（定量版）**
> **(A) 硬必要条件（机制级，非统计级）**：留出侧的 test 基因组在该空间必须池化出 **≥ 2 个不同的嵌入向量**（等价于留出符号在留出侧至少有 2 个不同观测蛋白/等位、且基因组空间蛋白组有差异）。`n_vec_cell = 1` 时嵌入通道退化为常向量，`AUROC_embedding ≡ 0.500` 在 **69/69 个 OK 单元格上零反例**成立，因此可信翻盘（ΔCI_lo > 0）只能来自"presence 基线显著低于随机"，那不是救援。实测 **0/20** 个退化单元格出可信翻盘（7 个臂在臂级即退化）。
> **(B) 该条件极不充分，且越阈后不是剂量-响应而是低平台**：越过闸门后可信翻盘率 **6/49 = 12.2%（Wilson 95% CI 5.7–24.2%）**；单元格级 `n_vec_cell` 与 Δ AUROC 的 Spearman **ρ = 0.024（95% CI [−0.259, 0.299]，p = 0.87，n = 49）**，即"更多多样性→更强救援"**在阈上不存在**；多样性最高的臂反而不救援（oqxA 供给 107 个观测蛋白 → 0 个可评价单元格；sul1 供给 52 → 0 次翻盘；SHV 的 `n_vec_cell=48` 单元格 Δ = −0.29）。
> 把域合并后臂级确实出现**正向**关联（div_supply_test↔可信翻盘 ρ = 0.652，95% CI [0.308, 0.846]，p = 0.0018），但分解显示这条关联**由 bla/非 bla 的域间落差承载**：只在 17 个可评价非 bla 臂内部，同一统计量降到 ρ = 0.236（CI [0.000, 0.521]，p = 0.362），不可与零区分。

## 1. 协议与口径

评测**不是第二套协议**：`experiments/rescue_law_generalization_v2_eval.py` 是薄驱动，importlib 加载 v1 `experiments/rescue_law_generalization_eval.py`、重绑 `SPACES/ALL_ARMS/OUT_*`（labels 指向 v2 副本，features 仍只读 v1 嵌入 cache，输出名一律 `*_v2`）后调用其 `main()`，因此沿用 v1 全部 fail-closed 锚点（bla headline 锚点、`check_b2_new_anchors`、cross_check 计数、`verified_split`、cache `labels_sha256` 对齐）。

- 样本单元 genome_id × drug；Δ = AUROC_embedding − AUROC_presence；grouped paired bootstrap B=10,000（BOOT_SEED 42）；seeds 42/43/44，3-seed mean；主读数 logreg（`secondary_model_status = "none"`）。
- presence = 16 号 `feature_records` 的 per-cell DictVectorizer（除 bla 外每个 AMRFinder call）；embedding = 39 号"该基因组本空间内不同观测蛋白的 ESMC-600M 均值池化"。
- 剂量-响应脚本 `experiments/rescue_law_generalization_v2_dose_response.py` **只读**既有产物、**不拟合任何模型**，只加秩统计（seed=42，bootstrap/置换 B=10,000）。

## 2. 步骤 1：14 个新臂切分（全部 READY，0 个 NOT_FEASIBLE）

来源 `scripts/41_nonbla_holdout_splits_v2.py`；arm plan 由 v1 `feasibility_matrix.csv` 派生并排除已冻结五臂（`arm_plan_v2.json` sha256 `10d41249…`）。每个臂落 npz/csv/json 三件各带 `.sha256`（项目惯称四件套口径）：14 × 3 = 42 件 + 42 个 sidecar，另 `availability_<space>.json`×3、`arm_plan_v2.json` 亦带 sidecar，`splits/` 目录共 92 件、0 件缺 sidecar。v1 的空间 labels 表经 `verify_label_copy` 字节校验（v1 副本 == pool npz 内 `labels_sha256` == v2 副本）后复制入 v2，v1 未被改写。

| arm | 留出符号 | train/test rows | era window | year TVD | pure carriers | train families |
|---|---|---|---|---|---|---|
| sul_dfr_era_matched_dfra1 | dfrA1 | 363/81 | 2003–2017 | 0.000 | 76 | 36 |
| sul_dfr_era_matched_dfra17 | dfrA17 | 137/27 | 2004–2019 | 0.000 | 27 | 36 |
| sul_dfr_era_matched_dfra5 | dfrA5 | 66/13 | 2003–2017 | 0.000 | 13 | 36 |
| sul_dfr_era_matched_sul3 | sul3 | 205/46 | 2006–2021 | 0.010 | 40 | 36 |
| amg_era_matched_aac-3-iid | aac(3)-IId | 762/157 | 1999–2017 | 0.000 | 95 | 75 |
| amg_era_matched_aac-6-ib | aac(6′)-Ib | 499/124 | 2007–2017 | 0.000 | 52 | 75 |
| amg_era_matched_aac-6-ib-cr5 | aac(6′)-Ib-cr5 | 514/147 | 2003–2018 | 0.000 | 78 | 75 |
| amg_era_matched_aada1 | aadA1 | 3047/580 | 1999–2021 | 0.049 | 416 | 75 |
| amg_era_matched_aada2 | aadA2 | 1238/343 | 1998–2021 | 0.003 | 162 | 75 |
| amg_era_matched_aada5 | aadA5 | 1210/256 | 1999–2017 | 0.000 | 160 | 75 |
| amg_era_matched_ant-2-ia | ant(2″)-Ia | 237/46 | 2012–2017 | 0.000 | 36 | 75 |
| fq_era_matched_aac-6-ib-cr5 | aac(6′)-Ib-cr5 | 2057/570 | 2001–2020 | **0.216** | 466 | 60 |
| fq_era_matched_oqxa | oqxA | 234/61 | 2005–2020 | 0.000 | 32 | 60 |
| fq_era_matched_qnra1 | qnrA1 | 120/14 | 2002–2014 | 0.061 | 13 | 60 |

新颖性普查（`novelty_census_nonbla_v2.json`）：14/14 臂的 held key 均**不在 train 词表**（`held_key_in_train_vocab=False`）、`test_frac_carries_held = 1.000`、`test_frac_any_oov = 1.000`、`test_frac_held_is_only_in_space_gene = 1.000`（纯载体留出，无共载体稀释）。注意 `aac(6′)-Ib-cr5` 的 presence key 按 16 号约定折叠为家族级 `acquired_amr_protein:aac(6')-Ib-cr`。

**必须标注的两点**：`fq_era_matched_aac-6-ib-cr5` 的 year TVD = 0.216，是真实的 era 漂移（其余 13 臂 ≤ 0.061）；`sul_dfr/amg` 空间的 train 侧只排除**本空间内**共载体，空间外共载体不排除，这使 presence 基线相对 bla 臂更强也更保守。

## 3. 步骤 2：逐臂评测结果（logreg，84 行 = 14 臂 × 6 单元格）

状态分布：OK 27 / SINGLE_CLASS_TEST 21 / UNAVAILABLE_CLASS_COUNTS 36。产物 `paired_delta_nonbla_v2.csv`、`cross_domain_replication_v2.csv`、`era_matching_quality_nonbla_v2.csv`、`eval_attestation_v2.json`（全部带 `.sha256`；v1 的 bla 引用行在 v2 复制表中逐值一致）。

| 域 | 臂 | 符号 | OK 格 | 名义翻盘 | 可信翻盘 | max ΔCI_lo | Δ 中位 | n_vec_arm | 供给(全/留出) | 判定 |
|---|---|---|---|---|---|---|---|---|---|---|
| bla(引用) | family_era_matched | CTX-M | 7 | 2 | 1 | 0.199 | −0.135 | 14 | 47/13 | replicated |
| bla(引用) | family_era_matched_tem | TEM | 9 | 2 | 2 | 0.122 | −0.042 | 22 | 40/22 | replicated |
| bla(引用) | family_era_matched_shv | SHV | 9 | 2 | 2 | 0.218 | −0.224 | 51 | 80/49 | replicated |
| 旧非 bla | amg_era_matched_aac-3-iie | aac(3)-IIe | 3 | 2 | **1** | 0.020 | 0.080 | 4 | 12/4 | replicated |
| 旧非 bla | fq_era_matched_qnrs1 | qnrS1 | 4 | 1 | 0 | 0.500 | −0.424 | 1 | 1/1 | not_replicated |
| 旧非 bla | sul_dfr_era_matched_sul2 | sul2 | 5 | 1 | 0 | 0.500 | 0.066 | 7 | 22/7 | not_replicated |
| 旧非 bla | sul_dfr_era_matched_sul1 | sul1 | 2 | 0 | 0 | −0.279 | −0.129 | 9 | 52/9 | not_replicated |
| 旧非 bla | sul_dfr_era_matched_dfra14 | dfrA14 | 3 | 0 | 0 | −0.264 | −0.154 | 4 | 6/3 | not_replicated |
| **新** | amg_era_matched_aac-3-iid | aac(3)-IId | 3 | 0 | 0 | −0.276 | −0.172 | 3 | 12/3 | not_replicated |
| **新** | amg_era_matched_aac-6-ib | aac(6′)-Ib | 2 | 0 | 0 | −0.422 | −0.065 | 3 | 16/3 | not_replicated |
| **新** | amg_era_matched_aac-6-ib-cr5 | aac(6′)-Ib-cr5 | 3 | 0 | 0 | −0.100 | 0.050 | 1 | 1/1 | not_replicated |
| **新** | amg_era_matched_aada1 | aadA1 | 3 | 1 | 0 | 0.136 | 0.073 | 10 | 35/10 | not_replicated |
| **新** | amg_era_matched_aada2 | aadA2 | 4 | 0 | 0 | −0.347 | −0.478 | 3 | 22/3 | not_replicated |
| **新** | amg_era_matched_aada5 | aadA5 | 2 | 0 | 0 | −0.162 | −0.175 | 2 | 10/2 | not_replicated |
| **新** | amg_era_matched_ant-2-ia | ant(2″)-Ia | 1 | 0 | 0 | −0.223 | 0.054 | 1 | 3/1 | not_replicated |
| **新** | fq_era_matched_aac-6-ib-cr5 | aac(6′)-Ib-cr5 | 2 | 0 | 0 | −0.211 | −0.028 | 1 | 1/1 | not_replicated |
| **新** | sul_dfr_era_matched_dfra1 | dfrA1 | 3 | 1 | 0 | 0.200 | 0.156 | 2 | 6/2 | not_replicated |
| **新** | sul_dfr_era_matched_dfra17 | dfrA17 | 1 | 0 | 0 | −0.389 | −0.072 | 2 | 3/2 | not_replicated |
| **新** | sul_dfr_era_matched_dfra5 | dfrA5 | 1 | 0 | 0 | −0.278 | 0.071 | 1 | 3/1 | not_replicated |
| **新** | sul_dfr_era_matched_sul3 | sul3 | 2 | 0 | 0 | −0.326 | −0.077 | 1 | 4/1 | not_replicated |
| **新** | fq_era_matched_oqxa | oqxA | **0** | — | — | — | — | 3 | **107**/3 | **NOT_EVALUABLE** |
| **新** | fq_era_matched_qnra1 | qnrA1 | **0** | — | — | — | — | 1 | 1/1 | **NOT_EVALUABLE** |

`NOT_EVALUABLE` ≠ `NOT_FEASIBLE`：切分本身可行且已冻结（qnrA1 13 个纯载体、oqxA 32 个），但 6 个单元格全部因标签类数不足/单类而无法评价——**样本量不足以建臂**与**建了臂但读不出结果**是两类不同的负结果，本表单列。13 个新符号里没有任何一个出现可信翻盘；非 bla 空间中唯一的可信翻盘仍是旧臂 aac(3)-IIe（1 格，max ΔCI_lo = 0.020，勉强越 0）。

计数差异说明：任务书写"13 个符号"，落盘为 **14 个臂**（`aac(6′)-Ib-cr5` 同时是氨基糖苷与氟喹诺酮空间的符号，两个空间各建一臂，train/test 分别 514/147 与 2057/570）；臂级剂量点相应从"旧 5 + 新 13 = 18"变为 **旧 5 + 新 14 = 19 个非 bla 臂**，加 3 个 bla 引用臂 = **22 臂 / 可评价 20 臂**。

## 4. 步骤 3（主交付）：多样性 ↔ 救援幅度的剂量-响应

### 4.1 三个多样性口径（不可混用）

| 口径 | 定义 | 含义 | 单位警告 |
|---|---|---|---|
| `div_supply_all` | 该符号在全语料中的**不同观测蛋白数**（非 bla：37 号 manifest `protein_sha256`，status=ok；bla：audit_v3 `allele_name` 去重且 feature_eligible） | 家族"供货"总量 | **bla 记的是命名等位，非 bla 记的是提取观测序列，单位不同，只在各自域内比较** |
| `div_supply_test` | 同上，限定在该臂留出基因组 | 留出侧供货 | 同上 |
| `n_vec_arm` / `n_vec_cell` | 留出侧（臂级 / 单元格级）**不同的基因组池化嵌入向量数** | 分类器实际看到的表征多样性 = 机制载荷 | 混合了留出符号变异与空间内其他蛋白的组合差异，故是"机制口径"而非"家族纯度口径" |

三者关系即结论的一半：`div` 高不保证 `n_vec` 高（sul1 供货 52 → 9 向量），`div` 低则 `n_vec` 必然低（供货 1 → 1 向量）。

### 4.2 机制闸门：退化等价性（决定性证据）

在 69 个 OK 单元格上，脚本以 fail-closed 方式校验并**全部通过**（0 例外）：

```
n_vec_cell == 1   ⟺   AUROC_embedding == 0.500（精确）
```

| n_vec_cell | OK 单元格 | 涉及臂 | 名义翻盘 | 可信翻盘 | 可信率 | Wilson 95% CI | Δ AUROC 中位 | max ΔCI_lo | 域 |
|---|---|---|---|---|---|---|---|---|---|
| 1（退化） | 20 | 11 | 3 | **0** | 0.000 | [0.000, 0.161] | 0.000 | 0.500 | bla+nonbla |
| 2 | 11 | 8 | 1 | 1 | 0.091 | [0.016, 0.377] | −0.200 | 0.020 | nonbla |
| 3–5 | 17 | 9 | 3 | 2 | 0.118 | [0.033, 0.343] | −0.042 | 0.218 | bla+nonbla |
| 6–9 | 7 | 3 | 2 | **0** | 0.000 | [0.000, 0.354] | 0.073 | 0.199 | bla+nonbla |
| 10–19 | 7 | 2 | 2 | 2 | 0.286 | [0.082, 0.641] | −0.131 | 0.169 | bla |
| 20+ | 7 | 2 | 1 | 1 | 0.143 | [0.026, 0.513] | −0.270 | 0.048 | bla |

退化层里那 3 次"名义翻盘"是 `AUROC = 0.5 > presence` 的**基线劣于随机**，不是救援；它们的 max ΔCI_lo = 0.500 恰好是常向量的解析签名。6 次可信翻盘逐格（取自 `dose_response_cells.csv`，`credible_flip = true` 的全部行）：

| 臂 | 域 | 种 × 药 | `n_vec_cell` | Δ AUROC | ΔCI_lo |
|---|---|---|---|---|---|
| `family_era_matched`（CTX-M） | bla | E. coli × piperacillin/tazobactam | 11 | +0.5442 | +0.1694 |
| `family_era_matched_shv`（SHV） | bla | E. coli × cefotaxime | 3 | +0.2791 | +0.0956 |
| `family_era_matched_shv`（SHV） | bla | E. coli × ceftazidime | 3 | +0.3267 | +0.2177 |
| `family_era_matched_tem`（TEM） | bla | E. coli × aztreonam | 10 | +0.2585 | +0.1216 |
| `family_era_matched_tem`（TEM） | bla | E. coli × piperacillin/tazobactam | 21 | +0.1088 | +0.0485 |
| `amg_era_matched_aac-3-iie` | **非 bla** | K. pneumoniae × tobramycin | **2** | +0.1337 | +0.0201 |

即 5 次在 bla、1 次在非 bla，`n_vec_cell ∈ {2, 3, 3, 10, 11, 21}`。值得注意的是**唯一的非 bla 救援恰好落在阈上最低多样性格（`n_vec_cell = 2`）**——闸门刚打开的那一档，而不是任何更高的多样性档。

超几何单侧检验（P(6 次可信翻盘全部避开 20/69 个退化格)）= **0.1167**。**这个 p 不承载必要条件**——它只说明"0/20"在小事件数下不足以作为关联证据；必要性的根据是上面那条确定性等价：常向量 → 常数打分 → AUROC ≡ 0.5 → ΔCI_lo > 0 要求 presence 显著低于 0.5。

### 4.3 臂级秩相关（n = 20 可评价臂；B=10,000 bootstrap CI + 置换 p）

| 多样性口径 ↓ / 救援幅度 → | 可信翻盘数 ρ [95% CI] (p / boot_p) | 名义翻盘数 ρ | max ΔCI_lo ρ | Δ 中位 ρ |
|---|---|---|---|---|
| `div_supply_all` | **0.546 [0.124, 0.790]** (0.013 / 0.011) | 0.492 (0.028) | 0.157 (0.509) | −0.177 (0.454) |
| `div_supply_test` | **0.652 [0.308, 0.846]** (0.0018 / 0.0011) | 0.629 (0.003) | 0.289 (0.216) | −0.107 (0.655) |
| `n_vec_arm` | **0.641 [0.251, 0.840]** (0.0023 / 0.0011) | 0.617 (0.004) | 0.295 (0.207) | −0.116 (0.628) |

功效声明：n=20 时 α=0.05 双侧可检出的 |ρ| 下限 **0.444**；n=69（单元格级）为 **0.237**。因此"翻盘**次数**与多样性相关"能过线，而"翻盘**幅度**（max ΔCI_lo、Δ 中位）与多样性相关"全都不显著——救援强度的量级并不随多样性增大。

### 4.4 混杂分解：这条正向关联是谁贡献的

| 层 | n | ρ（`n_vec_arm` ↔ 可信翻盘） | 95% CI | p |
|---|---|---|---|---|
| 合并（bla + 非 bla） | 20 | 0.641 | [0.251, 0.840] | 0.0023 |
| **只在非 bla 域内** | 17 | **0.236** | [0.000, 0.521] | **0.362** |
| 只在非 bla、`div_supply_test` | 17 | 0.263 | [0.000, 0.548] | 0.307 |
| 只在非 bla、`div_supply_all` | 17 | 0.128 | [0.000, 0.347] | 0.623 |
| bla 域内 | 3 | 不可计算（n<4，脚本报 not computed，不填零） | — | — |
| 阈上子集（14 臂 `n_vec_arm≥2`，跨域） | 14 | 0.686 | [0.195, 0.903] | 0.0067 |

bla 三臂 `n_vec_arm` = 14/22/51 且握有 6 次可信翻盘中的 5 次；17 个非 bla 臂 `n_vec_arm` = 1–10，只握有 1 次。合并 ρ 的正值主要由这条域间落差撑起，**不能**读作"同一药物空间内家族越多样越容易救援"。非 bla 域内所有 CI 下界为 0.000，故本数据既不支持域内单调递增，也不足以否定中等强度关联（|ρ| < 0.444 全部在可检出限以下）。

单元格级补充（功效更高，但同一份数据的分层，非独立复现）：`n_vec_cell` ↔ Δ AUROC 全表 ρ = −0.088（p = 0.47，n = 69）、↔ ΔCI_lo ρ = 0.031（p = 0.80）、阈上子集 ρ = 0.024（p = 0.87，n = 49）。

### 4.5 阈值区间与反例

- 闸门位置：`n_vec_cell = 1` 排除（0/20），`n_vec_cell = 2` 即出现救援（1/11）→ **阈值区间被夹在 (1, 2]，且下沿已被现有数据分辨率触到**；再往上无可定位的阈值。
- 上界反例（同一救援指标，多样性更高却不救援）：sul1（供货 52、`n_vec_arm` 9、可信 0）、aadA1（35、10、0）、dfrA14（6、4、0）、SHV `K. pneumoniae/ceftazidime` 单元格（`n_vec_cell` 48，Δ = −0.29，非救援）。
- 下界正例：唯一非 bla 救援 aac(3)-IIe（供货 12、`n_vec_arm` 4、可信 1、max ΔCI_lo = 0.020）——救援出现在**中等**多样性而非最高多样性处；更精确地说，其救援单元格 `K. pneumoniae × tobramycin` 的 `n_vec_cell = 2`，是**全部阈上格中多样性最低的那一档**（见 4.2 逐格表）。
- 极端供货却不成立：oqxA 供货 107（全部臂中最高）但 0 个可评价单元格 → 该臂同时是"供货 ≠ 可评价"的注脚。
- 非单调性由脚本自动判定并给出见证：`non_monotone_above_gate = true`，见证 = 阈上最大 `n_vec_cell` = 48 处可信翻盘数 0。

![dose-response scatter](fig_dose_response_scatter.png)

左：臂级（横轴 `n_vec_arm`，对数；灰带 = 退化臂；纵轴 = 可信翻盘数）。右：单元格级（横轴 `n_vec_cell`，对数；虚线 = 1→2 闸门；黑边点 = 可信翻盘）。

## 5. 双条件律的定量表述（把 H2 从定性升级为可检验形态）

1. **必要条件（形式化）**：令 `V(c)` 为单元格 c 留出侧不同池化嵌入向量数。则
   `可信救援(c) ⇒ V(c) ≥ 2`。本数据 69/69 成立、0 反例；机制为 `V(c)=1 ⇒ 常数打分 ⇒ AUROC ≡ 0.5`。
   在家族层面其近似充分条件表述为"留出符号在留出侧须有 ≥ 2 个不同观测蛋白，且留出基因组之间在该空间还有可区分的蛋白组差异"。
2. **不充分性（量化）**：`V(c) ≥ 2` 后可信救援率仅 12.2%（6/49，CI 5.7–24.2%）；且 `V` 与救援**强度**（max ΔCI_lo / Δ 中位）无关（臂级 p = 0.21 / 0.63；单元格级 p = 0.87）。
3. **剂量-响应形态**：台阶 + 低平台 + 域间落差，**不是**斜线。跨域臂级正向秩相关（ρ ≈ 0.55–0.65，CI 下界 > 0）可检出，但域内（非 bla）不可检出（ρ = 0.13–0.26，p ≥ 0.31）。所以"家族多样性越多→救援越强"在本数据里**只在 bla/非 bla 这一维成立**，而该维同时改变了嵌入宇宙与可评价单元格数，与"剂量"不可分离。
4. 与原 H2 表述的差别：原表述"家族新颖性是救援的必要不充分条件"仍然成立；本轮把"不充分"的来源具体化为**表征退化 + 阈值后低平台**，并给出可复检的数字（0/20、6/49、ρ 表），而非只给臂级 `not_replicated` 计数。

## 6. 限制（如实）

- 非预注册、无多重比较校正：表 4.3 共 12 个检验，其中 4 个 p < 0.05；若按 Bonferroni（阈值 0.05/12 = 0.0042）守住的是 `div_supply_test`↔可信翻盘（0.0018）、`div_supply_test`↔名义翻盘（0.0030）、`n_vec_arm`↔可信翻盘（0.0023）、`n_vec_arm`↔名义翻盘（0.0038）这 4 条，`div_supply_all` 的两条（0.0127 / 0.0275）不守。全部按"未校正"报告，不做事后挑选。
- **模型脆弱性（新增强约束）**：本轮 v2 的 14 个新臂只有 logreg（驱动里 `secondary_model_status = "none"`）。v1 五臂 + bla 对照已有 win4070 canonical 三模型读数（`results/rescue_law_generalization_canonical/`，对账 `results/rf_canonical_v20261104/RECONCILE_H2H3.md`：90 格中仅 2 格移动且全在 rf，logreg/xgb 零漂移，判据翻转 0，m4 本地与 canonical 的 8 条 primary + 15 条 all-model 判定全等），而该读数显示**唯一非 bla 救援臂 aac(3)-IIe 在 rf 与 xgb 下都是 `not_replicated`**（3/1/0）。因此本文"非 bla 域内 17 臂只有 1 次可信翻盘"这个关键点是 **logreg 特有**的，换模型后非 bla 域的可信翻盘数可能是 0。
- 主读数仅 logreg（primary 判定口径不变）；14 个新臂的 rf/xgb 已于 2026-11-05 补 canonical（`results/rescue_law_generalization_v2_canonical/`，两道闸全过；rf/xgb 臂级 14/14 与 14/14 `not_replicated`，可信翻盘 0），既有 logreg 数值未改。
- presence 词表口径比符号级供给更强更保守（train 侧不排除空间外共载体）。
- `fq_era_matched_aac-6-ib-cr5` 的 year TVD = 0.216 是真实 era 漂移，其单元格与其他臂同权汇总需在解读时打折。
- bla 与非 bla 的供给口径不同单位（命名等位 vs 提取观测序列），4.3/4.4 的跨域比较只用于"臂级排序"，不用于"绝对量"。
- `n_vec_*` 混合了留出符号变异与空间内其他蛋白的组合差异：它是机制载荷口径，不是家族纯度口径；两条口径（供货与向量）给出的图景一致，故结论不依赖选取。
- 留出侧供给受"有标签的留出基因组"限制：`amg_era_matched_aada5` 符号级留出供货 2、臂级向量 2（早期用非字符串 join 的探索脚本曾误报 1，正式口径以本产物为准）。

## 7. 遗留 / 下一步

1. **14 个新臂的 canonical rf + xgb**：**已完成（2026-11-05，win4070）**——`results/rescue_law_generalization_v2_canonical/`，与 v1 五臂 `results/rescue_law_generalization_canonical/` 同协议、logreg 未重跑。**下一步**是重跑本剂量-响应层：v1 对账已显示唯一非 bla 救援在 rf/xgb 下消失，所以"阈上低平台"很可能变成"阈上近零平台"，这是当前结论最敏感的未测因素。
2. **直接检验强制留出规模**：对同一符号构造 `V = 1 / 2 / ≥5` 的配对留出（人为下采样留出基因组以满足"留出侧至少 N 个不同观测蛋白"），把第 5 节第 1 条从"观察到的必要条件"升级为"操纵出的因果阈值"。
3. **等位级标签缺口**：非 bla 空间无等位级 MIC 标签，本轮多样性只能到"观测蛋白序列"粒度。
4. `presence_class` 粒度对照（把 16 号 key 折叠到 class/subclass，检验救援是否只是词表 OOV 的伪影）。
5. 染色体点突变（`chromosomal_point:*` 键在 census 里已出现）尚无对应新颖性维度，需要单独一臂族。
6. 高 era 漂移臂（TVD 0.216）宜补一个年份严格不重叠的版本以分离"era 漂移"与"新颖性"。

## 8. 产物与校验

写盘范围（全部在 v2 目录；v1 目录只读）：

| 文件 | sha256 |
|---|---|
| `splits/`（14 臂四件套 + availability×3 + arm_plan_v2.json，各带 `.sha256`） | `arm_plan_v2.json` = `10d412492273a882b6ab5a2b2abc070b445a4beaf7e2c567553c0d6b1cbceacf` |
| `labels_{amg,fq,sul_dfr}_extractable_genome_drug.csv`（v1 字节校验副本） | `amg` = `88a3b57dafc96fe3ec684ee63220907380f26ad8ce26de2947f6c3ef3a409e42` |
| `paired_delta_nonbla_v2.csv` | `f1b69eba73c1a685b1da2707bc7ca7d32bd959fdd9624e0c078b2f5700a98e54` |
| `cross_domain_replication_v2.csv` | `2391092e3e64a007daaa64b9f35e9fb57eab63de727078262e6d8372ef9f7366` |
| `era_matching_quality_nonbla_v2.csv` | `a2b08fb0f0579a3c12f066ce83ec300998a320c8a5278c581c8f07fbc202a5d6` |
| `novelty_census_nonbla_v2.json` | `50d589e2581cdd9c8babec2fbdce5be1031e8ea970cadba573408d5a97bf2bc3` |
| `provenance_generalization_v2.json`（canonical 注后重签） | `75029415da7fa7fd5a3564716f402646baaa8fb1106e5e50c1119e708de719a2` |
| `results/rescue_law_generalization_v2_canonical/`（rf/xgb canonical 树：50 件 / 485,808 B，`SHA256SUMS` 49 条，含 phase2 与 gates） | 见该目录 `SHA256SUMS`（逐件 sha256） |
| `eval_attestation_v2.json` | `87ade4bdc26b7376bd0058400f0882e73fed158237019560d72323a876df8680` |
| `dose_response_diversity.csv`（22 臂） | `cab742d36cce327912a0fc9cfdb448853999ddb3abfaa8278342a15f3e97a325` |
| `dose_response_cells.csv`（69 OK 单元格） | `60be470cb8aec8ba3d01e326a47150296bdcef0ee33b3b74ebd26750c93bb9b3` |
| `dose_response_stratified.csv` | `7e431ad03962792f7c9e71f7738669b9b0e2729348b721c9ee01999194db6181` |
| `dose_response_stats.json` | `015a0215ae5d221ebb3351cba68869f4d2804420ec297e7983f9fc12bfa2c212` |
| `fig_dose_response_scatter.png` | `d360ab9e6a77637c5c2eb45a4fdf762a5117d66cbd7fd2010e73e3c70eead591` |
| `provenance_dose_response_v2.json`（输入/切分逐项 sha + 统计 + 限制） | `5d9e219438b56cb7d8c0517e4910fbfca46cc0129e21d80510fa4f7c1af64467` |
| `rescue_law_generalization_v2_report.md`（本报告） | 见同目录 `.sha256` sidecar（自引用，故只在校验侧车，不在表内写值） |

**列口径注（重要，避免误读）**：`dose_response_diversity.csv` 的 `n_test_genomes` 数的是该臂**留出侧基因组数**（切分 csv 中 `split == "test"` 的行；bla 三臂 = 417 / 1005 / 2610，逐臂与 40/41 号切分产物一致）。它与 `era_matching_quality_nonbla_v2.csv` 的 `n_test_rows` **不是同一个量**：后者数的是 genome × drug **标签行数**（同一臂可以一行基因组贡献多个药物标签，例：`dfrA1` 72 基因组 vs 81 标签行、`aadA1` 405 vs 580）。两者相差是口径差而非数据矛盾；本轮把前者的列名由 `n_test_rows` 改为 `n_test_genomes` 以消除歧义（改名列只影响该 csv 与其 sidecar，其余数值逐字节不变，重跑后 `dose_response_cells/stratified/stats.json/fig` 四个 sha 保持不变即确定性旁证）。

代码：`scripts/41_nonbla_holdout_splits_v2.py`（切分）、`experiments/rescue_law_generalization_v2_eval.py`（评测驱动）、`experiments/rescue_law_generalization_v2_dose_response.py`（剂量-响应）；三者均带 `--self-check`。日志：`logs/rescue_law_v2_splits_20261104.log`、`logs/rescue_law_v2_eval_20261104.log`。

复现：

```bash
cd amr-plm
.venv/bin/python scripts/41_nonbla_holdout_splits_v2.py                    # 步骤 1
.venv/bin/python experiments/rescue_law_generalization_v2_eval.py          # 步骤 2（logreg，B=10000）
.venv/bin/python experiments/rescue_law_generalization_v2_dose_response.py # 步骤 3+4（只读产物）
```

## 9. 与并行批次的交界（写盘范围自证）

- 本任务**未向 v1 目录写入任何文件**。收尾复核：对 `results/rescue_law_generalization/` 全部 40 个 `.sha256` sidecar 与其目标文件逐一重算摘要，**0 处失配**；`paired_delta_nonbla.csv`、`cross_domain_replication.csv`、五臂 `splits/`、`embeddings/` 均为原状。
- `git status` 显示 v1 的 `provenance_generalization.json`（+sidecar）与 `rescue_law_generalization_report.md`（+sidecar）为 M：这是**并行 canonical 对账批次**插入的注解（provenance 末尾追加 `rf_canonical_status` / `canonical_dir` / `reconciliation` 三个键；报告首行加 canonical 对账横幅），**既有数字逐字未改**，与本任务无关。本报告的 §6 模型脆弱性引用了该批次的读数。
- 本任务新增的未跟踪代码文件只有 4 个：`scripts/41_nonbla_holdout_splits_v2.py`、`experiments/rescue_law_generalization_v2_eval.py`、`experiments/rescue_law_generalization_v2_dose_response.py`、`tests/test_nonbla_holdout_v2.py`；`results/` 下产物按仓库惯例 gitignored、由脚本再生 + sidecar 留痕。
- 门（两道都在**改列名后的最终代码**上复跑，且改前也各跑过一次、计数与耗时一致）：`.venv/bin/ruff check scripts experiments tests` 通过；第 1 层 CI 一致性 `.venv-ci/bin/pytest -q -m "not slow"` **698 passed / 7 skipped / 1 deselected（179.34 s）**；第 2 层全量 `.venv/bin/pytest -q -m "not slow"` **702 passed / 3 skipped / 1 deselected（189.44 s，torch 在环）**。新测试 `tests/test_nonbla_holdout_v2.py` 在两层各 **5 passed**。层间计数差（698/7 vs 702/3）是重依赖 skip / importorskip 的既有三层分工，非本轮引入。`tests/test_ci_hygiene.py` 的两张白名单（`SCRIPTS_UNDER_TEST`、`RULE6_ARTIFACT_LOADS`）**未新增条目**——新测试走 subprocess `--self-check`（纯合成输入，不碰 gitignored 产物），因此不触发规则 4/6 的登记义务。
