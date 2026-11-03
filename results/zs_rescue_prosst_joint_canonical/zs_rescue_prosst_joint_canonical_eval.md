# 研究 D2：零样本打分方案升级 + 救援格画像（zs_rescue_v2）

- 切分：family（frozen，labels sha `38a5a4f6ea59016c…`）；物种：Escherichia coli；模型：logreg, rf, xgb；seeds 42,43,44；grouped paired bootstrap B=10000（seed 42，单位 genome_id）；执行机 lessray-JiguangX-Series-GM6AQ7C。
- 四路特征与 Δ 定义、质量闸（presence/embedding vs 研究 A canonical，容差 ±1e-03）与 zs_07 完全一致；质量闸全部通过。
- 方案条目 7 个：indep_ambdist, indep_ambloop, indep_ctxm14dms, indep_esmc-600m, indep_prosst2048, joint_esmc-6b, joint_prosst2048。
- 方案映射（任务措辞 → 条目）：① independent marginal = `indep`（家族 WT 参照）；② WT-marginal 换参照 = `gnn`（最近邻等位作参照）/ `indep`（每家族 WT）/ `cons`（按家族共识代表「全局共识」——跨家族序列不可比，全局共识不可定义）；③ Δembedding = `demb`（train 侧等位 S/R 多数票学方向，无测试标签）；④ OOF 集成 = `ens`（train 基因组级方案 z 均值的 L2 logreg，OOF，截距丢弃）；基线 `joint_esmc-6b` = 研究 D1 的 joint masked-marginal。

## 方案对比（14 边缘格补活计数）

补活定义与 D1 相同：边缘格上 Δ(emb+zs vs presence) 的 95% CI 下界 > 0。

| entry | scheme | n_rescued/14 | mean Δ_edge | n_neg_edge | mean Δ_OK(24) | n_pos_OK | n_neg_OK | n_NO_DIR_drugs |
|---|---|---|---|---|---|---|---|---|
| indep_ambdist | indep | 1 | -0.078 | 3 | +0.089 | 9 | 3 | 0 |
| indep_ambloop | indep | 2 | -0.051 | 2 | +0.128 | 11 | 3 | 0 |
| indep_ctxm14dms | indep | 1 | -0.074 | 3 | +0.096 | 10 | 3 | 0 |
| indep_esmc-600m | indep | 4 | +0.017 | 2 | +0.122 | 11 | 2 | 0 |
| indep_prosst2048 | indep | 3 | -0.013 | 1 | +0.083 | 9 | 2 | 0 |
| joint_esmc-6b | joint | 3 | +0.005 | 1 | +0.113 | 10 | 2 | 0 |
| joint_prosst2048 | joint | 3 | -0.019 | 1 | +0.103 | 10 | 1 | 0 |

## 边缘格明细（✓ = 补活 CI_lo>0；✗ = 显著为负 CI_hi<0；· = 不显著）

边缘格 = canonical `paired_delta_vs_presence_family.csv` Escherichia coli OK 行 ΔCI_lo ≤ 0 者，共 **14** 格（本脚本 fail-closed 校验 = 14）。

| drug | model | canon Δ(emb) | indep_ambdist | indep_ambloop | indep_ctxm14dms | indep_esmc-600m | indep_prosst2048 | joint_esmc-6b | joint_prosst2048 |
|---|---|---|---|---|---|---|---|---|---|
| aztreonam | logreg | -0.121 [-0.344,+0.120] | · -0.163 | ✓ +0.275 | · -0.121 | ✓ +0.248 | ✓ +0.292 | ✓ +0.283 | ✓ +0.292 |
| aztreonam | rf | -0.081 [-0.285,+0.146] | · -0.085 | · -0.085 | · -0.092 | · -0.085 | · -0.085 | · -0.085 | · -0.085 |
| aztreonam | xgb | -0.158 [-0.322,+0.018] | ✗ -0.331 | · -0.158 | · -0.158 | ✗ -0.242 | ✗ -0.196 | · -0.158 | ✗ -0.287 |
| cefotaxime | logreg | -0.364 [-0.775,+0.064] | · -0.280 | · -0.059 | ✗ -0.421 | ✗ -0.317 | · -0.171 | ✗ -0.480 | · -0.169 |
| cefotaxime | rf | +0.001 [-0.124,+0.133] | · +0.063 | · +0.063 | · +0.064 | · +0.063 | · +0.063 | · +0.063 | · +0.063 |
| cefotaxime | xgb | -0.096 [-0.398,+0.229] | · -0.060 | · -0.084 | · -0.084 | · -0.060 | · -0.107 | · -0.072 | · -0.107 |
| ceftazidime | logreg | -0.308 [-0.400,-0.212] | ✗ -0.387 | ✗ -0.350 | ✗ -0.303 | ✓ +0.176 | ✓ +0.127 | · +0.029 | ✓ +0.134 |
| ceftazidime | rf | -0.242 [-0.353,-0.129] | ✓ +0.258 | ✓ +0.302 | ✓ +0.304 | ✓ +0.257 | ✓ +0.258 | ✓ +0.257 | ✓ +0.256 |
| ceftriaxone | logreg | -0.199 [-0.298,-0.088] | ✗ -0.159 | · -0.323 | ✗ -0.199 | · -0.384 | · -0.327 | · -0.347 | · -0.335 |
| ceftriaxone | rf | +0.064 [-0.274,+0.629] | · -0.012 | · -0.012 | · -0.012 | · -0.012 | · -0.012 | · -0.012 | · -0.012 |
| ceftriaxone | xgb | +0.010 [-0.447,+0.494] | · +0.010 | · +0.010 | · +0.010 | · +0.010 | · +0.010 | · +0.010 | · +0.010 |
| ertapenem | xgb | +0.000 [+0.000,+0.000] | · +0.000 | · +0.000 | · +0.000 | · +0.000 | · +0.000 | · +0.000 | · +0.000 |
| meropenem | logreg | -0.032 [-0.121,+0.060] | · +0.053 | ✗ -0.293 | · -0.029 | ✓ +0.585 | · -0.029 | ✓ +0.585 | · -0.029 |
| meropenem | xgb | +0.000 [+0.000,+0.000] | · +0.000 | · +0.000 | · +0.000 | · +0.000 | · +0.000 | · +0.000 | · +0.000 |

## 救援格画像（part B）

### 画像特征（14 边缘格）

| drug | model | canon_delta_emb | canon_ci_lo | mean_seqdist | mean_n_mut | mean_wt_identity | mean_n_alleles | mean_n_oov | presence_margin | rescued_n |
|---|---|---|---|---|---|---|---|---|---|---|
| aztreonam | logreg | -0.121 | -0.344 | 1.000 | 0.809 | 0.879 | 1.000 | 1.000 | 0.434 | 5 |
| aztreonam | rf | -0.081 | -0.285 | 1.000 | 0.809 | 0.879 | 1.000 | 1.000 | 0.419 | 0 |
| aztreonam | xgb | -0.158 | -0.322 | 1.000 | 0.809 | 0.879 | 1.000 | 1.000 | 0.252 | 0 |
| cefotaxime | logreg | -0.364 | -0.775 | 1.000 | 0.720 | 0.867 | 1.003 | 1.003 | 0.417 | 0 |
| cefotaxime | rf | 0.001 | -0.124 | 1.000 | 0.720 | 0.867 | 1.003 | 1.003 | 0.433 | 0 |
| cefotaxime | xgb | -0.096 | -0.398 | 1.000 | 0.720 | 0.867 | 1.003 | 1.003 | 0.476 | 0 |
| ceftazidime | logreg | -0.308 | -0.400 | 1.000 | 0.745 | 0.867 | 1.004 | 1.004 | 0.408 | 3 |
| ceftazidime | rf | -0.242 | -0.353 | 1.000 | 0.745 | 0.867 | 1.004 | 1.004 | 0.375 | 7 |
| ceftriaxone | logreg | -0.199 | -0.298 | 1.000 | 0.965 | 0.885 | 1.000 | 1.000 | 0.405 | 0 |
| ceftriaxone | rf | 0.064 | -0.274 | 1.000 | 0.965 | 0.885 | 1.000 | 1.000 | 0.417 | 0 |
| ceftriaxone | xgb | 0.010 | -0.447 | 1.000 | 0.965 | 0.885 | 1.000 | 1.000 | 0.451 | 0 |
| ertapenem | xgb | 0.000 | 0.000 | 1.000 | 0.867 | 0.874 | 1.000 | 1.000 | 0.496 | 0 |
| meropenem | logreg | -0.032 | -0.121 | 1.000 | 0.753 | 0.872 | 1.003 | 1.003 | 0.500 | 2 |
| meropenem | xgb | 0.000 | 0.000 | 1.000 | 0.753 | 0.872 | 1.003 | 1.003 | 0.499 | 0 |

### 分层判别表（特征按 14 格中位数二分；描述性，n 小）

| feature | entry | low rescue (n) | high rescue (n) | rate_low | rate_high |
|---|---|---|---|---|---|
| canon_delta_emb | indep_ambdist | 1/7 | 0/7 | 0.14 | 0.00 |
| canon_delta_emb | indep_ambloop | 2/7 | 0/7 | 0.29 | 0.00 |
| canon_delta_emb | indep_ctxm14dms | 1/7 | 0/7 | 0.14 | 0.00 |
| canon_delta_emb | indep_esmc-600m | 3/7 | 1/7 | 0.43 | 0.14 |
| canon_delta_emb | indep_prosst2048 | 3/7 | 0/7 | 0.43 | 0.00 |
| canon_delta_emb | joint_esmc-6b | 2/7 | 1/7 | 0.29 | 0.14 |
| canon_delta_emb | joint_prosst2048 | 3/7 | 0/7 | 0.43 | 0.00 |
| mean_seqdist | indep_ambdist | — | — | — | —（特征恒定，无法分层） |
| mean_seqdist | indep_ambloop | — | — | — | —（特征恒定，无法分层） |
| mean_seqdist | indep_ctxm14dms | — | — | — | —（特征恒定，无法分层） |
| mean_seqdist | indep_esmc-600m | — | — | — | —（特征恒定，无法分层） |
| mean_seqdist | indep_prosst2048 | — | — | — | —（特征恒定，无法分层） |
| mean_seqdist | joint_esmc-6b | — | — | — | —（特征恒定，无法分层） |
| mean_seqdist | joint_prosst2048 | — | — | — | —（特征恒定，无法分层） |
| mean_n_mut | indep_ambdist | 1/7 | 0/7 | 0.14 | 0.00 |
| mean_n_mut | indep_ambloop | 1/7 | 1/7 | 0.14 | 0.14 |
| mean_n_mut | indep_ctxm14dms | 1/7 | 0/7 | 0.14 | 0.00 |
| mean_n_mut | indep_esmc-600m | 3/7 | 1/7 | 0.43 | 0.14 |
| mean_n_mut | indep_prosst2048 | 2/7 | 1/7 | 0.29 | 0.14 |
| mean_n_mut | joint_esmc-6b | 2/7 | 1/7 | 0.29 | 0.14 |
| mean_n_mut | joint_prosst2048 | 2/7 | 1/7 | 0.29 | 0.14 |
| mean_wt_identity | indep_ambdist | — | — | — | —（特征恒定，无法分层） |
| mean_wt_identity | indep_ambloop | — | — | — | —（特征恒定，无法分层） |
| mean_wt_identity | indep_ctxm14dms | — | — | — | —（特征恒定，无法分层） |
| mean_wt_identity | indep_esmc-600m | — | — | — | —（特征恒定，无法分层） |
| mean_wt_identity | indep_prosst2048 | — | — | — | —（特征恒定，无法分层） |
| mean_wt_identity | joint_esmc-6b | — | — | — | —（特征恒定，无法分层） |
| mean_wt_identity | joint_prosst2048 | — | — | — | —（特征恒定，无法分层） |
| presence_margin | indep_ambdist | 1/7 | 0/7 | 0.14 | 0.00 |
| presence_margin | indep_ambloop | 1/7 | 1/7 | 0.14 | 0.14 |
| presence_margin | indep_ctxm14dms | 1/7 | 0/7 | 0.14 | 0.00 |
| presence_margin | indep_esmc-600m | 2/7 | 2/7 | 0.29 | 0.29 |
| presence_margin | indep_prosst2048 | 2/7 | 1/7 | 0.29 | 0.14 |
| presence_margin | joint_esmc-6b | 1/7 | 2/7 | 0.14 | 0.29 |
| presence_margin | joint_prosst2048 | 2/7 | 1/7 | 0.29 | 0.14 |
| mean_n_alleles | indep_ambdist | — | — | — | —（特征恒定，无法分层） |
| mean_n_alleles | indep_ambloop | — | — | — | —（特征恒定，无法分层） |
| mean_n_alleles | indep_ctxm14dms | — | — | — | —（特征恒定，无法分层） |
| mean_n_alleles | indep_esmc-600m | — | — | — | —（特征恒定，无法分层） |
| mean_n_alleles | indep_prosst2048 | — | — | — | —（特征恒定，无法分层） |
| mean_n_alleles | joint_esmc-6b | — | — | — | —（特征恒定，无法分层） |
| mean_n_alleles | joint_prosst2048 | — | — | — | —（特征恒定，无法分层） |
| mean_n_oov | indep_ambdist | — | — | — | —（特征恒定，无法分层） |
| mean_n_oov | indep_ambloop | — | — | — | —（特征恒定，无法分层） |
| mean_n_oov | indep_ctxm14dms | — | — | — | —（特征恒定，无法分层） |
| mean_n_oov | indep_esmc-600m | — | — | — | —（特征恒定，无法分层） |
| mean_n_oov | indep_prosst2048 | — | — | — | —（特征恒定，无法分层） |
| mean_n_oov | joint_esmc-6b | — | — | — | —（特征恒定，无法分层） |
| mean_n_oov | joint_prosst2048 | — | — | — | —（特征恒定，无法分层） |

## 口径与已知限制

- 等位分数口径见各方案 provenance（`results/zs_rescue_v2/scores/*.provenance.json`）；`indep`/`gnn`/`cons` 为独立边缘（同参照背景 log-softmax Δ，gnn/cons 在等长换参照上按序列差异位重算 wt），`demb` 方向优先用 train 侧 S/R 多数票等位标签、方向退化时回退 train 携带池（provenance 的 direction_rule 逐药记录），`ens` 权重只在 train 基因组上 OOF 拟合——均不见测试标签。
- 新颖度度量：mean_seqdist（等位到 train 最近同长等位的 1−identity）在本 family 折上恒为 1.0（test 全部为 CTX-M，长 291；train 只有 SHV/TEM，长 286，按构造无同长邻居）——分层表按近常量规则标 DEGENERATE；held-out 家族内部的新颖度由 mean_n_mut / mean_wt_identity（对家族 WT）承担。n_oov 在 test 基因组均值 ≈1（held-out 等位不在 train presence 词表），同为折构造产物、不构成独立信号来源。
- 跨机 RF 数值分歧见 D1 记录；本评测在 canonical 同机（win4070）执行，presence/embedding 质量闸位级通过。
- 14 格分层为描述性判别，不作显著性声明；不改任何既有数字（D1 腿经 --d1-ref 一致性闸：通过）。

输入/产物 sha256 与机器署名见 provenance.json；未做 git commit（按任务要求）。
