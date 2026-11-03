# G3b 多打分器融合 · 位点分组 OOF 正规验证（scorer_fusion_validated）

日期：2026-11-04（UTC 2026-11-03T19:00 产出）· 机器：m4air（arm64, python 3.12.14,
numpy 2.5.3 / pandas 3.0.6 / sklearn 1.9.1）· 脚本：`scripts/rv12_scorer_fusion_validated.py`
（sha256 `aafdc5810c25d2d6a5e42b3976d66279ae670830501cc0f0d500921971fdb8c1`）

## 问题

tied 口径下的 in-sample 融合数字（`results/g3b_kpc2/scorer_fusion_tied.csv`）显示
greedy 前向选择 6B+ProSST 得 AUROC 0.7628，高于 6B 单打 0.7578；z-mean4 融合
0.7458。但这些融合器的参数（z 缩放 / ECDF / logistic 权重 / greedy 集合本身）都是在
**同一批位点**上拟合的，属 in-sample 乐观值。本验证回答：**在任何融合参数只见
训练位点的前提下，OOF 融合还打不打得过 6B 单打？**

## 协议（fail-closed，全量口径）

- 数据：KPC-2 全扫描 n=5567（有益 37），293 个连续位点组。
- 外折：`GroupKFold(10)` 按 `sequential_pos` 分组（行按 (位点, 变异) 排序，无 shuffle）
  ——测试位点的任何信息不进入训练。
- 只在训练位点上学习的成分：z 参数、rank ECDF、logit stack（L2 logistic, C=1,
  balanced）、greedy 前向选择（折内再套 `GroupKFold(5)` 内层位点分组 CV 做准则）。
- 效应量：paired site-grouped bootstrap **B=10,000**，seed=20261015，
  单元=位点组；单类退化抽样跳过（本次 0 退化）。Δ 一律对 **6B 单打**（锚）。
- 口径自校验（不通过即 abort）：重算 6B = 0.7577611064952837 与 pinned 一致；
  重算 ProSST-tied = 0.7094032549728753 与 pinned 一致。
- 产物：`fusion_validated_oof.csv`、`oof_predictions.csv`（逐变异 OOF 分数）、
  `greedy_selections.csv`、`fusion_validated_provenance.json`（各带 .sha256 sidecar）。

## Headline（OOF AUROC，Δ vs 6B 单打，95% CI）

| 方法 | OOF AUROC | Δ vs 6B | Δ 95% CI | 判定 |
|---|---|---|---|---|
| single__esmc-6b（锚） | 0.757761 | 0 | — | — |
| single__esmc-600m | 0.734375 | −0.02339 | [−0.04571, −0.00269] | **显著劣** |
| single__esm2-650m | 0.705515 | −0.05225 | [−0.07896, −0.02733] | **显著劣** |
| single__prosst-2048（tied） | 0.709403 | −0.04836 | [−0.14578, +0.05759] | 劣、不显著 |
| fusion__zscore_mean_4_oof | 0.746117 | −0.01164 | [−0.03217, +0.00705] | 不显著（点值劣） |
| fusion__rank_mean_4_oof | 0.746305 | −0.01146 | [−0.03534, +0.01080] | 不显著（点值劣） |
| fusion__logreg_stack4_oof | 0.737540 | −0.02022 | [−0.05411, +0.01181] | 不显著（点值劣） |
| fusion__greedy_fwd_oof（全流程） | 0.739722 | −0.01804 | [−0.04262, +0.00631] | 不显著（点值劣） |
| fusion__fixed_6b+prosst_zmean_oof* | 0.762881 | +0.00512 | [−0.03168, +0.04247] | **不显著**（参照行†） |

\* 该行 z 参数按折 OOF 拟合，但**融合集合 {6B, ProSST} 本身是 in-sample 选出的**，
只能作「若集合是对的」的上界参照，不能作主结果。
† WT-LR 参照点 0.737176（`g3b_wtlr_delta_ci_B10000_tied.csv`，仅点值对照，
未重推 per-mutant WT-LR）。

## greedy 折内选择明细

10 折中 9 折的内层准则选中 `esmc-6b+prosst-2048`（内层 OOF 0.749–0.763），
仅 fold 5 选中 6B 单打（内层 0.818）。然而全流程 greedy 的外折 OOF 反而降到
0.7397：内层准则对「6B+ProSST 优于 6B」的排序在留出位点上不成立——
in-sample greedy 的 0.7628 增益**未复现**。

## 结论（照实报，堵过度声明）

1. **没有任何融合器在位点分组 OOF 口径下显著优于 6B 单打**：四个可训练融合
   （z-mean / rank-mean / logreg-stack / greedy 全流程）点值全部**低于** 6B，
   ΔCI 全部过零或为负；唯一点值为正的 fixed-6B+ProSST 行（+0.0051，
   CI [−0.0317, +0.0425]）其集合系 in-sample 选出，不构成证据。
2. tied in-sample 的「6B+ProSST 0.763 > 6B 0.758」是**选择偏差**：293 位点上
   用同批数据既选集合又评效果。
3. **G3b 多打分器维度以 6B 单打为准**；后续报告与 LOG.md 引用融合数字时
   必须带本验证口径（不得引用 in-sample 0.7628 作泛化增益）。
4. 阴性结果如实记录，不改口径、不挑折（AGENTS.md 统计规矩）。

## 复现

```bash
.venv/bin/python scripts/rv12_scorer_fusion_validated.py   # 默认正式口径 B=10,000
# 日志：logs/rv12_fusion_validated_20261104.log；产物目录本路径，拒绝覆盖已存在产物
```
