# 群内 / 谱系内 presence_margin 剂量律：跨家族检验

日期 2026-11-06 · base commit `90e72ca` · post-hoc 探索性分析

## 问题

在 `rescue_contrib` 上，`presence_margin` 的**群内（cell 固定效应）**斜率是否在 ctxm、shv、tem 三家族同向为负？若为负，其量级与不确定性如何，并在吸收谱系构成后是否仍成立？

## 数据

- 输入：`results/ctxm_axis_semantics/per_genome_annotated.csv`（6909 行，sha256 `1abbb407a3dd8e476bceee9bb50a037a38a0611964797acee924e74286ec0cd1`）
- 家族行数：ctxm 644 / shv 1067 / tem 5198
- `cell` 与 `lineage_stratum` 为冻结的 descriptive 原型指派（frozen B4b.2c descriptive prototype assignment），非重新聚类结果
- 谱系纳入阈值：n_genomes >= 10
- `--prereg` 行数校验：`shv_ctxm_newaxis_per_genome.csv` 1711 行（预期 1711）
- `--prereg` 行数校验：`tem_newaxis_per_genome.csv` 5198 行（预期 5198）

## 方法

**1. 逐家族组内 FE。** 对每个家族取子集，先按 `cell` 对 `presence_margin` 与 `rescue_contrib` 去均值，再按 `lineage_stratum` 对已去均值变量二次去均值，对二次去均值后的点做 OLS 取斜率；`group_fe_z` 为同一流程作用于 `margin_z_cell` / `rescue_z_cell`。置信区间由**按 `cell` 整块重采样**的分层 bootstrap 给出（重采样内重跑完整两次去均值链），百分位 2.5/97.5。

**2. 逐谱系斜率。** 对 `family × lineage_stratum` 中 `lineage_stratum != none` 且 n_genomes >= 10 的层，做单层 cell FE 斜率与 cell 聚类 bootstrap；层内 genome 数不足者跳过。

**3. pooled 两层 FE。** 三族拼接后构造 `family::cell` 与 `family::lineage_stratum`；先按 `family::cell` 去均值，再按 `family::lineage_stratum` 对已去均值变量二次去均值，OLS 取斜率；bootstrap 按 `family::genome_id` 整块重采样。另做 3 个 leave-one-family-out 点估计 + 同口径 CI。

**重采样设置。** B = 2000，seed = 42（post-hoc 口径，非主结果 B=10,000 协议）。

**判定规则（预注册于本脚本常量 `TIER_RULE`）。**

> tier1_consistent_negative: 三族 group_fe_raw 均 beta<0 且 95% CI 上界<0，且 pooled beta 的 CI 上界<0；tier3_positive_in_at_least_one_family: 任一族 group_fe_raw beta>0（与剂量律方向相反）；tier2_partial: 其余情形（仅部分族为负，或 pooled CI 覆盖 0），逐族符号在 CSV 与报告中列出。

## 结果 1：逐家族组内 FE

| family | model | beta | 95% CI | n_rows | n_genomes | n_groups | n_fit |
|---|---|---|---|---|---|---|---|
| ctxm | group_fe_raw | -0.0070 | [-0.5724, +0.6127] | 644 | 199 | 7 | 644 |
| ctxm | group_fe_z | -0.0170 | [-0.0804, +0.0507] | 644 | 199 | 7 | 644 |
| shv | group_fe_raw | -0.1732 | [-0.4782, +0.1341] | 1067 | 470 | 9 | 1067 |
| shv | group_fe_z | -0.0494 | [-0.1039, +0.0041] | 1067 | 470 | 9 | 1062 |
| tem | group_fe_raw | -0.8050 | [-0.9760, -0.6406] | 5198 | 1321 | 9 | 5198 |
| tem | group_fe_z | -0.3599 | [-0.3861, -0.3335] | 5198 | 1321 | 9 | 5194 |

## 结果 2：逐谱系斜率（cell FE，原始口径）

| family | lineage | n_genomes | beta | 95% CI | degenerate |
|---|---|---|---|---|---|
| ctxm | CTX-M-1 | 125 | -0.3219 | [-0.9147, +0.2908] | False |
| ctxm | CTX-M-9 | 66 | -1.9238 | [-5.2012, +0.7512] | False |
| shv | ESBL | 54 | +0.5808 | [-0.0839, +1.1203] | False |
| shv | broad_spectrum | 369 | -0.7028 | [-1.2000, -0.2112] | False |
| shv | other | 12 | -2.9680 | [-12.7050, +7.0554] | False |
| tem | ESBL | 10 | -1.0015 | [-5.7562, +2.8813] | False |
| tem | IRT | 46 | -0.0493 | [-0.9154, +1.0577] | False |
| tem | broad_spectrum | 1241 | -0.8408 | [-1.0060, -0.6604] | False |

- 8 个谱系层中 beta 有限者 8 个，为负 7 个；beta 中位数 -0.7718。

## 结果 3：pooled 两层 FE 与 leave-one-family-out

| 口径 | beta | 95% CI | n / n_genomes |
|---|---|---|---|
| pooled（三族） | -0.6459 | [-0.8022, -0.4834] | n=6909 |
| 去掉 ctxm | -0.6979 | [-0.8657, -0.5389] | n_genomes=1791 |
| 去掉 shv | -0.7337 | [-0.8984, -0.5521] | n_genomes=1520 |
| 去掉 tem | -0.1193 | [-0.3649, +0.1482] | n_genomes=669 |

## 档位判定

**tier2_partial**

- ctxm: group_fe_raw beta -0.0070，CI [-0.5724, +0.6127] → 显著为负 = False
- shv: group_fe_raw beta -0.1732，CI [-0.4782, +0.1341] → 显著为负 = False
- tem: group_fe_raw beta -0.8050，CI [-0.9760, -0.6406] → 显著为负 = True
- pooled: beta -0.6459，CI [-0.8022, -0.4834] → 零被排除 = True

## 与既有 ctxm 口径对照（引用，未重算）

- `results/ctxm_axis_semantics/` 已报告：CTX-M `group_fe_raw` = −0.0070 [−0.6128, +0.5994]，`group_fe_z` = −0.0170 [−0.0855, +0.0485]，`raw_cell_demeaned`（cell 层塌缩口径）= +0.8599 [+0.1930, +1.4840]。
- 本脚本 `group_fe_raw` / `group_fe_z` 与上述两列同口径；`raw_cell_demeaned` 属于 cell 层塌缩，不在本脚本输出中，不可直接比较。

## 局限

1. **post-hoc 探索性**：本分析在既有基准判定之后发起，B=2000、单 seed；不满足主结果 B=10,000 + 3-seed 协议，不得当作确认性证据。
2. **cell / lineage 标签是冻结的 descriptive 原型指派**，非独立重新聚类；标签误差会以群内方差形式进入斜率。
3. **物种构成混杂**：家族内物种分布不均，cell 固定效应只吸收被定义的 cell 层，未控制物种或样本年限。
4. **两阶段顺序去均值**（cell 后 lineage）不严格等价于双维 within 变换；本分析将其作为描述性近似，未迭代至收敛。
5. **CTX-M 仅 2 条谱系**达到 n >= 10，谱系结论主要由 shv / tem 提供。
6. NaN 以 `nan` 显示；`n_fit` 为斜率实际参与拟合的行数。

