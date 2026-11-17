# G4 历史五档汇总与当前采用边界

2026-11-18说明：下方是历史权重及当时输入的汇总，原“终版”仅保留为历史标题。
它不是纠错后的全G4结果，也不替代当前各档位的独立验收。
旧表的任务/基线选择口径与修复后FT03逐基线51/24个比较不同，不得直接合并分母。
旧family/time栏中的“TOST”按实际执行属于95%区间位置分类，不能当作正式等效检验。
修复后tier1九格的正式统计是另一批证据；本页旧表不会因此获得重新认证。
现行范围见[执行方案](../docs/next_execution_plan_2026-11-15.md)及
[FT03汇总与限制](../docs/ft03_evidence_overview_2026-11-18.md)。

原表、数字、注释及历史来源逐字保留：

<details>
<summary>历史G4汇总全文（不是当前验收结果）</summary>

# G4 微调经济学五档总表（终版）

口径：presence 基线在 ft 测试人群重拟合，grouped paired bootstrap B=10,000，ΔCI_lo>0 为严格翻盘；每格取 presence 三模型中最优行。

## tier1_frozen600m_head

| 格 | ft AUROC | presence | Δ | CI_lo | CI_hi | 判定 |
|---|---|---|---|---|---|---|
| Escherichia coli aztreonam | 0.9249 | 0.9741 | -0.0492 | -0.1047 | -0.0096 | 显著劣于基线 |
| Escherichia coli ceftazidime | 0.9444 | 0.9737 | -0.0293 | -0.0498 | -0.0115 | 显著劣于基线 |
| Klebsiella pneumoniae ertapenem | 0.9633 | 0.9891 | -0.0258 | -0.0465 | -0.0093 | 显著劣于基线 |
| Klebsiella pneumoniae meropenem | 0.9568 | 0.9839 | -0.0271 | -0.0425 | -0.0124 | 显著劣于基线 |
| Klebsiella pneumoniae piperacillin/tazobactam | 0.8710 | 0.9523 | -0.0813 | -0.1097 | -0.0538 | 显著劣于基线 |

**tier1_frozen600m_head：0/5 翻盘**

## tier2_lora600m (ft01)

| 格 | ft AUROC | presence | Δ | CI_lo | CI_hi | 判定 |
|---|---|---|---|---|---|---|
| Escherichia coli aztreonam | 0.9478 | 0.9741 | -0.0264 | -0.0641 | +0.0092 | 无显著差异/负 |
| Escherichia coli ceftazidime | 0.9625 | 0.9737 | -0.0112 | -0.0240 | +0.0018 | 无显著差异/负 |
| Klebsiella pneumoniae ertapenem | 0.9688 | 0.9891 | -0.0202 | -0.0349 | -0.0080 | 显著劣于基线 |
| Klebsiella pneumoniae meropenem | 0.9559 | 0.9839 | -0.0280 | -0.0423 | -0.0144 | 显著劣于基线 |
| Klebsiella pneumoniae piperacillin/tazobactam | 0.8608 | 0.9523 | -0.0915 | -0.1214 | -0.0630 | 显著劣于基线 |

**tier2_lora600m (ft01)：0/5 翻盘**

## tier3_fullft300m (ft02)

| 格 | ft AUROC | presence | Δ | CI_lo | CI_hi | 判定 |
|---|---|---|---|---|---|---|
| Escherichia coli aztreonam | 0.9404 | 0.9741 | -0.0337 | -0.0638 | -0.0094 | 显著劣于基线 |
| Escherichia coli ceftazidime | 0.9461 | 0.9737 | -0.0276 | -0.0460 | -0.0113 | 显著劣于基线 |
| Klebsiella pneumoniae ertapenem | 0.9589 | 0.9891 | -0.0302 | -0.0477 | -0.0152 | 显著劣于基线 |
| Klebsiella pneumoniae meropenem | 0.9639 | 0.9839 | -0.0200 | -0.0329 | -0.0080 | 显著劣于基线 |
| Klebsiella pneumoniae piperacillin/tazobactam | 0.8810 | 0.9523 | -0.0713 | -0.0985 | -0.0455 | 显著劣于基线 |

**tier3_fullft300m (ft02)：0/5 翻盘**

## tier4_fullft600m

| 格 | ft AUROC | presence | Δ | CI_lo | CI_hi | 判定 |
|---|---|---|---|---|---|---|
| Escherichia coli aztreonam | 0.9474 | 0.9741 | -0.0267 | -0.0573 | -0.0030 | 显著劣于基线 |
| Escherichia coli ceftazidime | 0.9573 | 0.9737 | -0.0164 | -0.0327 | -0.0018 | 显著劣于基线 |
| Klebsiella pneumoniae ertapenem | 0.9541 | 0.9891 | -0.0350 | -0.0533 | -0.0193 | 显著劣于基线 |
| Klebsiella pneumoniae meropenem | 0.9657 | 0.9839 | -0.0182 | -0.0307 | -0.0064 | 显著劣于基线 |
| Klebsiella pneumoniae piperacillin/tazobactam | 0.8742 | 0.9523 | -0.0781 | -0.1063 | -0.0517 | 显著劣于基线 |

**tier4_fullft600m：0/5 翻盘**

## tier5_multitask (ft03)

| 格 | ft AUROC | presence | Δ | CI_lo | CI_hi | 判定 |
|---|---|---|---|---|---|---|
| Escherichia coli ampicillin | 0.7564 | 0.7559 | +0.0005 | -0.1915 | +0.1553 | 无显著差异/负 |
| Escherichia coli aztreonam | 0.9336 | 0.9741 | -0.0405 | -0.0747 | -0.0118 | 显著劣于基线 |
| Escherichia coli cefotaxime | 0.9673 | 0.9865 | -0.0191 | -0.0321 | -0.0070 | 显著劣于基线 |
| Escherichia coli ceftazidime | 0.9501 | 0.9737 | -0.0237 | -0.0403 | -0.0082 | 显著劣于基线 |
| Escherichia coli ceftazidime/avibactam | 1.0000 | 0.8333 | +0.1667 | +0.0000 | +0.3529 | 无显著差异/负 |
| Escherichia coli ceftriaxone | 0.9542 | 0.9719 | -0.0177 | -0.0462 | +0.0051 | 无显著差异/负 |
| Escherichia coli ertapenem | 0.8494 | 0.9691 | -0.1198 | -0.1826 | -0.0657 | 显著劣于基线 |
| Escherichia coli imipenem | 0.9932 | 0.9986 | -0.0055 | -0.0198 | +0.0000 | 无显著差异/负 |
| Escherichia coli meropenem | 0.8927 | 0.9313 | -0.0387 | -0.1192 | +0.0193 | 无显著差异/负 |
| Escherichia coli piperacillin/tazobactam | 0.7942 | 0.9025 | -0.1083 | -0.1612 | -0.0530 | 显著劣于基线 |
| Klebsiella pneumoniae aztreonam | 0.8609 | 0.9272 | -0.0664 | -0.1199 | -0.0174 | 显著劣于基线 |
| Klebsiella pneumoniae cefotaxime | 0.9916 | 0.9896 | +0.0020 | -0.0049 | +0.0088 | 无显著差异/负 |
| Klebsiella pneumoniae ceftazidime | 0.9771 | 0.9891 | -0.0120 | -0.0203 | -0.0046 | 显著劣于基线 |
| Klebsiella pneumoniae ceftazidime/avibactam | 0.9122 | 0.9776 | -0.0654 | -0.1425 | -0.0051 | 显著劣于基线 |
| Klebsiella pneumoniae ceftriaxone | 0.9858 | 0.9953 | -0.0095 | -0.0181 | -0.0023 | 显著劣于基线 |
| Klebsiella pneumoniae ertapenem | 0.9497 | 0.9891 | -0.0394 | -0.0582 | -0.0229 | 显著劣于基线 |
| Klebsiella pneumoniae imipenem | 0.9486 | 0.9844 | -0.0358 | -0.0540 | -0.0196 | 显著劣于基线 |
| Klebsiella pneumoniae meropenem | 0.9643 | 0.9839 | -0.0196 | -0.0321 | -0.0078 | 显著劣于基线 |
| Klebsiella pneumoniae piperacillin/tazobactam | 0.8665 | 0.9523 | -0.0858 | -0.1144 | -0.0591 | 显著劣于基线 |

**tier5_multitask (ft03)：0/19 翻盘**


# 五档合计：0/39 翻盘

---
---

# family 折（2026-10-27 收菜；以上 random 节保留不动）

口径：presence 基线在 ft 测试人群重拟合，grouped paired bootstrap B=10,000，
TOST 等价界 ±0.01、95% CI（保守判定）；`results/ft_paired_delta/
g4_tost_summary_family.csv` sha256
`0e5ac738548d2980eb688903a07d3011f037238ce730bd11471b52a92fca46de`。
39 格×3 模型分母齐；**16 evaluable / 23 not_evaluable**。

## 分档 TOST（equiv / inferior / superior / uncertain / not_eval）

| 档 | equiv | inferior | superior | uncertain | not_eval |
|---|---|---|---|---|---|
| tier1_frozen600m_head | 0 | 2 | 0 | 0 | 3 |
| tier2_lora600m (ft01) | 0 | 1 | 0 | 1 | 3 |
| tier3_fullft300m (ft02) | 0 | 0 | 0 | 2 | 3 |
| tier4_fullft600m | 0 | 1 | **1** | 0 | 3 |
| tier5_multitask (ft03) | 0 | 4 | **1** | 3 | 11 |
| **合计** | **0** | **8** | **2** | **6** | **23** |

## 两格 superior（E. coli ceftazidime，logreg，n_test=275，3-seed，B=10,000）

| 档 | Δ | CI_lo | CI_hi | AUROC_ft | presence | 判定 |
|---|---|---|---|---|---|---|
| tier4_fullft600m | **+0.183739** | +0.112557 | +0.256915 | 0.845093 | 0.661354 | superior_to_zero |
| tier5_multitask (ft03) | **+0.162610** | +0.084945 | +0.239771 | 0.823964 | 0.661354 | superior_to_zero |

**口径边界**：两格 CI 全正，是**真实的 family 外推正向证据**（非异常、非
bug），不得淡化；也**不得外推为 family 全面翻盘**。random 原 **0/39
strict flip**（上节）保留。整体 = **random 全阴、family 两格正向、time
0 superior/6 equiv/1 inferior**——**已验收（2026-10-31）：四切分 as-executed
收口**；
**禁止把"所有切分都基线更强"写成结论**。

## time 折（2026-10-31 收齐，`results/ft_paired_delta/g4_tost_summary_time.csv`，sha256 `c1af2e2453bb…`）

39 格分母齐（evaluable 28 / not_eval 11），TOST ±0.01、B=10,000：

| 档 | equiv | inferior | superior | uncertain | not_eval |
|---|---|---|---|---|---|
| tier1_frozen600m_head | 0 | 0 | 0 | 4 | 1 |
| tier2_lora600m | 1 | 0 | 0 | 3 | 1 |
| tier3_fullft300m | 2 | 0 | 0 | 2 | 1 |
| tier4_fullft600m | 2 | 0 | 0 | 2 | 1 |
| tier5_multitask (ft03) | 1 | 1 | 0 | 10 | 7 |
| **合计** | **6** | **1** | **0** | **21** | **11** |

**口径边界**：time 折 **0 格 superior**（与 random 一致），但 **6 格 TOST
等效、仅 1 格 inferior**——与 family 两格 superior 合看，**既不支持
"pLM 全面胜出"也不支持"所有切分都基线更强"**。四切分 as-executed 已凑齐
（random 0/39 + genome_clonal 救援 0/19 + family 2 superior + time
0 superior/6 equiv/1 inferior），**已验收（2026-10-31）：四切分 as-executed
收口**（预注册
10-seed + TOST ±0.02 vs as-executed 3-seed + TOST ±0.01 照旧标注）。
署名：tier2/3/5 = win4070，tier1/4 = m3max（ceftazidime×3、ertapenem
s43/s44 由 win4070 分担）。


</details>
