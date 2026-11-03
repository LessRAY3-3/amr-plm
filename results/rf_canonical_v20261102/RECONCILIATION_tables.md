## 1. 七路差异摘要

| 路 | 移动格数 | 移动数值数 | max|Δ| | 显著性翻转 | 行集异常 | 产物状态 |
|---|---|---|---|---|---|---|
| A4 | 374 | 2191 | inf | 5 | 0 | 全部到齐 |
| A4.1 | 382 | 2977 | inf | 3 | 0 | 全部到齐 |
| B4a | 2 | 8 | 0.008 | 0 | 0 | 全部到齐 |
| B4a.2 | 19 | 57 | 1.000 | 1 | 0 | 全部到齐 |
| B4b | 139 | 459 | 1.000 | 5 | 0 | 缺：dose_response.csv,arm_summary.csv |
| C4 | 193 | 338 | 0.500 | 3 | 0 | 全部到齐 |
| D4 | 21 | 50 | 2.000 | 0 | 260 | 全部到齐 |

## 1b. lane C 同机锚链差异（canonical 锚点 vs m4 本地锚点）

| 路 | 移动格数 | 移动数值数 | max|Δ| | 显著性翻转 | 行集异常 | 产物状态 |
|---|---|---|---|---|---|---|
| ERA | 7 | 28 | 0.058 | 0 | 0 | 全部到齐 |
| MF | 11 | 44 | 0.008 | 0 | 0 | 全部到齐 |
| HS | 108 | 173 | 0.228 | 0 | 0 | 全部到齐 |

## 2. A4 / A4.1 判据统一口径

| 路 | 读数 | 口径 | 判据1 保持/R（fail-closed） | 判据1 保持/R（CI 过零口径） | R 格数 | family 显著回退 | random17 显著回退 | time 显著回退 | 判据1 | 判据2 |
|---|---|---|---|---|---|---|---|---|---|---|
| A4 | m4 本地代跑 | 含 rf（全模型） | 5/10 | 8/10 | 10 | 1 | 0 | 0 | 及格 | 成立 |
| A4 | m4 本地代跑 | 剔 rf（logreg+xgb） | 4/6 | 5/6 | 6 | 1 | 0 | 0 | 及格 | 成立 |
| A4 | win4070 canonical | 含 rf（全模型） | 6/10 | 9/10 | 10 | 2 | 0 | 0 | 及格 | 成立 |
| A4 | win4070 canonical | 剔 rf（logreg+xgb） | 4/6 | 5/6 | 6 | 1 | 0 | 0 | 及格 | 成立 |
| A4.1 | m4 本地代跑 | 含 rf（全模型） | 7/10 | 10/10 | 10 | 1 | 0 | 0 | 及格 | 成立 |
| A4.1 | m4 本地代跑 | 剔 rf（logreg+xgb） | 5/6 | 6/6 | 6 | 1 | 0 | 0 | 及格 | 成立 |
| A4.1 | win4070 canonical | 含 rf（全模型） | 7/10 | 10/10 | 10 | 1 | 0 | 0 | 及格 | 成立 |
| A4.1 | win4070 canonical | 剔 rf（logreg+xgb） | 5/6 | 6/6 | 6 | 1 | 0 | 0 | 及格 | 成立 |

> **两列口径的差别只有 `DEFAULT_NO_OOF` 格**：fail-closed 列按脚本判据定义把路由回退（回退到嵌入臂）的 R 格计为丢失；CI 过零列只看 `route ΔCI_lo>0`，把回退臂自己产生的增量也记作保持。`experiments/LOG.md` 里 A4 的 **8/10 属后一口径**，产物 md 自报的 5/10 属前一口径；被记「凭回退得保持」的格在 `reconcile_summary.json` 的 `fallback_credit_cells` 里逐格列出。判据 1 的及格/不及格一律按 fail-closed 列判。

### 2.1 R 名单与逐格判定变化（canonical vs m4 本地）

| 路 | 口径 | 格 | 变化 |
|---|---|---|---|
| A4 | 含 rf（全模型） | Escherichia coli / piperacillin/tazobactam / rf | 判据1 判定翻转：丢失 → 保持 |

## 3. B4b 复现闸（m4 本地五个漂移格）

复现闸：m4 本地 5/99 FAIL → win4070 canonical 2/99 FAIL（tol 1e-06）。

| 臂 | 物种 | 药 | 模型 | m4 |diff| | m4 | canon |diff| | canon |
|---|---|---|---|---|---|---|---|
| family | Escherichia coli | aztreonam | rf | 0.047 | FAIL | 0.000 | PASS |
| family | Escherichia coli | cefotaxime | rf | 0.183 | FAIL | 0.000 | PASS |
| family | Escherichia coli | ceftazidime | rf | 0.264 | FAIL | 0.000 | PASS |
| family_era_matched_shv | Klebsiella pneumoniae | aztreonam | rf | 0.005 | FAIL | 0.007 | FAIL |
| family_era_matched_shv | Klebsiella pneumoniae | ceftazidime | rf | 0.003 | FAIL | 0.006 | FAIL |

## 4. C4 oracle 天花板对照（scope×菌×药 逐格）

| scope | embed0 m4 | embed0 canon | protocol 天花板 m4 | protocol 天花板 canon | protocol argmax 模型 | full 天花板 m4 | full 天花板 canon | full argmax 模型 |
|---|---|---|---|---|---|---|---|---|
| cell | 0.129 | 0.129 | 0.759 | 0.759 | xgb→xgb | 0.859 | 0.759 | knn5→xgb |
| cell | 0.364 | 0.364 | 0.828 | 0.828 | rf→rf | 0.851 | 0.851 | svc_rbf→svc_rbf |
| cell | 0.419 | 0.419 | 0.930 | 0.930 | logreg→logreg | 0.930 | 0.930 | logreg→logreg |
| cell | 0.351 | 0.351 | 0.893 | 0.893 | logreg→logreg | 0.893 | 0.893 | logreg→logreg |
| cell | 0.529 | 0.529 | 0.555 | 0.555 | rf→rf | 0.592 | 0.652 | knn1→knn5 |
| cell | 0.753 | 0.753 | 0.691 | 0.691 | rf→rf | 0.842 | 0.842 | svc_rbf→svc_rbf |
| cell | 0.631 | 0.631 | 0.581 | 0.581 | rf→rf | 0.745 | 0.723 | knn1→svc_rbf |
| macro_all | 0.454 | 0.454 | 0.748 | 0.748 | logreg;rf;xgb→logreg;rf;xgb | 0.816 | 0.807 | knn1;knn5;logreg;svc_rbf→knn5;logreg;svc_rbf;xgb |
| macro_leading_logreg | 0.638 | 0.638 | 0.609 | 0.609 | rf→rf | 0.726 | 0.739 | knn1;svc_rbf→knn5;svc_rbf |
| macro_leading_xgb | 0.410 | 0.410 | 0.697 | 0.697 | logreg;rf;xgb→logreg;rf;xgb | 0.772 | 0.757 | knn1;knn5;logreg→knn5;logreg;svc_rbf;xgb |

## 5. D4 14/14 口径

| 读数 | 模型集/行数 | 边缘格 entry 表 |
|---|---|---|
| m4 本地代跑 | logreg, xgb（520 行） | 见下表 A |
| win4070 canonical | logreg, rf, xgb（780 行） | 见下表 B |

**A. m4 本地（脚本自动表）**

| entry | scheme | n_rescued/14 | mean Δ_edge | n_neg_edge | mean Δ_OK(24) | n_pos_OK | n_neg_OK | n_NO_DIR_drugs |
|---|---|---|---|---|---|---|---|---|
| indep_ambdist | indep | 0 | -0.132 | 3 | +0.049 | 5 | 3 | 0 |
| indep_ambloop | indep | 1 | -0.098 | 2 | +0.082 | 6 | 3 | 0 |
| indep_ctxm14dms | indep | 0 | -0.130 | 3 | +0.036 | 5 | 3 | 0 |
| indep_esmc-600m | indep | 3 | +0.002 | 2 | +0.090 | 6 | 2 | 0 |
| joint_esmc-6b | joint | 2 | -0.015 | 1 | +0.076 | 5 | 2 | 0 |

**B. win4070 canonical（脚本自动表）**

| entry | scheme | n_rescued/14 | mean Δ_edge | n_neg_edge | mean Δ_OK(24) | n_pos_OK | n_neg_OK | n_NO_DIR_drugs |
|---|---|---|---|---|---|---|---|---|
| indep_ambdist | indep | 1 | -0.078 | 3 | +0.089 | 9 | 3 | 0 |
| indep_ambloop | indep | 2 | -0.051 | 2 | +0.128 | 11 | 3 | 0 |
| indep_ctxm14dms | indep | 1 | -0.074 | 3 | +0.096 | 10 | 3 | 0 |
| indep_esmc-600m | indep | 4 | +0.017 | 2 | +0.122 | 11 | 2 | 0 |
| joint_esmc-6b | joint | 3 | +0.005 | 1 | +0.113 | 10 | 2 | 0 |
