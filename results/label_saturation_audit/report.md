# 标签饱和度审计（纯描述性）

本审计只做描述：按 `family × cell` 统计耐药率 `p` 的极端饱和程度，并在「可表达格」（`label_var > 0.02`）子集内重算 cell 去均值点斜率符号，看 within 平坦是否在可表达子集里复活。**不产出预测器改进／候选位点／筛选清单**；不设 gate，不改既有判据，不重训模型。

## 0. 结论速览

- 输入：`per_genome_annotated.csv`（sha256 `1abbb407a3dd8e476bceee9bb50a037a38a0611964797acee924e74286ec0cd1`，6909 数据行）。
- 自检：全集单格点斜率 vs `cells_annotated.csv` 的 `raw_within_cell_beta`，max|Δ| = 3.118e-02（阈值 1e-6），最大相对偏差 = 1.388e-04（阈值 1e-3）。
- 自检口径说明：23 格参与比对（2 格因 `n_rows=2 < 5` 无斜率，跳过）；绝对偏差集中出现在 `presence_margin` 方差最小的近饱和格（`margin_var≈8e-7`），斜率 `=cov/var` 对持久化末位误差放大所致，故并列相对判据（实测 1.388e-04）。
- 三族合计 25 格，极端饱和 12 格（48.0%）。
- `ctxm`：饱和 5/7 格（71.4%），可表达 5 格，全集合斜率符号 +3/-4，可表达集合 +3/-2。
- `shv`：饱和 1/9 格（11.1%），可表达 8 格，全集合斜率符号 +1/-7，可表达集合 +1/-7。
- `tem`：饱和 6/9 格（66.7%），可表达 5 格，全集合斜率符号 +2/-5，可表达集合 +1/-2。
- 三档判定：**不成立**。

## 1. 方法与口径

- 面板：`per_genome_annotated.csv` 的 5 列 `family, cell, y, presence_margin, rescue_contrib`；x 为 `presence_margin`，连续响应为 `rescue_contrib`，二值标签为 `y`。
- 每格 `n` 为行数，`p = mean(y)`，`label_var = p(1-p)`，`margin_var = var(presence_margin, ddof=1)`。
- 极端饱和格：严格 `p < 0.05` 或 `p > 0.95`；`p` 恰为 0.05 或 0.95 不算饱和。
- 可表达格：严格 `label_var > 0.02`；恰等于阈值不算可表达。
- 斜率口径与 `experiments/ctxm_axis_semantics.py::slope_fit` 一致：isfinite 过滤 → `len < 5` 返回 NaN → 按 `cell` 减均值（`experiments/rescue_dose_response_eval.py::cell_demean` 语义）→ OLS 点斜率；不跑 bootstrap。
- 单格内部只有一行 cell 标签，减均值是恒等变换，因此「单格 `slope_all`」与「该格作为可表达格时的 `slope_expressible`」数学上必然相等；`expressible_subset.csv` 保留两列只为口径显式，真正有信息量的「可表达子集重算」在族级（跨格 cell 去均值池化）。

## 2. 三族极端饱和格占比

| family | cells | saturated | share | p < 0.05 | p > 0.95 | rows |
|---|---|---|---|---|---|---|
| ctxm | 7 | 5 | 71.4% | 2 | 3 | 644 |
| shv | 9 | 1 | 11.1% | 1 | 0 | 1067 |
| tem | 9 | 6 | 66.7% | 5 | 1 | 5198 |
| 合计 | 25 | 12 | 48.0% | 8 | 4 | 6909 |

## 3. 可表达子集（label_var > 0.02）的符号分布

| family | expressible cells | sign + | sign - | sign 0 | sign nan | flipped cells |
|---|---|---|---|---|---|---|
| ctxm | 5 | 3 | 2 | 0 | 0 | 无 |
| shv | 8 | 1 | 7 | 0 | 0 | 无 |
| tem | 5 | 1 | 2 | 0 | 2 | 无 |

注：翻转维度在点级去均值下退化——单格内去均值不改变斜率，故全集与可表达子集斜率符号必然相同，`flipped` 恒为 False。
全集单格斜率符号（对照，含饱和格）：

| family | cells | sign + | sign - | sign 0 | sign nan |
|---|---|---|---|---|---|
| ctxm | 7 | 3 | 4 | 0 | 0 |
| shv | 9 | 1 | 7 | 1 | 0 |
| tem | 9 | 2 | 5 | 0 | 2 |

## 4. 族级池化斜率（全集 vs 可表达子集）

| family | pooled slope (all) | n | pooled slope (expressible) | n |
|---|---|---|---|---|
| ctxm | 0.859925 | 644 | 5.007190 | 376 |
| shv | -0.141368 | 1067 | -0.141368 | 1062 |
| tem | -0.796381 | 5198 | -12.300828 | 2018 |

## 5. 三档判定

判定规则（脚本生成，非手填）：某族「复活」= 全集该族格符号混合（同时存在 + 与 −，即确有 within 平坦）且可表达格数 ≥ 2 且可表达格符号全为同一非零符号且族级池化可表达斜率同号。`成立` = ctxm 与 shv 都复活；`部分` = 恰好一族复活，或两族都未复活但至少 1 格发生非 nan 符号翻转；`不成立` = 都未复活且无翻转。

| family | mixed(all) | expressible cells | uniform(expr) | pooled sign match | revived |
|---|---|---|---|---|---|
| ctxm | 是 | 5 | 否 | 否 | 否 |
| shv | 是 | 8 | 否 | 否 | 否 |

**判定：不成立。**

- `ctxm`：全集 7 格符号 +3/-4，可表达 5 格符号 +3/-2，翻转 0 格（无），池化可表达斜率 5.007190，未复活。
- `shv`：全集 9 格符号 +1/-7，可表达 8 格符号 +1/-7，翻转 0 格（无），池化可表达斜率 -0.141368，未复活。

## 6. CTX-M 七格逐格

CTX-M 共 7 格，极端饱和 5 格（71.4%），可表达 5 格。

| cell | n | p | label_var | margin_var | saturated | expressible | slope_all | sign |
|---|---|---|---|---|---|---|---|---|
| Escherichia coli|ampicillin | 122 | 0.991803 | 0.008130 | 0.000313 | 是 | 否 | -21.371471 | - |
| Escherichia coli|aztreonam | 24 | 0.541667 | 0.248264 | 0.000280 | 否 | 是 | -17.860949 | - |
| Escherichia coli|cefotaxime | 141 | 0.964539 | 0.034204 | 0.002154 | 是 | 是 | 5.569065 | + |
| Escherichia coli|ceftazidime | 125 | 0.672000 | 0.220416 | 0.000875 | 否 | 是 | 4.403575 | + |
| Escherichia coli|ceftriaxone | 45 | 0.955556 | 0.042469 | 0.000609 | 是 | 是 | 17.680243 | + |
| Escherichia coli|ertapenem | 41 | 0.048780 | 0.046401 | 0.000223 | 是 | 是 | -28.271780 | - |
| Escherichia coli|piperacillin/tazobactam | 146 | 0.006849 | 0.006802 | 0.005413 | 是 | 否 | -0.458279 | - |

## 7. 边界声明

- 纯描述性审计，post-hoc，数据已在既有分析中解盲，非 confirmatory；不改任何既有判据、不重训、不设 gate。
- AGENTS.md 主口径为 3-seed mean±std + B=10,000；本条不适用该口径，3-seed mean±std = N/A（纯描述性）。
- **不产出预测器改进／候选位点／筛选清单**；旧数字仅作对照，本次未重跑。
- `results/` 被 gitignore，产物由 `experiments/label_saturation_audit.py` 再生，每个产物附 `.sha256` sidecar。
