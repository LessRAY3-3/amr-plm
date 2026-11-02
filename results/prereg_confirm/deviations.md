# B4-2 揭盲偏差清单（对照冻结计划）

计划文件：`results/prereg_confirm/prereg_rescue_confirm.md`（落盘后未改）。本清单在确认跑完成后生成，逐项对照计划条款；**哪怕零偏差也列出**。

| # | 计划条款 | 执行实况 | 偏差 |
|---|---|---|---|
| 1 | 分析代码哈希（计划嵌入 script sha256；确认前校验通过） | 确认前校验通过（plan 含当前 script sha256 `abf3aee9…cd6fe7`） | **偏差①②③（均为确认前、未揭盲的代码修订，完整记录见计划「修订记录」）**：① headline 计数簿记（family_ok_rows 误按 logreg 计 8、应为全模型 24）；② `feature_records` dict/set 运行时 TypeError 修复；③ 报告 builder 误用 pandas `.shape` 属性的显示修复。三处均**不改假设、判据、排除规则、数据面或 bootstrap 设计**；修订时确认半（half1）均未被分析 |
| 2 | 确认数据面（half1 = sha256(genome_id)%2==1，三 era-matched 臂 OK 格） | 确认半基因组数见 provenance n_confirmation_genomes | 无 |
| 3 | 主模型（logreg（canonical）；rf/xgb 标 pending canonical） | 确认跑默认只跑 logreg（--models 可扩） | 无（与计划一致） |
| 4 | 主判据（mean_n_mut × logreg：格内去均值斜率 bootstrap CI_lo>0 → PASS） | confirmation_fits.csv verdict 列照此判定 | 无 |
| 5 | 排除规则（status≠OK 格不入；novelty NaN 基因组按轴剔除；reportable/train-fragile 只标注不静默丢弃） | collect 只评 stored status=OK 格；NaN 轴在 fit 内 mask | 无 |
| 6 | 不改既有数字（embed_baseline/era_matched/multi_family_holdout/splits 只读） | 全部输出落 results/rescue_dose_response/ 与 results/prereg_confirm/ | 无 |
| 7 | 非独立性标注（确认半与 B/B2/B3 同格（cell-level non-independent），genome-level 为 resample 确认） | 报告与 provenance 已标注 | 无 |

> 说明：本清单由冻结脚本自动生成后**人工补全**偏差①行以覆盖计划修订2、3
> （脚本在修订2/3 之前已定稿其 deviations 生成文本，冻结后不再改代码；
> 计划文件「修订记录」是权威全录）。其余各行为脚本原文。

## 判定结果（非偏差，附此备查）

- family（era-unmatched 对照，不计入主判定分母）: **FAIL_OPPOSITE** (β=-0.0063, CI=[-0.0072,-0.0053], n=752)
- family_era_matched（CTX-M）: **FAIL_OPPOSITE** (β=-0.0057, CI=[-0.0068,-0.0047], n=618)
- family_era_matched_shv: **FAIL_OPPOSITE** (β=-0.0566, CI=[-0.0733,-0.0403], n=988)
- family_era_matched_tem: **PASS** (β=+0.1603, CI=[+0.1177,+0.2093], n=5120)

主判定（三个 era-matched 臂）：**1/3 PASS**——H1（新颖度→救援贡献正向
剂量-反应）在 CTX-M 与 SHV 臂被确认半**反向拒绝**，仅 TEM 臂形式通过
（且 TEM 的 mean_n_mut 轴近退化：median=0、Spearman≈0.10、shape=no_clear，
形式 PASS 不宜解读为干净的剂量-反应，须带轴退化警示）。

偏差计数：偏差①②③（均为确认前代码修订，见上）；计划条款 2–7 **零偏差**。

