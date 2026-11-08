# 主张—工件索引（2026-11-08）

> **2026-11-09 单组CI勘误（优先于下文历史计数）**：grouped-time六个单组测试行的CI不可估计；logreg/rf/xgb正/负/不确定/不可估计为1/3/7/2、1/2/8/2、1/0/10/2。其余33格有8格区间判定变化，旧“11格翻转”不再作为现行统计。点估计未改，日期纠错另行报告。[勘误与工件](single_group_ci_erratum_2026-11-09.md)。


本索引覆盖本次审核涉及的主要数值与 README 核心主张，不宣称覆盖全仓库每一句叙述。完整 SHA256、输入摘要、源码摘要及缺失字段见同名 [JSON](claim_artifact_index_2026-11-08.json)。当前工作树基线为 `550b691`；历史生成 commit 未记录时不把当前 HEAD 冒充原版本。

| 主张 | 权威结果入口 | solver / seed / bootstrap | 解释限制 |
|---|---|---|---|
| A4.1：开发后 family 7/10；不是独立确认 | [paired_delta.csv](../results/gated_routing_v3_canonical/paired_delta.csv)；[来源](../results/gated_routing_v3_canonical/gated_routing_v3_provenance.json) | lbfgs / rf / xgb；42,43,44；B=10000 / 逐行 bootstrap_unit；分割 group_ids | 探索性开发结果 |
| H3-new：win4070_stat 新 canonical 验收 | [headline_checks.csv](../results/router_deployment_canonical/win4070_stat/headline_checks.csv)；[来源](../results/router_deployment_canonical/win4070_stat/provenance.json) | liblinear_dual / rf / xgb；42,43,44；B=10000 / genome_id | 事后统计容差 + rf 披露；非逐位等价 |
| H3-old：旧 m4/lbfgs 回放；不与新 canonical 混用 | [router_replay_metrics.csv](../results/router_deployment/router_replay_metrics.csv)；[来源](../results/router_deployment/provenance.json) | lbfgs / rf / xgb；42,43,44；B=10000 / genome_id | 历史对照 |
| G4-family：39格；0等价/8劣/2优/6不确定/23不可评估 | [g4_tost_summary_family.csv](../results/ft_paired_delta/g4_tost_summary_family.csv)；[来源](../results/ft_paired_delta/paired_delta_ft02_family_vs_presence.json) | 多模型；见逐 tier 工件；42,43,44；B=10000 / genome_id；各 FT 自身测试群体 | as-executed；不改判 |
| G4-time：39格；6等价/1劣/0优/21不确定/11不可评估 | [g4_tost_summary_time.csv](../results/ft_paired_delta/g4_tost_summary_time.csv)；[来源](../results/ft_paired_delta/paired_delta_ft02_time_vs_presence.json) | 多模型；见逐 tier 工件；42,43,44；B=10000 / genome_id；各 FT 自身测试群体 | as-executed；不改判 |
| G2-ANI99-random：相关性敏感性；非同源隔离 | [paired_delta_vs_presence.csv](../results/genome_ani99_grouped/paired_delta_vs_presence.csv)；[来源](../results/genome_ani99_grouped/paired_delta_vs_presence.json) | lbfgs / rf / xgb（按历史脚本默认；provenance未记录solver）；42,43,44；B=10000 / cluster_id | 保留全部样本，CI重采样单位改变 |
| G2-ANI99-time：时间折相关性敏感性；非同源隔离 | [paired_delta_vs_presence.csv](../results/genome_ani99_grouped_time/paired_delta_vs_presence.csv)；[来源](../results/genome_ani99_grouped_time/paired_delta_vs_presence.json) | lbfgs / rf / xgb（按历史脚本默认；provenance未记录solver）；42,43,44；B=10000 / cluster_id | 敏感性分析 |
| G3b：positive-vs-background；不构成完整预注册PASS | [g3b_wtlr_delta_ci_B10000_tied.csv](../results/g3b_kpc2/g3b_wtlr_delta_ci_B10000_tied.csv)；[来源](../results/g3b_kpc2/g3b_wtlr_delta_ci_tied_provenance.json) | WT-LR lbfgs；scorers 固定；WT-LR 42,43,44；bootstrap 20261015；B=10000 / sequential_pos_grouped | 有益集 vs 未标注扫描背景；使用 tied 版本 |
| RQ5：18.16%±2.42pp；旧 wrapup 表不能作为现行来源 | [rq5_3seed_summary.csv](../results/ft03/rq5_3seed/rq5_3seed_summary.csv)；[来源](../results/ft03/rq5_3seed/provenance_rq5_3seed.json) | 多任务头；本表为冻结预测聚合；42-filtered,43,44；B=N/A / N/A | 现行三种子描述统计；不是bootstrap CI |
| C4：有限模型扫描上限，非所有预测函数上限 | [oracle_summary.csv](../results/irreducibility_canonical/oracle_summary.csv)；[来源](../results/irreducibility_canonical/provenance.json) | 见 provenance.protocol；见 provenance.protocol；B=见 provenance.protocol / 见 provenance.protocol | post-hoc；不能推导普遍不可约 |
| repair：两套固定bundle读方前后相同 | [auroc_comparison.csv](../results/audit_followup_20261108/replay_final/auroc_comparison.csv)；[来源](../results/audit_followup_20261108/replay_final/report.json) | 原固定 lbfgs / liblinear_dual bundle，另含 rf/xgb；固定bundle 42,43,44；B=N/A / 逐genome及seed核对 | 36个诊断AUROC不变，非新泛化验证 |
| followup-A-C：表示边界、逐genome/clone删除影响 | [cells.csv](../results/audit_followup_20261108/analysis_m4/cells.csv)；[来源](../results/audit_followup_20261108/analysis_m4/run_contract.json) | lbfgs；42,43,44；bootstrap42；B=10000 / split group_ids；删除另按genome/MLST clone | 事后探索性；含全部22格/折 |
| followup-family：family/年代匹配表示边界和删除 | [cells.csv](../results/audit_followup_20261108/analysis_m4_family/cells.csv)；[来源](../results/audit_followup_20261108/analysis_m4_family/run_contract.json) | lbfgs；42,43,44；bootstrap42；B=10000 / genome_id；删除另按MLST clone | 15个可评估格；小样本显式披露 |
| followup-B：两类映射负对照 | [controls.csv](../results/audit_followup_20261108/analysis_m4_family/controls.csv)；[来源](../results/audit_followup_20261108/analysis_m4_family/run_contract.json) | lbfgs；训练42,43,44；映射2026110800..819；bootstrap42；B=10000/map / genome_id；20映射非20独立队列 | 600映射/1800拟合；无正式随机化p值 |

## 2026-11-09 后续纠错优先入口

旧行保留as-executed来源，不能继续作为已通过数据纠错的结论。具体摘要SHA见同名JSON的后续条目。

| 当前结果 | 入口 | 结论边界 |
|---|---|---|
| 编号字符串修复 | [归因与census勘误](genome_id_read_repair_results_2026-11-09.md) | 恢复1350行基因连接，份额改变；固定预测未重训 |
| exact重复重训与日期纠错 | [exact结果](exact_sequence_repair_results_2026-11-09.md)、[日期结果](date_repair_results_2026-11-09.md) | CPU已对账；部分方向改变；G4未重训 |
| 群内剂量律整组bootstrap纠错 | [结果](within_group_bootstrap_repair_results_2026-11-09.md) | 家族区间全部跨0，撤回家族真弱/特权强解释 |
| Liverpool完整历史面板 | [结果](external_completion_results_2026-11-09.md) | 严格9株6R/3S，route差0；新队列仍处理中，独立验证未通过 |
| 可复核完成部分归档 | [release manifest](../release/date_statistics_repair_20261109/release_manifest.json) | 1606份证据逐一复核；不代表全项目或外部验证收口 |

## 版本与追溯边界

- H3 新旧 solver/容差不同，各自引用对应目录；旧 provenance 中 bundle manifest 摘要可能早于此前 dtype 转换。本轮读方重放另外绑定实际 manifest，未改写历史记录。
- RQ5 应引用 rq5_3seed；旧 wrapup_rq5_per_seed.csv 和 rq5_final.txt 含已退休口径。
- C4 应读 irreducibility_canonical；旧 irreducibility/provenance.json 已注明被 canonical 替代。历史报告保留，不能将有限扫描的“oracle”与本轮经验表示上限混同。
- G4 summary 的所有 tier 需配套同目录 paired_delta_*_family/time_vs_presence.json；表内列出的 ft02 provenance 仅作入口，不能当成全部 tier 共用的训练元数据。
- 部分历史 provenance 缺生成 commit、求解器或全套训练源码摘要；这里明确记录缺口。建议正式论文归档时保存当时可恢复的源码快照和依赖锁，缺失历史版本不应伪造。
- results 大产物默认不入 Git；本索引的链接指向本地已有结果，分享时还需交付对应文件/归档。
- 本轮分析两个 run_contract 固定了输入、脚本、协议和依赖版本；各目录 manifest 验证 297 / 724 个成员。完整单格和单映射结果均可回溯，无挑选胜出格。
