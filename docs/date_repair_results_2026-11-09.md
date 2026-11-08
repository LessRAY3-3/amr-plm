# 日期歧义修复：匹配重训及对账结果

**CPU基线和A4.1路由的日期纠错重训均已完成。日期修正改变部分效应方向和区间判定，不能说原time结论完全不变。G4微调权重尚未重训，外部独立验证仍未通过。**

旧解析器忽略非单年日期范围，导致136个K.pneumoniae基因组、920个genome×drug行被作为已知年份纳入主time训练。按冻结规则改为未知并排除时间分析，原始标签表不覆盖。它们均在原训练侧，不能因此声称发现了未来测试数据流入训练；主early_warning原已排除这些株，Liverpool固定模型训练输入不变。

比较基线是已经精确去重的划分，再与“精确去重+日期纠错”比较；不是把原始重复泄漏版本直接当对照。主time及派生time、学习曲线和era匹配共55个受影响species×drug格，三个模型各55格；已知excluded-bug诊断划分不纳入。两侧同机M3、相同特征/标签/行序、seeds42/43/44、logreg lbfgs、配对B10000/seed42。

## 完整性与效应变化

| 阶段 | 完成格数 | 双类可评估 | 不可拟合 | 单类测试 | OOF结构性缺口 | Δ正负翻转 | CI判定变化 |
|---|---:|---:|---:|---:|---:|---:|---:|
| embedding−presence基线 | 165 | 87 | 63 | 15 | 0 | 3 | 6 |
| route−presence | 165 | 69 | 63 | 6 | 27 | 6 | 4 |

原/修复两侧状态计数一致。不把不可拟合、单类或OOF缺口算成负例/零效应。翻转仅指点差符号变化，多数翻转后的CI仍跨0，不能全部称为显著性翻转。CI判定变化不把NaN当“不确定”；单测试组区间按新勘误撤回，原执行JSON/CSV原样保留。

代表性结果：

- 主time的RF/aztreonam路由Δ从+0.002265变为+0.117449，修复CI[0.060858,0.176520]，由不确定变为正向。
- era_double_new的XGB/ertapenem路由Δ从+0.288242变为+0.166096，修复CI[−0.065941,0.345679]，由正向变为不确定。
- grouped-time的RF/ertapenem基线Δ从−0.017198变为+0.009694，修复CI[0.000709,0.021026]，正负区间判定翻转。

以上为同一三seed平均概率集成的AUROC差。各seed AUROC的mean/std另列在完整比较CSV，不把两者混为同一个统计量。原始逐seed预测全部保留。

## 可复核性

已核验每个执行输入SHA、55格集合及无重复；独立复算每seed AUROC和共同测试集点差。baseline和route各204份预测文件的genome_id、y、group_ids、训练/测试计数均与冻结划分逐项一致。

路由重复拟合的presence/embedding基础臂与基线阶段共408项同输入对照：最大概率差2.22e−16，集成AUROC差0。该检查支持本轮同机匹配归因，不代表跨架构逐位等价。

baseline执行源码为date_repair_v2，route为修正单组OOF边界后的date_repair_oof_v4；两个源码快照与输入契约分别验证，未在任务运行中替换。前三次启动/部分执行的失败或中间目录保留，正式route仅采用完整v4。单组CI纠正在汇总层依据真实group_ids实施，不篡改原执行输出。

工件目录：`results/date_sequence_repair_20261109_v2/`。核心为`baseline_comparison.csv`、`route_comparison.csv`、两份`*_reconciliation.json`、两份`*_test_identity_audit.json`、`base_refit_repeat_audit.json`及`remote_m3/refits/`。baseline传输包SHA53d30702…b39e0，route传输包SHA4f6ce3cd…77500；完整SHA留在发布索引。

此结果只修复该日期问题的CPU模型证据；它不重写历史日志，也不认证G4旧权重、患者独立性、全项目无误或临床部署可用性。
