# FT03 RQ5 面板内标签人数勘误

`rq5_panels` 原实现将全物种双标签人数同时写到 `all_test` 与
`exclusion_carriers` 的 `n_obs_both_labels`；后者应只计该载体面板中的双标签成员。
ensemble行此前没有这个字段。修复后各面板满足
`0 ≤ n_obs_true_RS ≤ n_obs_both_labels ≤ n`，ensemble同样显式填写。

## 已封存结果的影响范围

- random：三个seed的Kp载体面板46→21、Ec载体面板19→1，共6处更正；
  8个ensemble面板补值，共14行更正/补齐。
- family：三个seed的Ec载体面板5→0，共3处更正；8个ensemble面板补值，合计11行。
- 两折全部已有的面板成员数、预测事件数、真实事件数、比例均与原表一致；
  AUROC统计不使用这个字段。本机还从配对预测复算random51、family24个比较的
  集成AUROC、三seed均值/样本SD及Δ，均一致。未重算置信区间或替换原receipt。

原封存文件保持不变。现行修正版表与逐行差异、源SHA及执行脚本分别位于：
`results/ft03_random_reconciliation_20261117/`、
`results/ft03_family_reconciliation_20261117/`。每个目录的receipt绑定输入和输出摘要。

## 与重载来源的关系

修正版完整RQ5面板仍来自原run联合表。额外核对仅覆盖双标签子集：random65株×3seed
=195条、family5株×3seed=15条，联合判断翻转均为0；random最大概率漂移0.0007263422，
family为0。逐头重载CSV没有无标签联合输出，不能据此声称全人群RQ5已统一为repeat_a。
固定0.5仅作历史诊断阈值，不是测试集择优或临床工作点。

修复先在旧代码上复现4个回归失败，修复后该模块31测试全部通过。正在执行的M3/4070
队列源码保持冻结；它们后续产出的表也需按此勘误审核，不能在训练中途换统计器。
以上是11月17日阶段记录。11月19日time/clonal已封存并完成本地复核：分别更正/补齐11行、14行；84项比较的点估计复算一致，64个面板行另经独立计数核对。详见[后续勘误及来源限制](ft03_point_reconciliation_2026-11-19.md)。


全量非slow检查：轻环境1413 passed / 21 skipped / 7 deselected，完整环境
1431 passed / 3 skipped / 7 deselected；ruff通过。ProSST主环境已知skip保留，专用环境未复跑。
