# FT03 修复后 random：三 seed 验收与探索性统计

本轮完成的是 FT03 / ESMC-300M full / random / seed 42、43、44。
family/time 正在接续，不能据本页宣布全 G4 完成或独立外部验证通过。
修复及重载过程见 [索引修复记录](g4_ft03_pooling_repair_2026-11-17.md)。

## 来源与分母

远端 `results/g4_ft03_queue_20261117_poolfix_v2/` 下的
`acceptance_random/` 与 `statistics_random_repeat_a/` 已封存；本机收回
76 份工件，全部逐 SHA 核对一致，位于
`results/remote_harvest_20261117_evening/random_accepted/`。

19 个头中，17 个主任务参与 G4 比较，2 个 CASE_ONLY 头用于联合表。
每个主任务对 logreg/rf/xgb 三个 presence 模型，共 **51 个比较**，不是51个独立任务。
每个基线三 seed，共153次拟合；没有不可评估格。
回执中历史字段 `n_cells_evaluated=51` 实际计的是比较行，任务数应读
`n_cells_emitted=17` / `n_graded_cells=17`，不修改已经封存的原回执。

AUROC 使用确定性重载 `repeat_a`，报告逐 seed mean±sample SD、三 seed
平均概率的集成 AUROC，以及配对 percentile bootstrap B=10000 的区间。
genome_id 为主口径，冻结 ANI99 分量为敏感性口径。

## 结果与限定

| 描述性区间分类，研究边界 ±0.01 | superior | equivalent_to_zero | inferior | uncertain |
|---|---:|---:|---:|---:|
| genome_id，51比较 | 0 | 1 | 8 | 42 |
| ANI99，51比较 | 0 | 7 | 0 | 44 |

这些是区间位置分类，**formal_tost=false**，不能据 `equivalent_to_zero`
称已经通过正式等价检验。ANI99有效重抽样最少9742/10000。

不能把“0 superior”改写为“没有任何区间下界高于0”。
E. coli / imipenem 相对 xgb 的 Δ=**+0.06911994**，genome_id 95%区间
**[0.00275229, 0.16982639]**，ANI99 **[0.00200152, 0.10074256]**；
两套下界均大于0，但没有超过0.01边界，仍被归为 uncertain。
该任务 n=238、20个ANI99分量，FT逐seed AUROC **0.98740914±0.00464578**，
集成0.99143302；xgb为0.92231308。
相同任务的logreg为0.99844237，FT−logreg **−0.00700935**，区间
**[−0.02548055, 0.00077882]**。因此这条比较不是超过所有基线的证据。
比较未做多重性校正，仍属探索性结果，不支持普遍优势或临床效用主张。

训练成本三seed合计39957秒（11.0992小时），每seed平均13319秒；这是
子进程墙钟，不是GPU时长、能耗或每个任务的独立训练成本。

## RQ5 预测来源单独注明

当前统计脚本的AUROC使用repeat_a，**RQ5主表仍读取训练run保存的联合表**，
不能把整份RQ5主表称为repeat_a结果。原有四分母保持区分：例如Kp carrier=334，
双标签=46，二者交集=21。21株共同子集三seed预测目标联合表型均为0，真实也为0。

进一步用已验收的repeat_a逐头CSV核对全部双标签样本：Ec19株、Kp46株，
三seed共195条联合判断，阈值固定0.5，没有重新选阈值；run→repeat联合判断翻转0。
共同carrier子集分别为Ec1、Kp21，三seed及集成预测/观察计数仍全为0。
凭据：`results/ft03_rq5_repeat_subset_20261117/`，含源文件摘要与审核脚本。

repeat CSV只导出有标签的任务行，因此全test/全carrier中的无标签联合预测
尚未由此补查覆盖；这些面板仍标run来源。不存在真实阳性，故这里不能估计检出能力。
后续若要求全RQ5统一repeat_a来源，需要单独保留完整联合前向输出，在任务边界实施，
不能在训练中途改写当前队列封存的源码。


`n_obs_both_labels`面板字段另有[分母勘误](g4_ft03_rq5_denominator_erratum_2026-11-17.md)：
载体面板应仅计面板内双标签成员。已生成独立修正版表，原封存文件不改；本页所述
334/46/21等分母、预测/观察计数及AUROC结论不变。
