# 精确组装重复纠错与影响审计

本轮修复针对已核验的4对完整组装内容重复。修复后的样本划分和防回归检查已完成，135个基线模型格及135个A4.1路由模型格的新旧同机配对重训、预测和统计对账均已完成。**部分结果方向及区间判定变化，不能称历史结论完全不受影响；本轮CPU重训也不代表全部G4微调模型已重训。**

## 修复规则与范围

按照[执行前限定](exact_sequence_repair_protocol_2026-11-08.md)，对13,502个有标签genome实现完整内容指纹覆盖。原13,555份核验指纹提取的注册表为`data/processed/exact_sequence_groups_v1.csv`及SHA元数据；不同BioSample身份保留，仅按相同组装内容建立计算去重组。

代表选择不看标签或分数：有原test样本则保留test中ID字典序最小者；否则保留原train中字典序最小者。其余active样本移至excluded；原excluded不复活、不补标签、不跨时间/家族限制搬运。如同组涉及保留案例则整组排除；物种或共同药物标签冲突则停止。此规则既移除跨侧重复，也移除同侧重复计数。

4对的presence特征完全相同，固定embedding逐元素完全相同（最大差0），家族集合相同；共同药物标签无冲突。两对存在“一个有年份、另一个年份缺失”的登记差异，因此不凭相同组装补写年份或把原time excluded复活。核查见`duplicate_feature_metadata_audit.json`。

| 原切分 | 移除genome | 移除genome×drug行 | 受影响species×drug格 |
|---|---:|---:|---:|
| random | 4 | 36 | 18 |
| genome_clonal | 4 | 36 | 18 |
| family | 1 | 9 | 9 |
| time | 0 | 0 | 0 |

总共检查20份现存切分，逐份校验原标签和数组SHA。原诊断或已知错误切分仅记录其原有地位，**精确重复修复不等于同时修复其原有其他问题或将其升级为正式实验**。early_warning、五个年代窗口和两个era派生切分的active分配没有变化；本次Liverpool外部评估模型仍可作为原冻结模型的探索性压力测试。

## 防止再次误用

- 新split携带独立`exact_group_ids`；即使`purpose=clustered_bootstrap`，也不能豁免精确内容训练/测试交叉，同侧只保留一个代表。
- 通用`verified_split`对本队列注册表做SHA和覆盖检查。普通训练使用有已知重复的legacy split会报错，提示使用修复切分；不能再靠“按genome ID分组”掩盖相同内容。
- 历史复现仅能显式设置`AMR_ALLOW_LEGACY_EXACT_SPLITS=1`或API的`allow_legacy_exact=True`，且发出`LEGACY_EXACT_REPLAY_ONLY`警告；该模式不获得“已修复”资格。原冻结切分、模型和历史结果不覆盖。
- 修复后900项新旧内部划分检查中，清理后的OOF/inner-validation精确组交叉均为0。旧数据的family和random确有内部交叉；微调默认inner-val比例0.15。4对样本在等位排除后均仍有输入（每株分别4、1、5、2条），不是已被自动过滤。
- 另按ft03真实多任务样本构造（19任务、默认等位排除、0.15内部valid）检查24份新旧seed划分：旧random的42/43/44三个seed分别有2/1/2个精确组跨train/valid；旧family的seed44有1个，42/43为0；清理后的12份均为0。该检查只重建实际输入与划分，**没有训练新微调权重**，见`ft03_actual_input_partition_audit.csv`。
- 默认训练CLI已实测在拟合和写输出之前拒绝旧random；四个清理后的切分及未变化early_warning均通过。基线、embedding、微调及A4.1的后续provenance会保存精确序列审计状态，legacy重放不只留终端警告。
- 使用新注册表及默认拦截代码，在新的复现目录再次生成20份split，全部数组与正在计算使用的修复版本逐元素一致。源码守卫更新没有改变本轮实验划分。

重新生成（新目录，不覆盖已有冻结版本）：

```sh
.venv/bin/python experiments/exact_sequence_repair.py --root results/exact_sequence_repair_reproduction
# 训练命令使用：
# --splits-dir results/exact_sequence_repair_reproduction/splits/splits
```

## 重训和遗留工件的处置

45个发生active样本变化的格，对logreg/lbfgs、rf和xgb分别运行原版与修复版，seeds42/43/44、原模型参数、paired bootstrap B=10,000。原版是有警示的历史对照；新旧在同一台机器/环境拟合。原test减少的格另在共同test上配对，避免把评估人群变化误当训练修复效应。

A4.1同样重学OOF门槛及zs否决，不复用旧阈值；DEFAULT_NO_OOF等拒判/不可评估状态照实保留。执行快照保存在`results/exact_sequence_repair_20261108/executed_sources/`和已校验计算包中，后续防误用代码与实际执行快照分开溯源。

### 已完成：135个基线模型格的配对复核

三模型各45格全部完成、共135格；132格新旧均可评估，另外3格为同一个family/Ec/imipenem在三个模型下不可评估。执行输入SHA全部匹配；逐株标签、预测种子数和独立sklearn AUROC复算通过。完整表为`baseline_comparison.csv`，包含三seed均值/标准差、集成AUROC、区间及共同test上的新旧配对变化。

统计量不能混写：沿用原执行内核，**Δ和paired CI针对“三seed平均概率形成的集成分数”的AUROC**；各seed AUROC的mean±std另列。随机模型的“平均概率的AUROC”不等于“AUROC的平均”，因此不能直接用显示的seed均值相减代替Δ。本轮明确两者，而不事后切换主要统计量。

主要发现：

- logreg所有可评估格的Δ未翻号。random共同test上的presence和embedding AUROC最大绝对变化分别约0.00111和0.00150；genome_clonal embedding最大约0.00234。family中presence的最大变化约0.05164，不能统称全轴扰动都微不足道。
- RF和XGBoost合计7格的**集成Δ点估计**翻号；这不意味着7格都达到显著性。5格的区间判定在负向/不确定/正向之间变化。该计数覆盖全部受影响格，含非G1主表格，不自动等于原17格headline变化数。
- family/Ec/ceftazidime的RF：只减少1个训练代表（2337→2336），test仍275；Δ **−0.242101 [−0.352768,−0.128799] → +0.260132 [0.164602,0.354184]**。embedding的seed AUROC std由0.187889变为0.072674，表明此格对训练样本及随机拟合扰动敏感。不能用logreg删除诊断替代RF重训，也不能据新阳性格宣称普遍优势。
- family/Ec/pip-tazo的logreg差值仍为 **+0.814167 [0.636182,0.973333]**，但原test仅2R/300S的限制不因修复消失；RF/XGBoost同格数值有变化，完整结果照录。

以上为已知数据上的事后纠错与敏感性分析，区间未做多重比较校正；并非新独立确认。

### 已完成：135个路由模型格的配对复核

三模型各45格全部完成，126格新旧均可评估；每个模型均有2格`DEFAULT_NO_OOF`和1格`UNAVAILABLE_CLASS_COUNTS`，没有把默认路由当成经OOF验证的结果。完整表为`route_comparison.csv`。9格route−presence的集成Δ点估计翻号，10格区间判定变化；这些是受影响格的审计计数，不是所有旧headline的重新验收。

| 模型 / 轴 / 药物（均Ec） | 原route−presence Δ | 修复后Δ及95% CI | 影响 |
|---|---:|---:|---|
| logreg / family / ceftazidime | −0.411187 | +0.055208 [−0.019697, 0.130693] | 负向变不确定 |
| logreg / family / ceftriaxone | 0.000000 | −0.174699 [−0.274390, −0.076471] | 不确定变负向 |
| rf / family / ceftazidime | −0.054176 | +0.164704 [0.092716, 0.237179] | 不确定变正向 |
| rf / family / aztreonam | −0.080909 | +0.260909 [0.055246, 0.454887] | 不确定变正向 |
| xgb / family / aztreonam | −0.158182 | −0.290909 [−0.420384, −0.151096] | 不确定变负向 |

family/Ec/pip-tazo三个模型仍为正向，但logreg route的Δ从+0.579167变为+0.814167 [0.636182,0.973333]；2R/300S的限制仍在。不能照搬旧“family救援7/10”作为本轮重新验证的headline。

每模型44份可形成阈值表的格中，logreg有22、xgb有29、rf有38格发生数值阈值或zs否决变化。family/Ec/ceftazidime的logreg二级mutation阈值由0.85变1.0，同时OOF划分/结果改变；共同test上的route AUROC增加0.414759。固定embedding臂此格不变，不能把路由变化全归因于表示学习改善。该结果说明OOF门槛对少量样本变化敏感，应保留探索性定位。

基线阶段与路由阶段对同一输入的528项presence/embedding重复拟合核查中，最大概率差2.22×10⁻¹⁶，集成AUROC差全部0；上述大变化不是两阶段同输入执行漂移。另复用了已完成的本机与M3 logreg结果做176项跨机比较：最大概率差0.002573、最大AUROC差0.000506，5项AUROC非零差；因此只把**同机配对**作为主分析，未宣称跨机数值等价。见`base_refit_repeat_audit.json`和`logreg_cross_host_existing_replay.json`。

**G4尚不能标“已清理重训”。** 已从两机取得218份微调来源记录，其中147份绑定受影响的random/family/genome_clonal划分；69份time记录所对应active划分未变，2份汇总来源需单独追溯。这些是来源记录数量，含跨机副本，不是独立模型数量。固定表示分类器重训不能替代LoRA/fullFT/多任务共享参数的重训。受影响G4数值保留为历史结果，不用于宣称已经在精确去重数据上成立；尤其旧random 0/39及family正向格不能自动套用“本次已修复”。若保留其为当前主要结论，需要重新运行对应训练、内部验证和下游评估，按原设置留新checkpoint。

**后续日期纠错限定**：上述69份time来源的“未变”仅针对4对精确重复。后来发现136株歧义日期导致time等训练输入变化，[日期修复报告](date_repair_results_2026-11-09.md)优先；不能据此免除G4-time的日期纠错重训。

本次精确去重也不等于近缘隔离或患者独立验证；两者仍是单独的验证问题。

## 工件

`results/exact_sequence_repair_20261108/`包含split逐份审计、逐行剔除原因、受影响格、内部划分检查、跨机FT来源索引、计算输入包、执行源码快照和测试日志。`results/exact_sequence_guard_reproduction_20261109/`是新守卫代码的独立划分复现；`guard_reproduction_reconciliation.json`记录20份数组完全一致。

基线与路由计算均已完成，全部执行输入SHA、三seed逐株预测、共同test标签及独立sklearn AUROC复算通过。源码守卫commit为`b68cf56`；实际执行快照仍单独保留。RF最终路由归档SHA为`17f4765140f3419bc7684c05efab0fb1028a926acb0f8093ee2e341dae5d54c3`，M3为`66ab99ad863d71bd10f611d9be53ca6e6b07ea56c5c4ad549c45b72beedbc2fb`。
