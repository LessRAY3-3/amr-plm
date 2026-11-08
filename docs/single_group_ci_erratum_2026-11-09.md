# 单一重采样组的置信区间勘误

一个测试组反复整组抽样，始终得到同一批样本，因而产生零宽区间；该区间不能估计组间抽样不确定性。保留AUROC和Δ点估计，将CI改为不可估计，有效不确定性重采样次数记0。未改样本、预测、训练或分组单位，也未改用逐株bootstrap凑区间。

20份split逐格核查发现8个“两类测试标签但只有一个组”的species×drug格。追查历史输出后，四份现存CSV共24行的有限CI须撤回（包含同一任务的presence、embedding及配对统计，不能当24个独立问题）。代码`bootstrap_ci`和`paired_bootstrap_delta`已加边界；单组OOF训练缺口是另一问题，分别处理。

## grouped-time主敏感性表的影响

K.pneumoniae/ceftazidime-avibactam（13株，12R/1S）及K.pneumoniae/imipenem（74株，61R/13S），各三模型，共6行不再具有可解释的区间。历史39个OK拟合格的**点估计不变**，可作区间比较的剩33格。

| 模型 | 旧正/负/不确定 | 修正后正/负/不确定/不可估计 |
|---|---|---|
| logreg | 1/5/7 | 1/3/7/2 |
| rf | 2/2/9 | 1/2/8/2 |
| xgb | 2/1/10 | 1/0/10/2 |

与原genome-id bootstrap逐格重新对账，在33个区间可比较格中有8格判定变化，替代旧“39格中11格翻转”的口径。6个不可估计格不能改记为“不显著”或“等效”。这些仍是历史日期标签下的区间勘误；日期纠错重训是另一层更新，不能因本表修正就认证时间元数据。

## 工件

- producer：`experiments/single_group_ci_erratum.py`。
- 原表完整保留；正式可复现修正副本、输入/输出/split SHA、逐行撤回清单在`results/single_group_ci_erratum_20261109_v2/summary.json`及同目录CSV。初版`single_group_ci_erratum_20261109/`保留；v2将33格比较也纳入同一producer，输出数值一致。
- 33格对账：`remaining_interval_comparison.json`。
- 全split检查：`results/repository_audit_20261109/single_test_group_audit.json`；597份含组数的CSV检查：`single_group_artifact_audit.json`。另外通过配对表的真实split核查了未自带组数的来源，不以零宽区间本身推断单组。
- 本修正不涉及Liverpool的51组共同样本bootstrap；其route−presence区间跨0的结论仍保持。

非slow套件：CI 782 passed/13 skipped/1 deselected；完整环境792 passed/3 skipped/1 deselected。首次全套运行因旧端到端测试假定所有OK拟合都有有限CI而失败；改为分别断言多组区间与单组NaN后通过，失败日志保留。OK表示模型拟合成功，不能代替区间可估计性。
