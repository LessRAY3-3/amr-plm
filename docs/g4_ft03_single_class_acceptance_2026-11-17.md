# FT03 单类测试集验收修复（2026-11-17）

## 问题与修复范围

训练程序对 `SINGLE_CLASS_TEST` 任务仍保存所有有标签样本的预测；该状态表示
测试集 AUROC 不可估计，不表示没有预测。旧验收器将它与没有预测的状态一并
要求为空，会错误拒绝 family 的合法产物。

已完成的 family seed42 有4处误拒：Ec/CAZ-AVI 5行、Kp/ceftazidime 1行、
Kp/ceftriaxone 1行、Kp/meropenem 1行。只读收回的 metrics/preds 与4070原件
SHA一致：

- metrics：`c7ba25f8efc34ff6fe8656e3a23e19fa8f35b986793fa4cb3f64d001136e5a80`
- preds：`2604d51fb6af71c14a51271ad78bb84f65d09bbd771a692d7739af3ff806f603`

修复后的验收器要求单类任务的预测行数等于 `n_test`，标签至多一种；零样本允许
零行。上游的身份、二元标签、有限概率及范围检查继续执行，指标表仍不允许这类任务
携带 AUROC。`NO_DATA` / `UNAVAILABLE_TRAIN` / `NO_ALLELES` 仍不允许预测行。
不会丢弃这些单类预测，也不会把单类任务计为可评估任务。

本机对这两份原始CSV复查：旧检查4项失败，修复后48项预测/指标一致性检查全部通过。
这不是完整检查点验收：三seed来源、冻结输入、标签匹配、主干及双进程重载仍由远端
完整流程检查。证据保存在 `results/ft03_single_class_contract_review_20261117/`，
旧检查和原始CSV保留；结果目录不入Git。

## 接续契约

当前训练不中断、不修改活跃队列钉住的源码。等旧队列在 family 验收边界停止并释放
共享锁后，保留失败现场，备份旧源码，再用新root接续。已完成训练作为候选复用，
必须重新经过完整验收；不因验收代码缺陷重训，也不改seed或选择规则。

队列新增 `--folds family time`：默认仍为 random/family/time；请求必须非空、无重复，
按固定折顺序执行。`queue_scope.json` 冻结折与seed，已有root不能换范围。
旧版无scope文件的root按全三折认领，不能缩减后冒充完整完成。
完成回执明确列出本root实际完成的折，仍注明全G4和独立外部验证未完成。

random 已封存的验收与统计保留在 `g4_ft03_queue_20261117_poolfix_v2`，
不为本次单类修复重复运行或覆盖；对应结论见
[random结果说明](g4_ft03_random_results_2026-11-17.md)。

## 本地验证

回归测试先在旧代码上复现4失败；修复后相关轻环境套件50 passed / 4 skipped。
新增测试覆盖空集、全0、全1、行数不符、两类误标、其他不可用状态误带预测，
以及全三折/指定两折的执行、复用、篡改拒绝、scope变更拒绝。
4个skip是torch汇总测试，完整环境真实执行。全量非slow：轻环境1393 passed /
21 skipped / 7 deselected；完整环境1411 passed / 3 skipped / 7 deselected。
ruff通过；ProSST专用环境未因本次验收修复重跑，不冒充全部重依赖已认证。
本次不产生新科学效应量或置信区间。

## 实际接续与空标签头修复

family 三seed原训练均已正常结束：seed42/43/44 wall分别988/3131/1430秒，
原权重与日志保留在原训练目录及 `g4_ft03_queue_20261117_poolfix_v2`。
旧验收共误拒12处单类任务。随后以2a6076b部署至独立root
`g4_ft03_queue_20261117_singleclass`；330项前置审计通过，但首个重载进程在
导出阶段把零标签任务送入AUROC函数，触发空数组异常。该root按失败保留，
不能因推理已经完成就宣称重载验收通过。

本次导出器逐任务检查样本/任务维度、二元观测掩码、标签及概率范围；仅输出有标签行。
有两类标签才计算AUROC，空标签与单类任务明确写JSON null，保留所有19个任务的元数据。
单类合法预测行继续保留。复用三份训练权重，在新的
`g4_ft03_queue_20261117_singleclass_v2` 重新执行family验收，再接time；训练成本
必须从原poolfix_v2日志读取，不能误用没有训练记录的失败root。

同时队列支持显式 `--device mps --folds genome_clonal`。默认仍为CUDA三折，
不自动新增折。scope冻结设备；历史未记录设备的scope仅按CUDA解释。
MPS阶段开始前拒绝其它Python作业；这是保守的Python进程守卫，不是全系统GPU独占证明。

验证：新增空标签、单类与非法输入导出回归，MPS参数传播、设备切换拒绝与进程守卫测试。
全量非slow轻环境1409 passed / 21 skipped / 7 deselected，完整环境1427 passed /
3 skipped / 7 deselected；ruff通过。ProSST主套件的已知skip保留，本轮未复跑专用环境。
这些是软件验证结果，不能代替尚待完成的远端重载与科学统计。
