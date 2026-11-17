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
