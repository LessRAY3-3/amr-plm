# FT03 重载汇总索引修复与接续（2026-11-17）

本页记录索引修复时点；其后完成的统计见 [random结果](g4_ft03_random_results_2026-11-17.md)，
尾部全部原件恢复见 [来源复核](proteingym_tail_recovery_2026-11-17.md)。下方现场状态保留供追溯。

## 已核实现场

- 4070 的 `g4_ft03_full_resume_20261116` random seed 42/43/44 均以 rc=0
  结束训练，驱动记录分别为 14810 / 15305 / 9842 秒；三个完整检查点各 734335627 bytes。
- 原始产物检查 360 项通过，但 seed42 repeat_a 出现 CUDA index-out-of-bounds，
  验收状态为 `FAILED_RETAINED_RELOAD`。旧 shell 将验收 rc=4 错记成最终 rc=0，
  不得据其最终退出码认定成功。family/time 没有继续启动。
- M3 与 4070 均可连接；接续前未发现相关训练/调度进程，4070 GPU 空闲。
- 38 份轻量结果、日志和源码已收回并逐 SHA 验证；大检查点只记录远端 SHA。
  本机凭据：`results/remote_harvest_20261117_evening/harvest_receipt.json` 与
  `remote_manifest.json`。这些结果目录按仓库规则不入 Git。

## 修复和验证

`deterministic_forward` 的汇总矩阵形状是 `[genome_count, allele_count]`，
赋值应为 `weights[genome_index, allele_index]`；旧实现将两者反写。
当一个样本包含多条序列时，列序号会超出行数。修复仅交换赋值索引，
不修改训练脚本、检查点、输入、模型选择规则或历史预测。

新增四组 CPU 合成测试：不均匀分组、每组一条、单组多条、末组多条，
包含 padding 与多个输出头。独立按分段均值计算期望值。
旧实现 3 failed / 1 passed；修复后相关套件完整环境 68 passed，
轻环境 64 passed / 4 skipped（没有 torch）；ruff 通过。
这只能证明合成汇总逻辑正确，实际检查点仍须通过双进程 GPU 重载。

## 部署与保留记录

远端工作目录：`/home/lessray/amr-exact-repair-20261108/g4_repair2_20261115`。
原 acceptance/statistics 脚本保存在 `results/source_snapshots_20261117_poolfix/`，
`deployment.json` 记录新旧 SHA。新增队列与缺失的 `g4_repaired_statistics.py` 依赖，
不改旧 shell 或旧验收目录。

第一次新队列 `results/g4_ft03_queue_20261117_poolfix` 在预检阶段因缺少
`gene_inventory.csv` 停止，未启动训练。补齐以下冻结输入并核对固定 SHA：

- `data/processed/audit_v3/gene_inventory.csv`
- `data/processed/genome_ani99/genome99_cluster.tsv`
- `data/processed/genome_ani99/genome99_cluster.provenance.json`

当前接续目录为 `results/g4_ft03_queue_20261117_poolfix_v2`，启动 PID 10766。
原始检查再次 360 项通过；六次真实 GPU 重载均成功，验收 rc=0，耗时 283 秒。
三个 seed 各 8647 行预测，两次独立重载的最大差异均为 0。
相对于训练原预测的最大差异分别为 0.0007263422 / 0.0008328259 /
0.0004978478，单独披露，不要求其为零。总状态为
`FT03_REPEAT_ACCEPTED_DRIFT_AUDITED`。队列已进入 `stats_random`，
统计尚未宣告完成；PID 和 GPU 占用本身不构成完成证据。

队列复用三个 random 检查点，依次执行双进程重载、repeat_a 配对统计，
然后才推进 family/time。各折检查点目录隔离，失败保留，半成品不覆盖。
最终结论以验收、统计回执和文件 SHA 为准；当前三 seed 效应量、CI、
正式 TOST 和全项目结论均未由此次修复重新认证。

## 推送前验证与并行来源核查

修复后的全套非 slow 测试：`.venv-ci` 1375 passed / 21 skipped / 7 deselected；
`.venv` 1393 passed / 3 skipped / 7 deselected。轻环境新增四个 torch 测试跳过，
完整环境真实执行。没有把单层覆盖冒充所有依赖均已验证。

M3 只读来源核查新增如下证据，均不更新旧科学结论：

- 当前 `boltz2_aff.ckpt`（2062139170 bytes）SHA256 为
  `dcc5cd3722b1c9eaa34267e4ae32f55cbbf1963f4c19319381ccfa30fdd2ca9e`；
  `boltz2_conf.ckpt`（2286561469 bytes）为
  `090e82ac8c92f5e943fa1b39e7410a44027bea7243c0bbb3caa67a77fc1428e1`。
  均与现存下载元数据一致，revision 为 `e98526ea6289e9a7ae12bbc6eb4a0c73c5f17792`。
  **这不是对历史运行实际使用权重的追溯证明**，旧 provenance 绑定缺口仍披露。
- M3 原有 ProteinGym substitutions zip 包含尾部清单全部 39 个 assay。
  原始 CSV 已收回为 `proteingym_tail39_originals.tar`（269107200 bytes），
  每份字节数与 SHA 已核验，原 zip 摘要和成员路径保存在
  `proteingym_tail39_source_manifest.json`。旧 normalized/逐变体模型评分仍缺，
  原始 CSV 的恢复不证明旧预处理或 bf16 是相关性偏差的原因。

上述来源文件均在本机 `results/remote_harvest_20261117_evening/`，不新增入 Git。
