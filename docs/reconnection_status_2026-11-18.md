# 11月18日恢复连接核查

观察时间：2026-11-18 22:18–22:21（Asia/Shanghai）。这是只读快照，不是持续在线保证。
本轮继续遵守[主线必做范围](minimum_closeout_scope_2026-11-18.md)及[延期清单](deferred_followups_2026-11-18.md)。

| 主机 | 实际状态 | 本地核查 |
|---|---|---|
| 4070 | FT03 队列标记 `QUEUE_COMPLETE_FT03_ONLY`，范围为 family/time | 新回收 time 的89个轻量文件，逐文件大小与SHA匹配；accept/stats输出摘要匹配 |
| M3 | clonal seed42结束，seed43运行，最新日志epoch 2 | seed42日志、事件与耗时表一致，退出0，27369秒；7项必需产物存在且非空 |

## 已确认与尚待完成

- time的3份检查点远端摘要与accept/stats两份seal输入记录匹配。检查点未下载或在本机加载。
- time含6份重载receipt；封存summary报告同环境重复重载差值为0，原运行与重载的最大差值约0.0005934。
  这不代表跨硬件训练复现，也不代表统计结论已全部本地复核。
- time三个seed日志均退出0，子进程耗时分别8780、14690、10483秒，合计33953秒（约9.43小时）；不是GPU纯计算时长。
- M3 seed42只达到训练阶段证据齐备，未因此通过整折重载或统计验收；seed43/44及后续阶段仍未关闭。
- time仍需本地统计对账、已知RQ5分母问题的独立勘误及报告整合。旧封存不覆盖，未验证内容不写成完成。
- 队列明确记录`all_g4_complete=false`、`independent_validation_passed=false`。没有自动恢复延期实验。

## 本地证据位置

以下均为本地保留的gitignored产物，不随本文上传：

- `results/reconnection_20261118/`：两机带UTC观察时间的队列/日志快照，以及摘要核查receipt。
- `results/remote_harvest_20261117_evening/time_accepted/`：89项轻量产物、远端manifest及收集receipt。
- `results/ft03_clonal_seed42_stage_20261118/`：阶段receipt、原始日志/元数据、摘要及核查脚本。

关键绑定：

- time manifest SHA256：`87a4d173e9a51247162dda8c98a3b76699f672b0a1399d2520e6e9478989e96e`
- time acceptance summary SHA256：`856b92b8ecad9f9de8ee1cb0d3ec589964a69eb7d38a99a092c0f13bd8e45b45`
- time statistics receipt SHA256：`58762a63e5850622be73149a9e4721e5926cd7b8cda114a643b18da6d7484a57`

本轮没有启动训练、加载模型、生成新预测、修改远端源码或更改既有队列。
