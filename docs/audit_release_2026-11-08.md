# 审核版本归档与交接（2026-11-08）

本轮由当前执行者复核，未声称 Kimi 或另一审稿人已签署。用户授权执行下一步后，源码修复、补充分析脚本、文档勘误及外部数据可行性报告纳入一个本地 Git commit；不推送、不发布。最终 commit、归档文件大小及 SHA256 见本机 `release/audit_20261108/release_manifest.json`，在提交后生成，避免自指哈希。

## 审阅顺序

1. [结果与严重度](audit_results_2026-11-08.md)：代码风险、两套bundle前后重放、110格补充分析、负对照和小样本限制。
2. [执行前协议](audit_followup_2026-11-08.md)：原 SHA256 保持不变，不把已揭盲事后分析改称预注册。
3. [主张—工件索引](claim_artifact_index_2026-11-08.md)：关键数字绑定到对应版本，历史缺失字段如实保留。
4. [外部验证可行性](external_validation_feasibility_2026-11-08.md)：三个可下载元数据项目、22,866个已接触genome登记、尚未解决的身份/序列去重与AST连接问题。

## 固定了什么

- overlay表征契约与覆盖检查、缺嵌入拒判、完整genome输入对账；旧DEFAULT_NO_OOF保留诊断口径，prediction_usable=False。
- 两套历史模型读方前后重放：每套392 genome，路由不变，分数差≤预定1e-12；36个有限分数诊断AUROC差0，不能误称36个可信部署任务。
- 三项补充分析：固定表示经验上限、两类映射负对照、固定预测删除影响；完整阴性/不可评估格保留。
- 双语摘要/结论、图表说明及对外介绍与现行限制一致。G4 random负向、family两格正向并存；S181T仍未验证；A4.1仍缺独立确认。
- 原先14个未提交bundle manifest和其他.scratch/data目录不纳入本轮源码提交；实际用于重放的两套本地bundle另入证据包，并绑定当时真实manifest。

## 本地归档结构

`release/audit_20261108/`（gitignored，不是公开GitHub Release）：

- `source-<commit>.tar.gz`：从本轮Git commit导出的源码/受版本管理文档。
- `evidence.tar.gz`：本轮结果、先前测试日志、执行协议留证、run_contract引用的输入缓存/分割、重放所用两套bundle、主张索引引用的结果/来源文件、外部元数据调查及机器环境版本清单。
- `evidence_manifest.json`：包内每个文件的SHA256；恢复后可逐个校验。
- `release_manifest.json`：commit、两个压缩包与成员清单的摘要、验收范围。
- `verify_archive.py`：不解压、不执行包内代码，逐成员流式核对SHA256并拒重复/多余/缺失成员。

归档包含私有研究数据，仅保存在本机。恢复时先解压源码，再覆盖证据包中的实际本地bundle快照（这些manifest可能早于源码提交时已有未提交格式转换）。证据包不含大模型预训练权重、全部历史实验原始输入或整套虚拟环境；可以复核本轮缓存分析和固定bundle重放，不能宣称可以离线从头重做全部研究。

## 验收与未解决事项

此前双环境完整非slow测试：轻量739 passed/8 skipped/1 deselected；完整依赖744 passed/3 skipped/1 deselected。本次后续变更为文档/说明文字，未改变统计或预测算法；定向router/followup自检与ruff再次核验。slow及跳过项不冒充覆盖。

已有结果manifest及run_contract逐项核对；源码归档绑定最终commit。早期`validation/source_sha256.json`是当时快照，后续文档继续编辑不回写该历史快照；现行版本以本归档源码为准。原报告中的“尚未commit/push”描述报告生成时状态，后续本地commit以release_manifest为准，未push仍成立。

尚未完成：独立外部队列验收、新输入嵌入真实来源契约恢复、确认性样本量设计、正式论文完整参考文献与作者信息。当前版本可交付复核，不能称论文已投稿就绪或临床部署已验证。
