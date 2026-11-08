# M3任务分工：Oxford公开读段接入

用户明确要求将工作分配给M3，出门期间继续运行。使用已经冻结的`candidate_manifest_v2/assembly_manifest.json`（SHA256 `149a220992cf0242670d12fa2efeb19dc7ee2e1261d38be5b7f7769d04029da8`），只取Oxford全部1563株、3126个paired Illumina FASTQ，共409,629,803,255 bytes；不按标签或预测挑选样本，不改变原纳入规则。

M3拥有64GiB内存、16逻辑CPU，启动前磁盘可用约707GiB。本任务4个下载worker，仅向冻结ENA HTTPS地址读取，逐文件核对大小和发布方MD5并计算SHA256。预检全量所需空间并预留100GiB；逐文件再次检查余量。不安装新组装环境，不与4070的Japan队列写同一目录。两株Oxford技术试运行已在4070保存，本次全队列读段存档仍保留它们，后续可核验复用其组装。

后台任务以nohup和caffeinate启动，SSH/本机聊天断开后可继续。机器仍须保持开机联网，笔记本不可因合盖或断电进入睡眠。每个文件有receipt；完成者重启时重新核验SHA，失败者保留失败记录，不自动将失败转为成功。网络下载最多3次尝试；超时或校验错误进入明确FAILED。

- 主目录：M3 `/Users/leisirui/amr-exact-repair-20261108/oxford_intake_20261109/`
- 源码/清单快照：`source/`；逐份传输SHA已核对。
- 进度：`output/state.json`；日志：`run.log`；完整结束摘要：`output/summary.json`。
- 读段：`output/reads/<run>/read1.fastq.gz`及read2；旁边保留校验receipt。
- 本地启动回执：`results/external_followup_20261109/m3_oxford_intake_launch.json`。

此任务只是下载和完整性核验，不能算作组装、污染/物种确认或独立验证。4070继续Japan组装→质量→历史排重/同版本注释；Oxford后续组装、两队列模型评估以及受影响G4重训仍须另行完成。M3队列不能自动代表这些工作全部完成。
