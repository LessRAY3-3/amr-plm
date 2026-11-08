# 新候选公开读段组装试运行限定

沿用外部接入协议，此阶段只验证序列处理，不计算模型预测。日本和Oxford各选source_id字典序最前、且唯一run/恰有两个完整FASTQ链接及大小/MD5的两株；不按MIC或模型得分选。冻结清单SHA `d2a1f5cdcabc33e39a5fef4a8786b7a83ac70790270283a17e9c71f954bd905c`，总1,033,227,070 bytes。

4070独立目录执行：逐FASTQ核对ENA提供的bytes和MD5，另算SHA256；fastp默认质控并启用`--detect_adapter_for_pe`，4线程；SPAdes4.3.0 `--isolate -t 4 -m 12`，输入成对清理读段。软件安装在隔离conda前缀，保留确切版本/构建/来源列表、安装自检、命令、退出码、耗时和失败记录。参考[SPAdes官方说明](https://ablab.github.io/spades/running.html)和[fastp官方说明](https://github.com/OpenGene/fastp)。

保留原始读段、清理结果、组装contigs与SHA，报告所有contig及≥500bp contig的数量、总长、N50和GC。这里的质量摘要不是最终纳入标准或物种/污染认证。试运行不修改历史模型、数据库、阈值或标签，不据组装成功宣称独立验证通过。批量执行和预测前另固定完整队列、质量/物种/污染/重复/患者处理、MIC定义、模型和终点；不足条件如实披露。
