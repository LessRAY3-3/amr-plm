# 外部序列补齐与同版本calling复核限定

写于4070历史组装SHA核验后、Liverpool新calling/序列相似性结果生成前。已知上一轮公开注释模型表现，故本轮是预先限定的流程敏感性复核，不是新盲态验证。

- 原始13,502组装逐文件校验历史SHA；额外53个无accession旧样本只在恢复SHA与原manifest相同时接受。原目录不变。87+53覆盖原140个无accession样本的序列，不意味着已补出其公共BioSample编号。
- Liverpool ZIP按固定URL、总长度、ETag和Last-Modified续传，各分块SHA留档；每个ZIP成员CRC通过才发布FASTA，全部完成后再验完整ZIP。762样本清单按上一轮manifest，禁止按模型效果选择样本。
- 基因组QC保留长度、contig数、非ACGTN计数及文件SHA；异常留痕，不事后任意删样本。用同源contig内容正反链规范化、排序后的SHA查完全相同组装（对contig顺序/方向不敏感，但不同组装断点可能不相同）。
- Mash2.3，k21、sketch1000。相对13,502+53旧序列报告最近距离及distance≤0.01且p≤1e-5近缘候选；Mash近缘不等于同一个患者或明确泄漏。范围仅此13,555组装，另9,311历史暴露样本未获得本轮序列比对，不宣称覆盖22,866全部历史暴露。
- 使用原AMRFinderPlus4.2.7/DB2026-08-07.1，nucleotide、-O Escherichia、threads1，无额外--plus。新输出隔离保存，失败样本保留拒判；不复用旧作者注释冒充重calling。
- 若计算模型，固定上一轮隔离bundle与重建的354条参考等位缓存，不重新拟合、不调整路由/阈值/solver。新的未解析等位名继续使整个genome embedding缺失，不能部分平均。
- 同版本结果先报告完整输入覆盖和共同R/S子集的route/presence/embedding三seed AUROC及paired B10k（seed42，genome单位）。另将去除上述近缘候选后的结果标为保守相似性敏感性分析；无双类/样本不足如实N/A。原外部阴性结果不覆盖。患者分组及全部历史暴露序列独立性仍不假定已通过。

输出根：4070 `/home/lessray/amr-external-20261108`，本地 `results/external_sequence_recovery_20261108`。不推送、不部署、不修改历史切分/模型。
