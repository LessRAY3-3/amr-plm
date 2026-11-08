# 4070历史序列恢复与外部序列复核

> **2026-11-09后续更正**：同一588株上新调用route较旧调用仍改善，但按近缘分量bootstrap后，route−presence的95% CI为[−0.009731,0.201535]、跨0，优势证据不稳健。另9,311份已按原SHA恢复，22,866编号最后版本完整筛查后，严格可评分集合降为9株（6R/3S），route−presence Δ=0、CI[−0.225000,0.285714]。更早文件版本及患者关系缺口仍在；新队列处理中。详见[补充结果](external_completion_results_2026-11-09.md)。下文保留原阶段数值及当时状态，不能忽略此相关性限制。

**13,502个原始组装全部核验通过；额外53株全部从公开BV-BRC接口恢复，且与历史SHA一致。原140株无公共accession样本的序列缺口现已覆盖。** 这是序列恢复验收，不等于补出了公共样本编号，也不等于完成整个研究的独立验证。

## 已完成的历史侧核查

- 机器：用户指定的`ssh win4070`。原目录`/home/lessray/bvbrc_assemblies`；本轮隔离目录`/home/lessray/amr-external-20261108`。
- 原13,502个FASTA全部匹配历史manifest最新成功记录的SHA；缺失0、额外0、损坏0，共70,933,957,721 bytes。原manifest SHA `ace743ce4b62610823e4fb5227686c339fbb9061252dc1cc49d37f427cffa22e`。不是仅检查文件名或大小。
- 53株恢复：47 Ec + 6 Kp，共271,828,152 bytes；53个均`RESTORED_IDENTICAL`，失败0。使用项目原下载逻辑，对API contig MD5检查后再比较完整FASTA历史SHA；新文件在`recovered53/`，原目录未改。
- 原140个无accession样本：87在原13,502中，53为本轮补齐，序列覆盖140/140。另有9,311个历史暴露样本尚未纳入本轮序列面板，不能把13,555面板说成22,866全历史序列覆盖。
- 已建立Mash2.3 / k21 / sketch1000的13,555样本面板；另为全部序列生成保留重复contig数量、对contig名称/顺序/正反链不敏感的内容SHA。不同组装断点仍可能产生不同SHA，因此精确匹配与Mash近缘筛查分开报告。

## 真实发现：文件SHA唯一不等于序列内容唯一

13,555个文件对应13,551种规范化组装内容，有4对内容完全相同：

| genome对 | 身份登记 | 原ANI99分组 | 原四切分中的训练/测试交叉 |
|---|---|---|---|
| 562.20499 / 562.22426 | 相同BioSample SAMN04015003 | 同簇 | 无 |
| 562.42762 / 562.42858 | 不同BioSample SAMN04014925 / SAMN05170083 | 同簇 | random的9个共同药物有交叉；其他3切分无 |
| 573.15217 / 573.15420 | 相同BioSample SAMN04014953 | 同簇 | 无 |
| 574.26 / 574.27 | 不同BioSample SAMN04448224 / SAMN04014892 | 同簇 | 无 |

共同药物标签没有冲突；不凭序列相同就自动合并不同BioSample。历史日志“文件hash唯一、无精确重复”的表述需要限定：文件字节SHA只能说明文件不相同，不能排除内容一致。原ANI99 grouped bootstrap已经将这些对分在同簇，但**分簇bootstrap只处理评估相关性，不消除训练/测试重复**。random不得称严格序列隔离；此核查没有修改原split或重算原headline。family/time等不能因这一对random交叉而直接宣布无效。

复核已有`audit_followup_20261108/analysis_m4`逐genome删除产物（逐文件SHA一致）：在涉及的9个random/Ec/logreg格，仅删除测试侧重复样本、保持原模型预测时，embedding−presence Δ的最大绝对变化为0.00211655，9格均未翻号；主药pip/tazo变化+0.00010293。这是既有固定预测诊断，不是去重后重训结果，不能外推至rf/xgb或证明泄漏完全无影响。逐格来源与SHA保存在`existing_logreg_duplicate_deletion_sensitivity.csv`。

## 外部序列、同版本注释与重叠筛查：全部执行完成

[Liverpool原作者组装包](https://datacat.liverpool.ac.uk/3008/7/genomes.zip)完整下载1,256,671,748 bytes；SHA256 `2381e2f089816040b9b99a296e6cf924f4160eb20f01070afa1e8b88d2b2834a`，完整文件MD5 `3b57f1be03a6de15941605bd424f9615`与发布方Content-MD5一致。762份FASTA全部通过ZIP成员CRC。原始ZIP和全部FASTA保留4070隔离目录，本地保存下载收据、注释和核查证据。

762/762份完成AMRFinderPlus **4.2.7 / DB2026-08-07.1**调用，失败0；采用原训练调用的nucleotide/Escherichia参数，未启用`--plus`。CPU调用由8并发续为16并发，工具、数据库及输入SHA不变；9个未完整确认的旧报告保留并重放，结果逐字节一致。版本、命令、数据库文件SHA、每株返回码和报告SHA全部留档。GPU未参与本轮调用。

组装长度4,724,104–10,243,003 bp；B8、I10、E79超过8 Mb，仅标记供后续质控，不根据结果事后删除，也不把长度异常直接判为污染。未发现ACGTN以外字符。全762株内部规范化组装内容重复数为0。

相对历史13,555份组装的10,328,910个Mash配对全部计算并对账：

- 规范化组装内容完全相同：**0株**。这不能排除同一样本不同组装或不同切断方式。
- Mash2.3/k21/s1000，预定`distance≤0.01 且 p≤1e-5`的近缘候选：**742/762株**；其余20株。Mash阈值是筛查规则，不等于精确ANI或同患者判定；近缘不自动等于数据泄漏。
- 面板以外仍有9,311个历史暴露样本未作序列比对；患者独立性仍未验收。不能因0精确匹配宣称独立性通过。

执行限定见[本轮协议](external_sequence_followup_protocol_2026-11-08.md)。协议写于本轮调用/相似性结果之前，但此前已知该队列的模型效果，因此本次属于探索性敏感性复核。

## 固定模型的同版本注释敏感性结果

沿用上一轮隔离bundle，**没有重拟合、重新选择阈值或修改原split**；模型manifest SHA `be3cea2f943df4ea088cc5a1cfe5777f43d485669a7885aef51c6feb3d75e2f3`与原模型一致。继续使用已有354条命名bla参考序列嵌入，不代表获得每株实际蛋白变体的表征。新注释使734/762株的合格特征集合发生变化；任何未覆盖等位名均整体拒绝embedding，不采用部分池化。

全部762输入和原634个R/S标签逐株对账；I、缺失和未连接标签未改作S。9株缺参考等位嵌入，47株无合格特征，route共56株拒判；其中46株有R/S（8R/38S）。覆盖必须与性能一起阅读：

| 臂 | 全762输入可评分 | 634个R/S可评分 |
|---|---:|---:|
| presence | 715 | 595 |
| embedding | 706 | 588 |
| route | 706 | 588 |

共同可评分588株（183R/405S）的结果：

| 比较 | AUROC，3-seed mean±std | 同子集presence | ΔAUROC | 配对95% CI |
|---|---:|---:|---:|---:|
| route vs presence | 0.602105 ± 0.000000 | 0.504594 ± 0.000000 | +0.097511 | [0.043054, 0.154096] |
| embedding vs presence | 0.531411 ± 0.000000 | 0.504594 ± 0.000000 | +0.026816 | [−0.041472, 0.096288] |

seeds42/43/44；genome_id配对bootstrap B=10,000、seed42，两比较均10,000有效重采样。三seed相同不表示抽样不确定性为零。区间按样本计算，没有处理未知患者关系及克隆相关性，也没有进行多重比较校正。

**支持的有限结论**：在本次同版本调用、可评分子集与固定模型条件下，route相对presence有正向差值证据；绝对AUROC约0.60仍有限。embedding单独相对presence的区间跨0，不支持“蛋白语言模型普遍优越”。这是已揭盲队列上的探索性结果，不是新的确认性检验。

上一轮作者注释结果完整保留：625株共同可评分，route0.477217、presence0.510602，Δ−0.033385，CI[−0.097472,0.029665]。本轮可评分子集变为588株，不能将0.477→0.602全部归因为注释版本的因果效应，也不能用新结果覆盖旧阴性结果。

### 排除近缘候选后的预定敏感性结果

排除742个近缘候选后，20株中仅**12株**同时有R/S且可评分（9R/3S）：

| 比较 | AUROC，3-seed mean±std | 同子集presence | ΔAUROC | 配对95% CI |
|---|---:|---:|---:|---:|
| route vs presence | 0.666667 ± ≈0 | 0.592593 ± 0 | +0.074074 | [−0.150000, 0.444444] |
| embedding vs presence | 0.259259 ± 0 | 0.592593 ± 0 | −0.333333 | [−0.750000, −0.045455] |

同样B=10,000，其中9,671次双类有效重采样；单类重复被剔除并计数。route差值区间跨0，不能证明远离历史近缘样本后仍有优势；embedding负向结果照实保留，但样本极少，不能外推为普遍劣势。该20株也未通过全部历史暴露/患者独立性验收，不称“12株独立验证”。

## 对现有结论和下一步的影响

1. **最高优先级：限制外推。** A4.1继续标为探索性原型。可增加“同版本调用下的固定模型压力测试及近缘排除敏感性分析”，不能写“独立/部署验证通过”。真正的确认性验证仍需新且未据效果开发的队列、完整暴露去重、足够R/S数量及预先冻结的终点/拒判规则。
2. **高优先级：限定random结果。** 本次发现的1对训练/测试内容重复需要在方法和局限中披露；已有logreg删除诊断变化小，不等于所有模型经去重重训验证。若未来把random严格无重复作为主张，需要按规范化内容分组重新划分并重训；当前不更改既有四轴定义和历史headline。
3. **中优先级：记录调用及覆盖依赖。** 固定调用版本与数据库，同时报告56个拒判和完整输入账；缺嵌入不能静默替换或挑选样本。新增等位嵌入/新路由若要开发，应另行冻结开发方案，不能在本队列上反复修到显著后当确认结果。
4. **不建议为凑结论追加小样本试验。** 12株的远缘分析不足以作强推断；恢复缺失序列和同版本复核已完成本轮必要计算。补全其余9,311份历史序列、患者关系及未来独立队列是不同层面的后续工作，不能用现有阳性差值替代。

## 证据与复现

本地`results/external_sequence_recovery_20261108/`：`historical_verify_summary.json`、`historical_verified_files.csv`、`historical_manifest.csv`、`recovered53_summary.json`、`historical_fingerprints.csv`、`recovery_coverage_summary.json`、`historical_exact_duplicate_groups.json`、`historical_duplicate_split_audit.{json,csv}`。脚本均为本轮新增`experiments/external_sequence_*.py`及`external_public_zip_download.py`、`external_stream_calling.py`、`external_overlap_screen.py`、`external_samecaller_evaluation.py`。

同目录`sequence_reports/`包含762份调用报告、工具/数据库/输入SHA、CRC与调用对账、Mash逐株最近邻及近缘配对。`pipeline_state.json`为COMPLETE。`sequence_reports.tar.gz` SHA `73bc5482f89c8db6c790e18ab9d8ff105c04d4d994e9f80c806bded695ed2fc2`。

`results/external_samecaller_20261108/pilot/`包含`evaluation.json`、`near_excluded_evaluation.json`、逐株预测/trace、调用变化与嵌入覆盖、执行前输入/模型冻结SHA。`reconciliation.json`核验原模型、全部标签和输入、冻结SHA、独立rank公式AUROC及分臂覆盖全部通过。通用评估内核原始输出保存为`evaluation_kernel_output.json`；最终JSON只将scope标为同版本敏感性分析，`scope_clarification.json`证明数值未改。

复算入口（使用新的输出目录，避免覆盖本轮证据；需保留原pilot依赖及本轮报告）：

```sh
.venv/bin/python experiments/external_samecaller_evaluation.py prepare --calling results/external_sequence_recovery_20261108/sequence_reports/liverpool_calling --screen results/external_sequence_recovery_20261108/sequence_reports/overlap_screen/sample_screen.csv --root results/external_samecaller_reproduction
.venv/bin/python experiments/external_samecaller_evaluation.py evaluate --calling results/external_sequence_recovery_20261108/sequence_reports/liverpool_calling --screen results/external_sequence_recovery_20261108/sequence_reports/overlap_screen/sample_screen.csv --root results/external_samecaller_reproduction
```

本次恢复/内容指纹/CI卫生定向检查在`.venv-ci`和`.venv`各10项通过；ruff全目录通过。没有宣称全部研究实验重跑。原始组装、模型、切分和用户已有manifest改动未覆盖。commit写入时pending (base `ad5c861`)，最终源码commit和证据SHA见`release/external_sequences_20261108/release_manifest.json`；执行机器win4070，预测/统计/核查m4air。本轮未推送或部署。
