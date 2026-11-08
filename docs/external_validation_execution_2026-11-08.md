# 外部独立验证接入实测（2026-11-08）

> 后续更新：已另找到Liverpool主药逐株标签，并完成公开注释压力测试，未显示优势。详见[搜索与实测结果](external_search_results_2026-11-08.md)。下文保留CCRE接入阶段记录；“没有外部AUROC/缺主药AST”只描述该阶段和该队列，非当前所有候选状态。正式独立验证仍未完成。

**结论：已完成历史样本身份补映射、候选队列逐株连接和实际模型工件核查；尚未完成独立验证。主终点缺逐株表型，序列去重与新输入特征契约尚未验收。没有生成外部 AUROC，也没有宣布 A4.1 通过。**

本轮承接 `external_validation_feasibility_2026-11-08.md`，不是重复来源调查。结果目录为 `results/external_validation_20261108/`；旧审核归档与历史训练/切分工件未覆盖。

## 1. 已执行及结果

| 项目 | 实测结果 | 含义 |
|---|---|---|
| BV-BRC 公共 genome 元数据 | Ec 119,702 + Kp 43,642 = 163,344 条；分页总数、连续性、SHA 校验通过 | M3 正常访问公开 genome 接口，本机此前 403 不代表数据不存在 |
| 历史 22,866 个 genome | 22,866 个均找到 genome 元数据；22,726 个映射至真正 SAM BioSample 编号 | 不是仅核查监督训练集；覆盖原始候选 AST、inventory、labels、cache 的已接触并集 |
| 剩余身份盲区 | 140 个没有 BioSample/SRA/Assembly 公共编号 | 不能当作无重叠；需原始全基因组序列比对或可核实的源样本登记 |
| CCRE 两项目 | PRJEB39943 / PRJEB51224 当前无直接 accession 重叠命中 | 仅编号筛查；未完成序列/患者独立性核查 |
| 历史 EuSCAPE | PRJEB10018 中 1,545 个样本命中旧暴露 genome，均为 K. pneumoniae | 这些样本明确排除；不能将整项目称为独立数据 |
| 论文 CCRE 附表 | 548 株，548 个唯一 run，全部连接到 ENA | 论文队列与门户登记终于逐株对账；不能拿全部项目条数作论文样本量 |
| 元数据筛选 | 55 株潜在患者重复排除；1 株物种登记冲突待序列确认；余 492 株通过元数据初筛 | 492 不等于通过独立性验收 |
| 主药 pip/tazo | 公开附表没有逐株 AST 列，当前主终点可评估数 0 | 不得拿总体耐药率、基因预测或碳青霉烯分组代替 |
| 次药 ertapenem | 492 株中 R=178、S=277、Missing=37，455 株有 R/S 标签 | 仅有标签的候选数；没有计算预测效果，也未改成主终点 |

身份主表：`identity_audit_final/historical_crosswalk.csv`；候选逐株排除表：`identity_audit_final/candidate_identity_screen.csv`。`identity_audit` / `identity_audit_v2` 保留为中间记录，现行报告只引用 final。

纠正了一个会漏匹配的真实数据问题：部分 BV-BRC 的 `biosample_accession` 栏填的是 ERS/SRS，而非 SAM 编号。解析按 accession 类型判断，使用 ENA 的 run 和 secondary sample 别名补齐；不按“字段非空”就判映射完成。研究项目号或菌株名不作为同一样本的充分证据。

具体物种冲突为 **TR26_S09 / ERR8774719 / SAMEA9455258**：论文 E. coli 队列与 ENA 的 K. pneumoniae 登记不一致。记录待序列确认，没有凭论文或门户任一方静默改写。

## 2. 逐株表型处理及数据接触历史

来源：出版商正式补充材料 [mmc2.xlsx](https://ars.els-cdn.com/content/image/1-s2.0-S2666524725002496-mmc2.xlsx)，SHA256 `3e545ba80c5803ef5740967960860c2a9b3d23504abc41c0a984d23bb30b0885`；Sheet1，548 数据行、75列。论文：[CCRE E. coli 原文](https://pmc.ncbi.nlm.nih.gov/articles/PMC13259978/)。

- 使用原文 PHAS interpretation 的逐药 S/I/R。R=1、S=0，I排除，Missing/空值保留为缺失；不重新解释 MIC、不填补、不把未测视为敏感。
- `ccre_linkage/identity_qc.csv` 与 `secondary_ast.csv` 分开；每个输入 run 均有身份/QC记录。另存 `ccre_schema_audit.json` 的原始字段清单。
- 最初为核查结构查看了表头及前两行，含两株碳青霉烯 S/I/R；之后解析了全部次要药物表型。已见论文总体统计，**不得称完全未接触或全程盲态**。尚未连接任何模型预测或根据外部效果选模型。
- 论文按碳青霉烯 R/I 与 S 对照招募，适合外部分布压力测试，不能直接估计连续临床人群 PPV/报警率；患者重复标记按论文提供值保守排除。
- Microreact 项目 JSON 可读，原始 Excel 文件服务两台机器均返回500；PMC附件入口返回下载挑战页面；Europe PMC附件接口返回服务连接失败。最终取得的是出版商原始 Excel，不把 HTML/XML 错误页当数据。
- ENA 一个示例 BioSample 的属性没有逐药 AST；这只是单条检查，不能推论全数据库没有。补查 BV-BRC `genome_amr` 编号入口两次403，未取得额外主药候选；访问失败不等于零候选。

## 3. 模型与序列仍有哪些具体工作

`model_readiness.json` 对 `models/rescue_router_early_warning` 的178个清单成员逐一SHA核验，全部匹配。该工件是 **early_warning 切分训练的 A4.1**，不能冒充全数据或 family 模型。

- E. coli/pip-tazo 有已有模型（训练758、R=48），但原嵌入缓存缺可核实 revision/layer 契约，不能直接添加外部 embedding。M3 找到 ESMC-600M 权重快照 `fcc9d36f5fff97d9bb69a36e3252de61cc78c968`，其存在本身不能证明历史缓存就来自该快照。
- E. coli/ertapenem 在该 bundle 为 `UNAVAILABLE_CLASS_COUNTS`（训练84、R=0），所以无法直接拿它去测455株。有外部标签不等于已有可用部署模型。若继续次药研究，需先以既有开发数据重建并固定适用模型，明确属于新的评估版本。
- M3 未找到 `~/bvbrc_assemblies`，本轮没有下载候选 reads、组装、重做 calling 或进行全基因组去重。140株身份盲区尤其需要原始序列或可核验交叉表。所有候选 `sequence_qc=NOT_RUN`、`independent_accepted=False`。
- 尚未完成确认性模型工件冻结、样本量精度仿真或正式评价方案冻结；这份接入报告不冒充预注册。主药继续为 pip/tazo，次药不因标签易得临时升级。取得缺失数据后，先固定模型/特征、资格与统计规则，再冻结预测并评价。

这几项限制会阻止“独立验证已经通过”的结论；本轮没有改变历史探索性效应量，也没有证明历史效应量错误。

## 4. 外部数据的最小需求

主终点需要 CCRE 的 **逐株 pip/tazo 实验 AST**：`Sample name` 或 `Run accession`、S/I/R、MIC及单位/不等号或抑菌圈直径及单位、测试方法、解释标准及版本、缺失/冲突说明。保留548株完整清单，未测明确标缺失，不能只给耐药或成功样本。已有标签表或作者补充材料均可，必须能追溯来源。

另一项是历史140株的原始组装或 `genome_id → BioSample/Assembly` 来源登记，及候选548株的组装（或经QC的reads）。不需要患者姓名；去重只需不可逆的患者分组码或研究方确认的重复标记。

可供发送给数据提供方的请求文字如下（**只拟稿，未发送**）：

> 我们拟对预先固定的耐药预测方法进行外部验证，正在使用 CCRE E. coli 研究的548株公开序列与补充表。公开附表提供碳青霉烯逐株AST，但未见piperacillin–tazobactam逐株结果。可否提供以Sample name或ENA run关联的完整pip/tazo实验结果（S/I/R，MIC或zone diameter及方法、标准/版本、缺失标记），及可公开的组装文件/链接？我们会排除开发数据重叠和潜在患者重复，保留阴性结果，并按要求引用和遵守数据使用条件。另请协助核实TR26_S09 / ERR8774719的物种登记差异。

## 5. 复现与检查

```bash
# 公共元数据下载可在M3执行；不读取私有凭证。
python experiments/external_validation_intake.py fetch-bvbrc --root RESULTS_DIR
python experiments/external_validation_intake.py resolve --root RESULTS_DIR
python experiments/external_validation_intake.py report --root RESULTS_DIR --output NEW_REPORT_DIR
# XLSX只读解析需要openpyxl；本轮用桌面应用的bundled Python。
python experiments/external_validation_ccre.py --root RESULTS_DIR --identity-audit NEW_REPORT_DIR
```

旧源响应有 SHA 与URL，续跑校验不一致即终止；分页缺页/总数改变终止；输出目录拒覆盖。新脚本边界测试涵盖ERS/SRS别名、GCA/GCF格式、I/缺失不作S、物种冲突、潜在患者重复、旧暴露、重复run、真实零MIC保留；元数据通过仍不能判独立。

本轮 ruff 全库通过，`.venv-ci` 与 `.venv` 各运行新边界测试及CI卫生测试：8 passed；未宣称重跑了全部模型/慢测试。代码基线 `1554ba6`，本轮新增代码/文档提交另记。数据来源与所有产物 SHA 在本轮 evidence manifest 中；旧 release 不重打包覆盖。
