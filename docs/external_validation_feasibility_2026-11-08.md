# 独立验证数据可行性与接入方案（2026-11-08）

状态：已完成公开来源调查和三个 ENA 项目的样本元数据下载；**尚无队列通过独立性验收，未开展新队列效果评估**。这是接入方案，不是已注册/已完成的确认性验证。当前论文仍以探索性研究定位收口。

## 1. 本地排除名单必须覆盖全部已接触数据

已从原始候选 AST、audit_v3 标签/基因清单和现有嵌入缓存生成 22,866 个 genome 的并集排除登记，而非只看 13,502 个监督标签 genome。对应证据：`results/external_validation_feasibility_20261108/historical_exposure_genomes.csv` 和 `historical_exposure_report.json`。这只是 genome 队列暴露登记，不声称覆盖基础模型全部预训练数据。

上述本地文件没有完整 BioSample/Assembly 映射；BV-BRC 的只读 genome 元数据接口本次返回 HTTP 403，尚不能将全部旧 genome 映射至 ENA 样本。**未知映射不是无重叠，换数据库也不是独立性证明。** BV-BRC 官方说明其基因组及 AST 元数据来自 GenBank、RefSeq、BioSample 和论文等共享来源。[BV-BRC 数据来源说明](https://www.bv-brc.org/docs/system_documentation/data.html)

## 2. 候选来源与本次实测

下表数量为 2026-11-08 ENA `read_run` 元数据的 unique sample accession，非独立患者数、非可用 AST 数、非已经排除重叠后的样本量。原始 TSV、下载 URL、字节摘要保存在 `results/external_validation_feasibility_20261108/`。未下载逐株表型或测序序列。

| 来源 | 本次可访问规模 | 合理用途 | 尚需解决 |
|---|---|---|---|
| CCRE，PRJEB39943 | 3,434 个样本；E. coli 530、K. pneumoniae 2,904 | 经重叠核查后的外部多中心压力测试候选 | 旧数据重叠、AST逐株连接、按耐药状态招募的选择偏倚 |
| CCRE，PRJEB51224 | 87 个样本；E. coli 17、K. pneumoniae 67，另3株近缘物种 | 与上项目联合核查，不能直接把两项数量相加当独立队列 | 跨项目重复及物种范围、AST连接 |
| EuSCAPE，PRJEB10018 | 2,691 个样本、2,699 runs；E. coli 370、K. pneumoniae 2,253，另68株近缘物种 | 历史外部敏感性/重叠核查候选 | 首次公开2016–2019，不能按新发表论文年份宣称前瞻验证 |
| NCBI AST / BioSample | 本次确认官方入口和字段含义，未拉全量表型 | 补充来源与身份映射 | 与BV-BRC共享上游；AST方法和数值仍需QC |
| 新近单中心 E. coli ICU 研究 | 论文报告36株；正文未直接列出PRJ编号，本轮未读取附表逐株标签 | 小规模补充候选 | accession可连接性、采样代表性与小样本；未批准为确认集 |

CCRE 原研究为2019年多中心采样，采用碳青霉烯 R/I 与 S 对照招募，并报告19种药物的 AST。研究连接 PRJEB39943、PRJEB51224 及历史 EuSCAPE；论文分析的 E. coli 数量与本次 portal 物种计数不是同一计数口径，须逐样本对账。由其招募方案判断，它更适合先作外部压力测试，不能直接估计连续临床人群的阳性预测值或报警率。[CCRE 原研究](https://pmc.ncbi.nlm.nih.gov/articles/PMC13259978/)

NCBI 明确 AST 为 BioSample 提交者提供的实验结果，与 AMRFinderPlus 推断不同；除基础检查外，NCBI 不全面审核提交的方法和值，MIC 与纸片扩散需区分。[NCBI AST Browser](https://www.ncbi.nlm.nih.gov/pathogens/ast/)

新近小队列论文可确认研究对象和数据可用性声明，但本轮尚未核实其序列—表型逐株连接，故不报“可用36株独立确认样本”。[2026 ICU E. coli 原研究](https://www.frontiersin.org/journals/microbiology/articles/10.3389/fmicb.2026.1931489/full)

## 3. 下一次接入的实际顺序

1. **先补身份映射**：从可用 BV-BRC 元数据导出/原始组装登记恢复 `genome_id ↔ BioSample ↔ Assembly ↔ SRA/ENA run ↔ study`。对这22,866个已接触genome逐个记录映射状态和来源；未能排除旧样本的记录暂不进入确认集。
2. **身份及序列双重核查**：BioSample别名、GCA/GCF配对、run与同患者重复分别处理；序列内容摘要用于精确重复，MLST和全基因组相似性用于关系披露。相同ST不必等于相同样本；不能把一个任意同源阈值包装成完全独立。按目标用途预先选择连续队列或明确的外部分布转移队列。
3. **一次性固定入组条件**：物种、药物、采样窗口、医院、每患者取样规则、实验AST来源、I/冲突处理、calling/QC、日期缺失处置全部在连接模型预测与标签前写定。主药优先 E. coli/pip-tazo，ertapenem 作为次要分析；不可因新队列结果好坏换主药。
4. **固定实际模型工件**：记录训练人群、模型/求解器、seeds、feature契约、路由阈值和bundle摘要。当前 early_warning bundle 不能自动冒充适用于所有外部人群的模型；legacy嵌入缺revision/layer来源契约，接新嵌入前必须以可追溯流程固定缓存及模型，不能伪造历史元数据。训练仅使用既有开发数据。
5. **样本量和评价方案先定**：以配对ΔAUROC的目标精度/最小有意义效应及克隆相关性进行情景仿真，报告对患病率、臂间相关和R/S不均衡的敏感性；不能拿现有2个R的bootstrap区间当可靠功效参数。数值目标未签定前，不宣称确认性检验已经开始。
6. **预测冻结后一次性揭盲**：保留全体输入、各臂分数、拒判和coverage；主比较在共同可评估人群上配对，同时单列各臂覆盖率，不能静默删除失败样本。grouped bootstrap B=10,000，训练种子42/43/44，组单位依据预定患者/克隆依赖结构。主次终点及多重比较规则、非劣效界限（若要检验）必须先定。
7. **不因阴性结果回流调参**：修改方法后原确认队列成为开发数据；后续需要新的确认队列。克隆共享、基础模型预训练暴露与监督任务泄漏分别报告。

## 4. 现在能做与不能宣称的事项

- 已有可下载的公开序列元数据和明确研究编号，不需要先买GPU或重训pLM。
- 尚缺完整旧样本身份映射、序列重叠检查、逐株AST连接、目标模型新输入契约，以及基于目标精度的样本量设计；候选均标 `UNRESOLVED`。
- BV-BRC 403 是外部接口访问问题；不绕过访问限制、不把失败记成“零重叠”。恢复接口或获得原始映射导出后，可按上述顺序继续。
- 若没有合格独立数据，论文保留探索性定位；本次来源调查不升级A4.1的证据等级。

## 5. 留证与复现

`fetch_metadata.py` 只选择 accession、scientific_name、sample_alias、first_public 字段；字段变化、空响应或过大响应均记录失败，拒覆盖既有TSV。`first_public` 是数据库公开时间，不能代替采样时间。原始元数据附 SHA256，获取脚本纳入本轮本地证据归档。

本次检索见到论文总体统计，未建立逐株表型评价表；这不等于对候选数据所有信息都完全盲态。正式独立验证仍须明确数据接触历史和结果隔离流程。
