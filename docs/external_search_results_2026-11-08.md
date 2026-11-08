# 外部数据搜索与实际压力测试（2026-11-08）

> **最新2026-11-09补充**：完整22,866编号最后成功版本的17,423,892对筛查完成；严格9株（6R/3S）route差0、CI[−0.225000,0.285714]，独立验证仍未通过。见[现行结果](external_completion_results_2026-11-09.md)。以下后续段与正文均为前轮历史口径。

> 前轮进展：4070上13,502个历史组装全部通过原SHA，额外53株按历史SHA补齐，覆盖140株无accession样本的序列。Liverpool完整762株下载、同版本调用和相对13,555旧序列筛查均已完成；同版本固定模型在588株可评分R/S上route Δ+0.097511，CI[0.043054,0.154096]，但排除742近缘候选后仅12株可评估，优势区间跨0。详情见[序列恢复与复核](external_sequence_recovery_results_2026-11-08.md)。下文保留前轮作者注释压力测试的历史状态与阴性数值；其未完成下载/历史序列等表述不是当前状态。新结果也不是独立验证通过。

**已找到主药逐株公开标签，并完成一次外部公开注释压力测试；结果不支持当前模型具有外部泛化优势。正式独立验证仍未完成。** 这更新了上一轮“CCRE缺主药标签”的可行性判断，但不将所有外部数据都称为独立数据。

## 数据搜索结果

检索覆盖论文/出版商附表、Liverpool DataCat、作者代码仓库、ENA、BV-BRC及EMBL-EBI AMR入口。以下计数来自下载文件和逐样本核对，不把网页搜索结果数当作可评估样本数。

| 来源 | 实际取得 | 独立性/接入状态 | 本轮用途 |
|---|---|---|---|
| [Liverpool DataCat 3008](https://datacat.liverpool.ac.uk/3008/)；DOI 10.17638/datacat.liverpool.ac.uk/3008 | 762份AMRFinder注释；736行表型，其中disk_TZP R191/S443/I31/NA71；26株无表型行。634株R/S | PRJNA1297298共762个BioSample；761别名精确匹配，K28/k28唯一大小写规范化；对已映射历史编号0命中。未完成序列/患者独立性核查 | 本轮唯一预定主药压力测试 |
| [Oxford作者仓库](https://github.com/samlipworth/ecoli_mic_arg) | 2,897个UUID；2,872条有效pip/tazo上下界，反向区间0 | PRJNA604975和PRJNA1007570登记无旧编号命中；UUID直接连接314，未连接2,576，歧义7。区间为变换后的值，不直接当MIC浓度/SIR | 备用接入，未计算预测效果 |
| [日本全国监测研究及Dataset 6](https://www.nature.com/articles/s41467-023-43516-4) | 5,143条非空isolate ID行，其中Ec 3,159；Ec中2,535条PIPC/TAZ非缺失 | PRJDB10842登记5,144样本/5,387runs；3,230样本/3,327runs命中旧数据。附表isolate ID尚未逐株连接，不能直接相减得到可用AST数 | 不将整队列作为独立集 |
| CCRE/EUScape | 保留上一轮548株连接结果 | CCRE附表无主药逐株AST；EuSCAPE 1,545个Kp历史重叠 | 不替代本轮主终点 |

Liverpool由作者按耐药表型富集，不是常规临床随机抽样。来源声明无患者数据，不等于已证明“一人一株”；不能据此估计临床患病率/PPV。README记载AMRFinderPlus 3.11.14、DB 2023-07-13.2，训练数据使用4.2.7、DB 2026-08-07.1；本轮没有掩盖该差异。disk_TZP使用作者EUCAST纸片法SIR，未提供逐株zone及明确折点版本，本轮不创造MIC或重新解释I。

下载快照位于`results/external_search_20261108/raw/`；SHA清单在`candidate_catalog/raw_sha256.json`。Liverpool组装包约1.2GB，M3实际仅约20–24KB/s，下载约19MiB后暂停并保留`.part`，没有完整ZIP/CRC验收。ENA项目assembly查询返回0记录；没有声称找到了更快镜像。4070 SSH本轮超时，没有启动GPU任务。

## 实际运行：冻结规则，保留阴性结果

执行限定见[预测前协议](external_annotation_pilot_protocol_2026-11-08.md)。协议写在外部预测/性能计算之前，但已经查看标签计数，不能称未揭盲预注册。选择Liverpool基于数据可接入性，没有依据效果挑数据。

1. M3用固定ESMC-600M快照`fcc9d36f5fff97d9bb69a36e3252de61cc78c968`重算已有354条命名bla参考序列。记录真实权重/实现/FASTA SHA、MPS/bfloat16/batch16及池化语义；全部有限值。重建缓存与旧缓存最大元素差0.00557888，不能称数值相等。没有将未知的历史来源事后“补成已验证”。
2. 重池化旧22,601个genome（18,015含bla、4,586无bla），新建契约缓存。原标签/early_warning split经SHA校验；只用原训练集新拟合logreg/lbfgs，seeds42/43/44及原OOF路由。隔离bundle保存，不覆盖历史模型。不根据外部结果调参。主药训练758株、R48；3 seeds均t=0，zs否决，OOF embedding−presence约−0.215962。
3. 作者注释转换后4,496条bla/point记录，与原文件逐株符号/行数核对；不使用`genome_name`里的ESBL+/CARB+标签。754株完整取得命名参考表征，8株缺任一等位名则整个embedding缺失，不做部分均值；另外3株无合格调用。保留762个输入账，不静默删样本。
4. 原RouterBundle真实预测，记录summary和每seed trace。每seed的759个可路由调用记录中733进入embedding、26进入presence；其中8个缺embedding最终拒判。没有外部zs路线，未补造zs数据。
5. 在共同可用R/S子集计算效果，按genome_id配对bootstrap B=10,000、seed42。两项比较都报告。未按患者/克隆分组，区间仅为样本级描述。

覆盖数：

| 臂 | 全762输入中可评分 | 634个R/S中可评分 |
|---|---:|---:|
| presence | 759 | 631 |
| embedding | 751 | 625 |
| route | 751 | 625 |

最终共同评估625株，R185/S440。9个有标签拒判包括6R/3S；另2个拒判无R/S标签。缺失必须和性能一起披露。

| 比较 | AUROC，3-seed mean±std | 同子集presence | ΔAUROC | 配对95% CI |
|---|---:|---:|---:|---:|
| route vs presence（主比较） | 0.477217 ± 0.000000 | 0.510602 ± 0.000000 | −0.033385 | [−0.097472, 0.029665] |
| embedding vs presence（补充） | 0.497494 ± 0.000000 | 0.510602 ± 0.000000 | −0.013108 | [−0.079704, 0.052845] |

三seed结果相同是本次固定数据/lbfgs拟合的实测，不代表抽样不确定性为零；两项bootstrap均10,000个有效重复。差值区间跨0，既不是优势证据，也不是等效/非劣效证明。所有点估计接近随机排序水平。

## 核查与现有结论的影响

逐株SIR与原表一致；4,496条转换记录、全部762输入、trace均值与summary、无外部zs路线、独立rank公式重算AUROC均核查通过。ruff全目录通过；本次相关测试与CI卫生检查在`.venv-ci`、`.venv`各9项通过，没有宣称重跑全仓库全套实验。

固定旧模型、仅替换新重算输入的诊断：旧主药test295株（只有1R），3 seeds最大概率变化4.56×10⁻⁵、0.5阈值翻转0，AUROC均保持0.673469。这里只支持“该历史格的数值扰动较小”；不足以证明所有模型/外部数据等价，也不能拿1R的AUROC作为强确认。

- **需要收窄的主张（高重要性）**：不能写“A4.1已在外部队列验证有效/可部署”；本轮外部压力测试未显示预测优势，且绝对排序表现较差。历史family救援结果不能外推为通用外部效果。
- **历史数值未被此轮覆盖或推翻**：原family/time等内部实验仍是原切分上的描述；新隔离拟合和外部数据回答不同问题。阴性外部结果需要并列呈现。
- **不能归因过度**：调用版本/数据库、群体富集、来源与表型标准差异、参考等位名表征及未完成的序列去重均可能影响结果。本轮不能确定哪一个因素导致失败，不能以版本差异为借口删除阴性结果，也不支持“pLM理论必然无效”。

## 下一步的具体条件

目前不缺“有没有公开主药数据”，不需要先购买/追加GPU。正式独立验证还缺以下验收：

1. 完整取得Liverpool组装并验CRC/来源，用训练相同AMRFinder版本与DB重calling；将调用版本敏感性作为预先固定的比较，保留本轮结果。
2. 获得历史全基因组/可追溯sketch，处理尚未映射的140株，做样本重复与全基因组相似性筛查。当前M3可见项目内未找到历史组装/sketch，不能靠编号0命中替代。若原序列已清理，需按已有accession重新取得或恢复原备份。
3. 患者/克隆关系可得时按预先规则去重/分组；不可得则明确限制。冻结同版本完整流水线、拒判和统计规则后再跑，结果不论正负都保留。
4. 本轮Liverpool预测已经揭示，后续同队列重calling只能算预定敏感性/复核，不能重新包装成完全未使用的确认集。若要修方法并声称改进得到独立确认，需另冻结尚未模型评估的数据（Oxford仍需2,576未映射及7歧义身份、MIC定义处理）；不能在Liverpool反复调到好看。

## 重现与产物

代码：`experiments/external_annotation_pilot.py`（prepare→fit→evaluate；historical诊断）、`experiments/external_candidate_catalog.py`。prepare/evaluate拒绝覆盖既有结果；重现需复制输入到新root，不删原结果。训练与预测前校验`pre_fit_freeze.json`及`model_freeze.json`。

核心产物均在`results/external_search_20261108/`：

- `pilot/{pre_fit_freeze,model_freeze,evaluation,historical_sensitivity,reconciliation}.json`；`pilot/{manifest,inventory,outcomes,predictions,trace,embedding_coverage}.csv`；两项比较的逐株CSV。
- `pilot/bundle/`含实际参数、3-seed模型和成员SHA；`pilot/{base_contract,external_contract}.npz`为真实新契约缓存。
- `compute/embedding_rebuild_{inputs,report}.json`及实际M3重算脚本；`candidate_catalog/{summary,raw_sha256}.json`和Oxford逐UUID映射。

原模型、切分、缓存和用户已有14项manifest改动未覆盖。全部计算为研究评估，不是临床部署验收。commit：pending (base `7c7a8ef`)；机器：m3max嵌入重建，m4air搜索/连接/隔离拟合/评估。
