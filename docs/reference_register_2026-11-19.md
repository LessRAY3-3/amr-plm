# 参考文献与引用边界登记（2026-11-19）

本表供中英文报告共用。本轮核对书目身份和引用用途，没有重新认证历史实验、模型性能、许可快照或生物学机制。以下均为2026-11-19访问到的出版社、论文全文、作者官方仓库或官方公告；可变网页的当前内容不能证明项目执行时的版本。

## 已辨明的书目

| 编号 | 书目信息与来源 | 本项目引用用途和边界 |
|---|---|---|
| R01 | EvolutionaryScale. **ESM Cambrian: Revealing the mysteries of proteins with unsupervised learning**. 官方公告，2024-12-04。[原文](https://www.evolutionaryscale.ai/blog/esm-cambrian) | ESMC名称及首次公告；网页可能更新，当前许可/模型列表不倒推为2024年的状态。2026整合版本另见R11。 |
| R02 | Lin Z, et al. **Evolutionary-scale prediction of atomic-level protein structure with a language model**. *Science*. 2023;379(6637):1123–1130. [DOI:10.1126/science.ade2574](https://doi.org/10.1126/science.ade2574)。元数据由[作者官方仓库](https://github.com/facebookresearch/esm#citation)核对，出版社直访403。 | ESM-2与原版ESMFold；不能代替ESMFold2的引用或本项目权重身份。 |
| R03 | Hayes T, et al. **Simulating 500 million years of evolution with a language model**. *Science*. 2025. [DOI:10.1126/science.ads0018](https://doi.org/10.1126/science.ads0018)。由[作者官方引用区](https://github.com/Biohub/esm#citations)核对。 | 历史ESM3方法来源；引用不是本项目已验证设计、功能或机制的证据。 |
| R04 | Li M, et al. **ProSST: Protein Language Modeling with Quantized Structure and Disentangled Attention**. *Advances in Neural Information Processing Systems*. 2024;37. [正式论文页](https://proceedings.neurips.cc/paper_files/paper/2024/hash/3ed57b293db0aab7cc30c44f45262348-Abstract-Conference.html)，DOI:10.52202/079017-1126。 | 方法来源；本项目执行版本与历史头权重勘误须另引本地记录。 |
| R05 | Passaro S, et al. **Boltz-2: Towards Accurate and Efficient Binding Affinity Prediction**. *bioRxiv*. 2025. [DOI:10.1101/2025.06.14.659707](https://doi.org/10.1101/2025.06.14.659707)。由[作者官方引用区](https://github.com/jwohlwend/boltz#cite)核对。 | 按官方仓库所列预印本引用，不宣称已核实后续正式发表状态；历史结构结果只保留描述层级。 |
| R06 | Notin P, et al. **ProteinGym: Large-Scale Benchmarks for Protein Fitness Prediction and Design**. *Advances in Neural Information Processing Systems*. 2023;36. [正式论文页](https://proceedings.neurips.cc/paper_files/paper/2023/hash/cac723e5ff29f65e3fcbb0739ae91bee-Abstract-Datasets_and_Benchmarks.html)，DOI:10.52202/075280-2810。 | 基准资源来源；论文版本、项目使用的数据版本及动态榜单是不同身份，不由论文替代实际快照。 |
| R07 | Feldgarden M, et al. **AMRFinderPlus and the Reference Gene Catalog facilitate examination of the genomic links among antimicrobial resistance, stress response, and virulence**. *Scientific Reports*. 2021;11:12728. [论文全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC8208984/)，DOI:10.1038/s41598-021-91456-0。 | 软件与目录来源；不证明本项目执行时数据库版本、规则工具优劣或临床有效性。 |
| R08 | Olson RD, et al. **Introducing the Bacterial and Viral Bioinformatics Resource Center (BV-BRC): a resource combining PATRIC, IRD and ViPR**. *Nucleic Acids Research*. 2023;51(D1):D678–D689. [出版社原文](https://academic.oup.com/nar/article/51/D1/D678/6814465)，DOI:10.1093/nar/gkac1003。 | 资源来源；按卷期年2023引用（在线发表2022-11-09），不替代项目数据下载日与来源审计。 |
| R09 | Hobson CA, et al. **Klebsiella pneumoniae Carbapenemase Variants Resistant to Ceftazidime-Avibactam: an Evolutionary Overview**. *Antimicrobial Agents and Chemotherapy*. 2022;66(9):e00447-22. [论文全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC9487638/)，DOI:10.1128/aac.00447-22。 | 历史面板的文献来源身份；不是独立外部验证，也不补齐未获取的补充表。 |
| R10 | Alsenani TA, et al. **Structural Characterization of the D179N and D179Y Variants of KPC-2 β-Lactamase: Ω-Loop Destabilization as a Mechanism of Resistance to Ceftazidime-Avibactam**. *Antimicrobial Agents and Chemotherapy*. 2022;66(4):e0241421. [PubMed书目](https://pubmed.ncbi.nlm.nih.gov/35341315/)，DOI:10.1128/aac.02414-21。 | 仅确认旧占位引用的书目身份；本轮没有重新评估机制证据。PMC全文跳转未成功，核实等级为书目记录。 |
| R11 | Candido S, et al. **Language Modeling Materializes a World Model of Protein Biology**. 2026. [作者官方引用区](https://github.com/Biohub/esm#citations)列为预印本，并指向[该记录](https://www.biorxiv.org/content/10.64898/2026.06.03.729735)。 | 当前官方ESMC/SAE/ESMFold2引用；本轮只核对官方推荐书目，未审读该预印本或确认项目运行revision与它一一对应。不得与R02混用。 |

## 旧占位与未完成项的处置

| 项目 | 处置 |
|---|---|
| CLSI/EUCAST | **不作为已执行的折点标准引用。** [数据卡](../data/README.md)与[方法记录](methodology.md)均记载reported SIR、`mic_policy=disabled`；占位折点表未参与最终标签，没有签核版本。不能补最新版本冒充历史方法，也不能据此推断原始实验室用了什么标准。 |
| Han 2024 | 在本地`docs/**/*.md`及数据卡中仅找到英文参考文献占位，没有题名/DOI/具体支持句。暂不列入正式书目；保留本行防止漏项。最终正文若仍需此来源，须辨明；否则连同无证据的归属删除。 |
| ESMFold / ESMFold2 | R02只覆盖原版；R11是当前官方推荐引用。论文与模型名称已分开，执行时软件/权重revision仍应以封存provenance为准。 |
| `literature_audit.md`中的其他来源 | 原[历史核查表](literature_audit.md)完整保留。本表未穷尽其Taracila、Karaiskos、Dabos、Judge、PLM-SAE及网站/模型卡引用，也未重新签核旧事实。最终采用对应历史段落时仍须逐句核对来源；不采用的扩展讨论不进入精简主文。 |
| 正文引用与排版 | 当前完成共享来源登记及两报告入口，尚非全稿逐句引文核查、完整BibTeX作者表或目标期刊格式。正式投稿前要对最终保留正文完成一一对应，不能以本表覆盖整篇历史档案。 |
| 作者信息 | 通讯作者、ORCID、单位、贡献与声明需要作者确认，不能从本机用户名或GitHub账号推定。 |

本表没有新增实验要求。仍按[主线范围](minimum_closeout_scope_2026-11-18.md)与[候补决定](mainline_review_and_deferred_decisions_2026-11-19.md)收尾；文件范围见[交付清单说明](delivery_inventory_2026-11-19.md)。
