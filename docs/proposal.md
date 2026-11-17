# AMR-pLM 历史立项方案与现行方案入口

2026-11-18范围说明：下方完整保存原v4立项方案及其已有附注，作为设计与偏差的历史记录。
原立项标题中的“临床预警系统”是当时的目标，不代表当前已验证的交付能力；
原资源估计、派工、候选或决策门也不自动构成本轮新增任务。

现行研究定位为条件化的蛋白语言模型基准及证据边界分析。
完整接续范围、五个RQ、24项U/L和最终闭合条件见
[现行执行方案](next_execution_plan_2026-11-15.md)；
已验收FT03折的比较分母与限制见[汇总说明](ft03_evidence_overview_2026-11-18.md)。
原计划与实际执行的差异继续显式记录，后补分析不能恢复事前注册身份。
独立外部验证及临床效用尚未建立，历史目标不替代这些证据。

以下原文逐字保留，没有回写原数字、预算、设计或历史附注；此处归档不表示全部旧工作已完成。

<details>
<summary>展开历史立项方案全文（含原有附注；不是当前执行指令）</summary>

# AMR-pLM：面向临床的 β-内酰胺酶耐药变异预警系统

> **2026-11-09 单组CI勘误（优先于下文历史计数）**：grouped-time六个单组测试行的CI不可估计；logreg/rf/xgb正/负/不确定/不可估计为1/3/7/2、1/2/8/2、1/0/10/2。其余33格有8格区间判定变化，旧“11格翻转”不再作为现行统计。点估计未改，日期纠错另行报告。[勘误与工件](single_group_ci_erratum_2026-11-09.md)。

## 项目方案 v4（2026-10-15）

> **v4（2026-10-15）：融合双审计修正，v3 主干不变。**
> v4 修订依据：双审计（Claude 审计 / GPT 审计）结论与 `audit_v3` 对账留痕；五 RQ、故事核、模型阵容、并行调度与风险文化全部保留，修订集中于**双研究结构、标签来源纪律、切分矩阵、时间边界与决策门**。
> v3 沿革（2026-10-09）：基于 kimik3 初稿 + 两轮文献/可行性联网核查（核查记录摘要见附录）。
> 执行模式：全部工作等三机互联就绪后开工；阶段按依赖序推进，不设日历工期；过不去决策门就砍分支，绝不顺延总范围。

---

## 0. 硬件总账与分工

| 机器 | 配置 | 角色 |
|---|---|---|
| M4 Air（本机） | — | **控制中枢**：SSH 编排三机、写作、notebook、文档、演示 |
| M3 Max MBP | 64G 统一内存，CPU 强 | **吃下所有 4070 吃不下的任务**：ESMC-6B 量化推理、fullFT-600M、LoRA-6B（stretch）、Boltz-2 复合物、ESM3 生成设计、SAE 训练、MMseqs2 大规模聚类、数据工程与版本化、嵌入分片、渲染 |
| rtx4070 | i7-12800HX / RTX 4070 Laptop 8G / 32G 内存 | **串行 GPU 队列**：LoRA-600M、fullFT-300M、嵌入提取、ProteinGym 零样本校准、KPC 案例评测——单卡串行排队，不并行多任务 |

**4070 显存预算表**（立项前已核算）：

| 任务 | 显存占用估计 | 可行性 |
|---|---|---|
| ESMC-600M 嵌入提取（fp16，batch 16–32，~300 aa） | 2–3 G | 充裕 |
| ESMC-600M LoRA 微调（bf16 + 梯度检查点） | 5–7 G | 可行，batch 4–8 + 梯度累积 |
| ESMC-300M 全量微调（混合精度） | 5–8 G | 可行但贴顶，小 batch + 梯度检查点 |
| SAE 训练（嵌入维度 1152） | <1 G | 充裕（v3 改由 m3max 承担，4070 留作备位） |
| ESMFold2 单条 β-内酰胺酶（~290 aa） | 3–5 G | 可行 |
| ESMC-6B 任何微调；ESM3-1.4B 推理（~8G） | >20 G / 贴顶 | **不可行** → 放 m3max（6B 量化、ESM3 走 MPS） |

**系统建议**：4070 装 Ubuntu 24.04（双系统或 WSL2+CUDA）。MMseqs2、PyMOL、大部分生信工具链 Linux 原生，避免 Windows 路径/依赖摩擦；RDKit 与 ESM 生态两侧都能跑，但 Linux 侧更稳。
**兜底**：4070 若彻底装不上，全量任务转 m3max（嵌入/微调/结构 MPS 全可行，只是慢）——64G 统一内存是本项目最大的底气。

## 1. 定位

不做一个"嵌入 + 分类器"的平庸应用，而是做一个回答五个真问题的系统研究：**在杜绝同源泄漏的前提下，当代蛋白语言模型能否对"还没见过的新耐药变异"提前预警，其决策依据是否符合已知耐药机制，以及距离临床可用还差多远。**

**v4 双研究结构**（全项目组织方式）：整株药敏是基因组整体表型，join 到单个等位基因即构成归因谬误——双审计实证：按 v3 的展开方案约 **91.9% 样本存在基因组级泄漏、108,227 行存在标签错归因**（Claude 审计 / GPT 审计；对账留痕见 `data/processed/audit_v3/`）。v4 起项目拆为两条相互独立的研究线：

| 研究 | 样本单元 | 监督真值来源 | 覆盖 RQ / 阶段 |
|---|---|---|---|
| **研究 A · 菌株级耐药预测** | genome × drug | BV-BRC `confirmed_laboratory` 药敏；AMRFinder 检出作为联合特征 | RQ1、RQ5；阶段 3–4、6 |
| **研究 B · 变异功能级预警** | 等位 / 单变异 | 仅 DMS / 酶学 / 定向进化 / 临床面板（文献 MIC） | RQ2–RQ4；阶段 5、7–9 |

2026 年 10 月的领域坐标（均已联网核实，见附录）：

- 主干模型已换代：ESMC（ESM Cambrian）由 EvolutionaryScale 于 **2024-12 首发**；团队 2025-11 并入 Biohub 后，**2026-05-27** 发布 world-model 整合包（ESMC + ESMFold2 + ESM Atlas：68 亿蛋白 / 11 亿结构）。规格**仅 300M / 600M / 6B** 三档，新权重为 MIT 许可。本项目以 ESMC-600M 为表征/微调/结构主干，ESM-2 650M 为对照。
- 零样本现实（v3 关键修正）：官方榜单实测 **ESM-C-300M = 0.406、ESM-C-600M = 0.405，低于 ESM2-650M 的 0.414**——ESMC 零样本平庸是已证实事实。因此零样本**不得只靠 ESMC ΔLLR**，改为多打分器面板（见 §4）。对标五条线：**0.414**（ESM2-650M 单模型旧线）/ **0.455**（GEMME，MSA 单模型）/ **0.507**（ProSST-2048，序列+结构 token 单模型王）/ **0.518**（VenusREM，检索增强）/ **0.551**（VenusRAR，6 模型 + LLM agent 集成框架）——报告位置时注明框架与检索属性。
- 可解释性前沿：PLM-SAE 数字需修正——零样本版 217 个 DMS 集中 114 个有提升但**整体仅 +0.005**；**+0.138 是监督 steering（96 集）**，且基于 ESM-3。**耐药场景还没人做过 SAE 拆解**——本模块价值在机制解释而非刷分，期望按 +0.005 量级管理。
- 领域共识（2026 年综述）：AMR 机器学习的瓶颈是数据质量、表征与对新临床分离株的泛化——与本项目的同源/时间双切分设计完全对口。
- **诚实基准人设**：随机切分虚高、阴性结果如实报告，是本项目在领域里的差异化立场；"零样本在临床耐药预警的边界"本身即为可发表结论。

## 2. 五个研究问题（RQ）

| # | 问题 | 对应争议 | 研究线（v4） |
|---|---|---|---|
| RQ1 | 严格同源分层下，pLM 嵌入 vs k-mer / 规则工具的真实差距？ | AMR 文献普遍随机切分、分数虚高 | 研究 A |
| RQ2 | 零样本打分（多面板）能否预警训练时不存在的变异？ | ProteinGym 式评测向临床耐药场景迁移 | 研究 B |
| RQ3 | 冻结嵌入 / LoRA / 全量微调，小数据下谁值得？ | 工程实践争议，无系统答案；微调经济学五档曲线 | 研究 B |
| RQ4 | 模型（及 SAE 拆出的单特征）关注的位点是否落在已知耐药决定簇？ | 可解释性 × 机制知识（独家优势） | 研究 B |
| RQ5 | 能否同时预测"耐药 + 附带敏感性"这对 trade-off？ | KPC × CAZ-AVI 临床真实场景 | 研究 A（多任务头）+ 研究 B（案例） |

**故事核（贯穿全项目的临床案例）**：KPC 变异导致的头孢他啶-阿维巴坦（CAZ-AVI）耐药。截至 2025 年 3 月 NCBI 已收录 131 个抑制剂耐药型 KPC 变异，且仍在增长；Ω-loop 的 **D179Y** 突变削弱阿维巴坦抑制、改变头孢他啶水解特性，同时反常地恢复美罗培南敏感性（机制表述用文献精确版：D179Y 整体催化效率下降，初稿"增强水解"是简化——Taracila 2022 NMR、Alsenani 2022；"131"出自 Karaiskos 2025 转引 NCBI refgene 动态目录）。能同时预测"对 A 耐药、对 B 复敏"的模型才具有临床意义——这是规则工具（只认已收录变异）做不到、纯计算背景的人也讲不透的部分。**执行红线（v4 收窄边界）**：D179Y 等 Ω-loop 变异剔除出**研究 B 的监督训练集（等位级，含阶段 6 微调）**；零样本打分器面板与 SAE 无等位级监督，不受此限；阶段 7 案例重打分**只用零样本打分器 + 文献对照**，微调模型不参与 Ω-loop 变异打分；阶段 9 生成设计不受限（生成非训练）。

## 3. 数据资产清单

| 数据源 | 内容 | 用途 | 获取方式 |
|---|---|---|---|
| CARD + RGI | 耐药基因本体、参考序列、现有规则工具 | 基线对照 + 参考序列库 | card.mcmaster.ca 下载 + RGI CLI |
| NCBI AMRFinderPlus / Pathogen Detection | 参考基因目录 + 点突变库（2026-08 版 1515 条，**仅染色体靶点** ftsI、ompK35/36 等，不含 bla 酶点突变） | 研究 A 联合特征、规则基线、染色体证据 | NCBI FTP / amrfinder 更新包 / BigQuery |
| ResFinder / PointFinder | 染色体突变目录（同样不含 bla） | 染色体证据交叉校验 | 官方下载 |
| BV-BRC（PATRIC） | 基因组级 AMR 表型（MIC + S/I/R），大肠杆菌/肺炎克雷伯菌等 | **研究 A 主监督数据集**（样本 = genome × drug，`confirmed_laboratory` only） | BV-BRC API / FTP 批量拉取（p3 CLI） |
| BLDB（bldb.eu） | β-内酰胺酶专门库：TEM/SHV/CTX-M/KPC 的 curated 突变-表型、Ambler 编号；**无批量导出/API** | 机制验证金标准（研究 B） | **脚本化抓取三家族页面**（HTML 解析 + 缓存）；失败降级手工整理 ~50 个关键临床变异 |
| ProteinGym | TEM-1 DMS（Firnberg 2014 多药浓度梯度、Stiffler 2015；Judge 2024 双突变；2025 饱和图谱） | 零样本校准主面板（研究 B） | proteingym.org / HuggingFace |
| DMS 扩面 | **无 KPC-2 CZA 全基因 DMS**；可得 KPC-2 定向进化集（Nat Ecol Evol 2025，doi:10.1038/s41559-025-02804-6，CAZ 选择下 40 个有益替换 / 18 条轨迹，补充材料）、CTX-M-14 活性位点 DMS（Commun Biol 2023，~323 突变、3 种选择压力，脚本需邮件索取） | 零样本验证面板扩面（研究 B） | 文献补充材料 / 作者索取；**OXA-48 无 DMS，明确不覆盖** |
| 临床变异面板 | BLDB 收录 + NCBI refgene KPC 清单 + 文献 MIC 报道（D179Y 等） | 零样本半定量验证 + Phase 4 案例（研究 B） | 脚本整理 + 2024–2026 文献精读（领域优势环节） |

**标签来源三级分类（v4 核心纪律，对账：audit_v3 `data_audit.json`）**：

| 来源级别 | 含义 | 原始行数 | 基因组数 | 监督用途 |
|---|---|---|---|---|
| `confirmed_laboratory` | 实验室实测（evidence = Laboratory Method） | 356,908 | 21,149 | **唯一可用监督标签** |
| `unverified` | 无来源声明的 legacy 行 | 20,124 | 929 | 剔除 |
| `predicted` | 计算预测表型（`computational_method` 行） | 11,074 | 791 | 剔除（实证混入：5 个主表 β-内酰胺药各 791 行） |

监督标签只用 `confirmed_laboratory`；`predicted` / `unverified` 已在标签重判中剔除并在 audit_v3 留痕。sha256 只证明字节一致，不证明标签真实——**来源三级分类才是真实性口径**。据此重判 G1（对账：audit_v3 `g1_counts.csv`）：多数 β-内酰胺主表药为 `COUNT_PASS_PENDING_CLONE_QC`（计数过线、待克隆 QC 终判）；**`ceftazidime/avibactam` 严格 lab-only 口径 n<300（Ec 107 / Kp 260 基因组）→ 降为设计内案例研究药**，不进主表；旧的行数/非 lab-only 口径达标说法废止，任何场合不再引用。

**标签管线（v4 重定义）**：v3 的"基因组级 AST join 变异清单 → 变异级标签"升格线**废止**（归因谬误）。两条替代线：
- **研究 A 线**：BV-BRC 基因组级 AST（confirmed-only）→ genome × drug 标签（any-R 聚合规则入 methodology）；AMRFinder 变异长表（102,625 行 calling 表）按基因组聚合为**检出/未检出联合特征**，不作表型标签。
- **研究 B 线**：等位级真值只来自 DMS / 酶学 / 定向进化 / 临床面板四源；BLDB 三家族 + Ambler 编号映射是 join 底座。**前置（对账发现 D5）**：变异总表 bla 行目前只有等位名（如 blaKPC-28）、无氨基酸位点坐标——`08_ambler_map.py`（BLDB 比对 → Ambler 编号映射）为阶段 4 研究 B 侧硬前置，映射完成前变异级真值 join 不成立。

**数据工程规范**（沿用 QSAR 仓库标准）：

1. 去重与聚类：MMseqs2 linclust，40% 一致性建簇（切分用），95% 去近重复（训练用）；
2. Ambler 编号统一：以 BLDB 比对为准，所有变异映射到标准编号（`08_ambler_map.py`）；
3. 标签协调：MIC → S/I/R 按 CLSI/EUCAST 折点，记录折点版本与冲突处理规则；
4. 溯源：每行数据的来源、下载日期、版本写入数据卡；sha256 + 原始文件快照，复现脚本一键重建；sha256 对**规范化排序表**计算（固定键排序后入 hash）；
5. 嵌入缓存契约：npz（序列 id + 层均值池化 + sha256），换模型/换层即换文件名，下游全读缓存。

## 4. 模型阵容

| 层 | 方法 | 说明 |
|---|---|---|
| 传统基线 | 氨基酸 k-mer（3-mer）+ LogReg/RF | 生信经典做法，必须跑赢才有故事 |
| 规则基线 | CARD RGI、AMRFinderPlus | 临床现状，只在"已收录变异"上强 |
| 冻结嵌入 | ESMC-600M / ESM-2 650M 均值池化 + XGB/MLP | 主力工程方案 |
| 零样本（**多打分器面板**） | ESMC-600M ΔLLR、ESMC-6B 量化 ΔLLR、ESM-2 650M ΔLLR、**ProSST-2048**（结构 token 经 ESMFold2 生成）；GEMME 富余期可选 | ESMC 官方实测 0.405 < 0.414，不单点依赖；对标 0.414/0.455/0.507/0.518/0.551 五条线 |
| 微调（**五档经济学**） | frozen-600M+head / LoRA-600M（4070）/ fullFT-300M（4070）/ fullFT-600M（M3 Max 64G 统一内存）/ LoRA-6B（M3 Max，stretch 档） | 阶段 6 出收益-成本曲线 |
| 多任务 | 共享酶表示 + 每药一个序数回归头（MIC 分级） | 支撑 RQ5 的 trade-off 预测 |
| 可解释性 | ReLU SAE on esmc-600m 嵌入（1152 维，扩 32×、词典 ~40,960）+ integrated gradients 兜底 | Phase 8 核心；期望按 +0.005 量级管理 |
| 结构 | ESMFold2（WT 与关键变异、ProSST 结构 token）；**Boltz-2 复合物相对亲和力**（MIT 权重，m3max MPS 已实测 ~294 aa 端到端跑通） | Phase 5/7/8；Boltz-2 只取相对 Δ + ipTM，见 §6 阶段 7 |
| 生成设计 | ESM3-1.4B（`esm3-sm-open-v1`，Cambrian 非商用许可；7B/98B 仅 Forge API） | 新增复敏变异设计模块（阶段 9） |

ESMC 代码按 `github.com/Biohub/esm` 官方实现安装（不走 transformers 主线），smoke test 过才进下游。
**v4 归属注记**：冻结嵌入/多任务头主要服务研究 A（阶段 4/6）；零样本面板、SAE、结构、生成设计主要服务研究 B（阶段 5/7/8/9）；同一模型资产跨研究复用，但**评估单元与真值来源严格按 §1 双研究定义**，不得混报。

## 5. 评估设计

**切分矩阵 v4**（每个主实验按所属研究线跑对应全套）：

| 切分 | 分组键 | 服务研究 | 目的 |
|---|---|---|---|
| random 80/20 | 行级 seeded shuffle（仅诊断） | A/B 共用对照 | 对照诊断，暴露文献虚高 |
| **genome_clonal** | BV-BRC `mlst` 序列型；缺失 `mlst` 的基因组 fallback 为 mash 距离聚类 | **研究 A 主判切分** | 诚实泛化：新克隆/新序列型 |
| **protein_family** | MMseqs2 40% 一致性建簇；极限档 = 家族外推（TEM+SHV 训练 → CTX-M 测试） | **研究 B 主判切分** | 诚实泛化：新同源家族 |
| **time** | `collection_year` 回顾性边界（见下） | A/B 共用 | 模拟真实耐药监测预警 |

v3 的"MMseqs2 40% 簇切分"并入 protein_family 行；研究 A 不再以蛋白簇为分组键（基因组/克隆才是菌株级样本的独立单位），研究 B 不再以基因组为分组键（等位级样本的独立单位是蛋白家族）。

**时间切分重定（v4）**：实证 BV-BRC `collection_year` 最大值为 **2023**（audit_v3 对账），不存在 2024–2026 的未来测试窗，v3 的"≤2023 → 2024–2026"作废。v4 改为**回顾性边界模拟**，边界已签署为 **≤2017 | 2018–2023**（train ≤2017 / test 2018–2023：test 5,089 基因组 / 2,745 标签行，主药 test 行 143–516；依据 audit_v3 `year_distribution.csv` / `year_split_candidates.csv`）。候选 ≤2019 | 2020–2023 因 test 仅 812 行（4 药各 4 行）过薄，降为次级稳健性检查。测试窗规模如实报告。
**模型预训练截止声明表（v4 新增）**：每份主表随附各模型预训练数据截止声明（模型 / 训练语料时间截止 / 是否晚于时间边界）；**前瞻表述仅对"预训练截止早于时间边界"的模型作为主判据**，截止晚于边界或未知的模型，其 time 切分成绩只作回顾性对照报告，不作前瞻宣称。

**任务族（v4 归属）**：
- **研究 A**：菌株级 genome × drug 药敏预测（confirmed-only），AMRFinder 检出为联合特征；R/S 类别不平衡按分组口径报告。
- **研究 B**：主任务族 = bla 酶变异级功能真值（DMS / 酶学 / 定向进化 / 临床面板）；**染色体点突变**（NDARO/PointFinder 点突变目录 + BV-BRC 染色体表型，如 ftsI、ompK35/36；仅染色体靶点，不含 bla 突变）降为研究 A 侧辅助分析线，其旧 G1.5 门并入新的 G1.5 五数字证据。

**指标**：二分类 AUROC / AUPRC / 临床阈值下 MCC；MIC 与 DMS 用 Spearman（前置 WT 残基断言，见下）；预警排序用 top-k recall；临床变异面板 v4 起统一以 **AUROC / top-k** 报告（替代旧的半定量表述）；选择预测（拒判）用 risk-coverage 曲线；校准用 ECE。

**统计规矩（v4 修订，沿用 QSAR 底座）**：
- **分组 bootstrap**：paired bootstrap（B=10,000）的重采样单位 = genome / clone 分组，不再按行重采样；
- **双计数同报**：一切样本量与主指标同报 `n_rows` 与 `n_genomes`（克隆去重独立单位另列），不得以行数论证样本量；
- **多重比较**：位点/决定簇富集检验一律 BH-FDR 校正后报告 q 值；
- **Spearman 前置断言**：计算 DMS/MIC Spearman 前先断言打分序列与面板 WT 残基逐位一致，断言失败即 abort 不出数；
- **sha256 规范化**：所有入库/入 hash 的排序表先按固定键规范化排序再计算 sha256（字节级可复现）；
- 3-seed 均值 ± std；Δ 效应量 + 95% CI；frozen splits 复现校验失败即 abort；数据卡 + 溯源；LOG.md newest-first 带机器署名与 commit；ruff 100 + pytest slow + CI 第 1 天生效；决策门结论必落 LOG.md。

## 6. 执行计划（按依赖序，不设日历周数）

### 阶段 0 · 互联就绪验收（开工前置）
- 用户侧：4070 装 Ubuntu 24.04 + 驱动/CUDA 12.x + miniforge + `openssh-server`（主机名 `rtx4070`，网线静态 IP）；m3max 开远程登录 + 雷电网络（主机名 `m3max`）；本机 `~/.ssh/config` 配两个 Host 并 `ssh-copy-id`；GitHub 私有仓库 `amr-plm`。
- 验收判据：`ssh m3max hostname`、`ssh rtx4070 nvidia-smi` 免密；M3 `mps.is_available()`；rsync 1GB 校验和一致；三机 git clone 成功。

### 阶段 1 · 仓库骨架与文档（M4 Air）
- QSAR 同款：目录骨架（scripts/ data/ docs/ results/ figures/ experiments/）、`pyproject.toml`（ruff 100 + pytest slow）、`environment.yml` + `requirements.txt`、CI、`.gitignore`。
- `docs/proposal.md`（本 v4 定稿）、`docs/literature_audit.md`（两轮核查逐条含 URL）、`docs/methodology.md` 骨架、`experiments/LOG.md` 建立。
- **里程碑**：骨架 + 文档三件 + CI 第 1 天生效。

### 阶段 2 · 环境与权重（三机并行）→ G0'
- **rtx4070**：conda env `amr`（torch cu12x、peft、xgboost、mmseqs2、rgi、transformers）；`Biohub/esm` 官方代码 + `biohub/ESMC-600M`（MIT）+ ESMC-300M + ESMFold2；嵌入 smoke test。
- **m3max**：MPS + MLX 环境；ESMC-6B 量化通路；boltz-community（MPS 分支）+ Boltz-2 权重；ESM3-1.4B（`evolutionaryscale/esm` 包，非商用许可接受记录）；ProSST 权重与代码；mmseqs2；BV-BRC p3 CLI。
- **M4 Air**：轻量文档/notebook 环境。
- **里程碑**：三机 smoke test 全过（含一条 TEM-1 序列端到端打分）。
- **决策门 G0'**：MIT 权重许可确认（HF gated，接受许可即可下）；未过 → 回退 2024-12 非商用版（学术可用，衍生命名约束入文档）。

### 阶段 3 · 数据工程（主战场 M3 Max）→ G1 + G1.5（v3 口径，部分已被 3.6 接管）
- 脚本链：CARD 下载 → AMRFinderPlus 库更新 → BV-BRC AST 拉取（**confirmed_laboratory only，来源三级分类入数据卡**）→ assembly 下载 → AMRFinderPlus 调用 → **研究 A genome × drug 标签表** → MMseqs2 聚类（95% 去近重复 / 40% 建簇）→ BLDB 三家族抓取+缓存 → ProteinGym 整理 → KPC-2 定向进化集 + CTX-M-14 DMS 整理 → 临床变异面板 → frozen splits（random / genome_clonal / protein_family / time）→ 染色体证据线。
- **里程碑**：数据卡 v1 + 各药 confirmed-only 基因组级样本量统计表（n_rows + n_genomes 双列）。

### 阶段 3.6 · 数据修正六件（v4 新增，全部为已决定动作，逐件入 LOG）
| # | 修正件 | 内容 | 状态口径 |
|---|---|---|---|
| 1 | 测试修复 | 标签/切分/基线脚本（14/15/16）按 confirmed-only 与新切分矩阵修 fixture 测试 | 待执行 |
| 2 | 标签重判 | G1 按 confirmed-only + genome 计数重判；CZA-AVI（Ec 107 / Kp 260 基因组）n<300 → 设计内案例研究药 | 重判表已出（audit_v3），克隆 QC 待补 |
| 3 | mlst 补齐 | BV-BRC `mlst` 拉取入库；缺失基因组 fallback mash 距离聚类 → `genome_clonal` 分组表 | 待执行 |
| 4 | KPC 门控 | KPC 携带者 holdout 落地（audit_v3 已按"reserve all detected KPC carriers pending Ambler audit"执行预留） | 预留中，Ambler 映射后解封 |
| 5 | 文档恢复 | proposal v4 本体 + README/methodology/interview 与 v4 口径对齐（README v4 口径声明已先行落地） | proposal = 本文档；其余归各文件负责人 |
| 6 | Ambler 映射 | `08_ambler_map.py` 前置到阶段 4（研究 B 侧）；变异总表 bla 行现状只有等位名（对账发现 D5），映射后才有氨基酸级坐标 | 待执行 |
- **决策门 G1（v4 终判）**：confirmed-only ≥300 基因组 + R≥30 + S≥30 + **克隆 QC 通过**（四条件同时满足才进研究 A 主表）；未过 → 降案例研究。
- **决策门 G1.5（v4 重定义，五数字证据）**：逐药报告——①分药 R/S（confirmed 基因组数）；②克隆去重后的独立单位数；③top-3 ST 占比（克隆结构）；④相对最强规则基线的增量（ΔAUROC 或覆盖差）；⑤organism 核验（AST 物种 vs 变异表物种一致性，audit_v3 `organism_check` 口径）。五数字齐且②③显示非单克隆主导 → 辅助分析线进主文；否则只作补充材料。

### 阶段 4 · 诚实基准矩阵（研究 A）→ 主表 1 → G2
- 嵌入提取（4070 主力 + m3max 分片，按家族分片、落一片同步一片）→ 3-mer+LR/RF、RGI、AMRFinderPlus、冻结嵌入+XGB/MLP（AMRFinder 检出为联合特征消融）× 切分矩阵（random / **genome_clonal** / time）；AUROC/AUPRC/临床阈值 MCC + ECE；3-seed + **分组 bootstrap**；主表同时报 n_rows / n_genomes。
- **里程碑**：主表 1——random 与 genome_clonal 的分数落差（本项目的 "random vs clone" 时刻）。
- **决策门 G2（v4 改判据）**：绑定 **genome_clonal** 切分，判据改为**相对判据**——冻结嵌入 AUROC 相对最强非 pLM 基线（3-mer / 规则工具取强）的 **ΔAUROC 95% CI 下界 > 0**；未过 → 重心转向零样本 + DMS 路线（研究 B）。

### 阶段 5 · 零样本预警（多打分器面板，研究 B）→ 主表 2 → G3a / G3b
**可与阶段 4 并行**（不依赖研究 A 产物；4070 侧 ProteinGym 校准在 T1 窗口已预热）。
- **打分器面板**：ESMC-600M ΔLLR、ESMC-6B 量化 ΔLLR、ESM-2 650M ΔLLR、ProSST-2048（结构 token 经 ESMFold2 生成；TEM-1 全面板 ~5k 次单条结构预测，双机排队可承受，临床面板轻量）；GEMME 列为富余期可选。
- **验证面板**：ProteinGym TEM-1×2（对标 per-assay ESM2-650M 参考值）+ KPC-2 定向进化集 + CTX-M-14 子集 + 临床变异面板（AUROC / top-k 化）+ 研究 A 时间切分 top-k recall（回顾性边界，前瞻宣称受预训练截止声明表约束）；OXA-48 不覆盖。明确报告对五条线 0.414 / 0.455 / 0.507 / 0.518 / 0.551 的位置（注明框架/检索属性）。
- **决策门 G3a（TEM-1 assay 自对标）**：主判据 = 4 个 TEM-1 assay 的 per-assay Spearman 不低于 ESM2-650M 同题参考 **− δ（δ=0.02）**（执行时从 ProteinGym 榜单 CSV 取精确参考值）；全局均线 0.414/0.507 仅作位置报告。
- **决策门 G3b（KPC-2 有益集）**：主判据 = KPC-2 定向进化有益集上，面板最优打分器 **AUROC 显著高于 one-hot 编码基线与同源（家族内 WT-LR）基线**（分组 bootstrap CI 下界 > 0）。
- 未过处置：G3a/G3b 任一未过 → 写入预置的"零样本在临床耐药预警的边界"阴性结果章节，后续模块照常。
- **里程碑**：主表 2 + 零样本能力边界结论。

### 阶段 6 · 微调经济学（五档曲线，研究 B 等位级）→ 主表 3 → G4
- frozen-600M+head（基线）/ LoRA-600M（4070，bf16+梯度检查点+累积）/ fullFT-300M（4070）/ fullFT-600M（m3max 64G 统一内存，bf16+检查点，慢但可行）/ LoRA-6B（m3max，stretch 档）。protein_family 切分 + 嵌套 CV；训练集 = 研究 B 等位级 confirmed 功能真值（Ω-loop 红线生效）；多任务序数头（研究 A 侧 RQ5）同阶段出。
- **里程碑**：主表 3——微调收益 vs 成本五档曲线。
- **决策门 G4（v4 改标定）**：LoRA-600M 相对冻结的 ΔAUROC 判定改为 **10-seed 标定 + TOST 等价检验**（等价界 ±0.02）；判定为等价 → 记录为经济学结论，不再追加调参；判定为劣于 → 同样停（阴性入正文）。

### 阶段 7 · 临床案例：KPC × CAZ-AVI（叙事核心 + 独立证据线，研究 B）
- D179Y 等 Ω-loop 变异全程剔除出监督训练 → 测试模型能否预测"CAZ-AVI 耐药 + 美罗培南复敏"反向对；**案例重打分只用零样本打分器 + 文献对照**（微调模型不参与）；与 RGI / AMRFinderPlus 对照只报覆盖率差异（规则工具对目录外新变异只能报"未知"——可验证的覆盖性限制，不作"必败"宣称）。
- **Boltz-2 独立证据线**：WT vs 关键变异的 KPC×配体复合物**相对亲和力 Δ + ipTM**（m3max MPS，≥3 次采样取中位、固定种子）。只取相对值，不与实验 Ki 绝对值对标；正文声明阿维巴坦共价抑制剂、头孢他啶可水解底物 → 亲和力头训于非共价、分布外。
- 机制表述用文献精确版。
- **里程碑**：案例研究报告（独立成节，面试主讲故事）。

### 阶段 8 · SAE 可解释性 × 结构（研究 B）
- esmc-600m 嵌入（1152 维）上训 ReLU SAE（扩 32×、词典 ~40,960，参考 PLM-SAE/InterPLM）；单特征 → Ambler 位点归因。
- top 特征对已知决定簇（Ω-loop 164–179、Ser70、SDN motif）的超几何富集检验（BLDB 金标准，**BH-FDR 校正**）；ESMFold2 出 WT 与关键变异结构 → PyMOL 归因-结构叠合图。SAE 为无标签模块，不受 Ω-loop 训练红线限制。
- 期望管理：零样本增益按 +0.005 量级预估；价值在"没人拆过耐药机制"。
- **里程碑**：机制富集分析 + 结构图组。

### 阶段 9 · 复敏变异设计（研究 B）→ G5
- **ESM3-1.4B masked/条件生成**：以 KPC 序列为骨架，对 Ω-loop 及周边位点掩码生成候选变异 → 经阶段 5 打分器面板重打分（研究 B 真值线）→ 排序输出"预测复敏"候选表 → 与文献已知复敏变异对照（命中即报告）。
- 许可：Cambrian 非商用（学术 + 微调 + 衍生明确允许；衍生模型"ESM" 命名 + "Built with ESM" 标注约束落 methodology）。
- **决策门 G5**：学术身份/资助情况不适配许可，或 G4 后资源不足 → 砍模块（非关键路径，不影响主线）。
- **里程碑**：候选表 + 对照命中报告（阴性同样入正文）。

### 阶段 10 · 打包发布
- GitHub 仓库四件套（主结果表、诚实阴性结果、复现脚本、methodology）+ sha256 清单（规范化排序表）+ Release 大文件（QSAR 同款 fetch_artifacts 模式）。
- bioRxiv 规格报告（含阴性结果章节模板，研究 A / 研究 B 分列主表）；若零样本或 SAE 出正面结果可投 workshop（MLCB / AI4Science 类）；可选 HF Spaces demo（输入序列 → 耐药风险 + 位点归因图）。

### 决策门总表（v4）

| 门 | 位置 | 判据（v4） | 未过处置 |
|---|---|---|---|
| G0' | 阶段 2 | MIT 权重许可确认 | 回退 2024-12 非商用版（学术可用） |
| G1 | 阶段 3.6 | confirmed-only ≥300 基因组 + R/S≥30 + 克隆 QC | 降案例研究（CZA-AVI 已按此降） |
| G1.5 | 阶段 3.6 | 五数字证据：分药 R/S、去克隆独立单位、top-3 ST 占比、相对规则基线增量、organism 核验 | 辅助分析线只入补充材料 |
| G2 | 阶段 4 | genome_clonal 切分上冻结嵌入 ΔAUROC vs 最强非 pLM 基线，CI 下界 > 0 | 转零样本 + DMS 路线 |
| G3a | 阶段 5 | 4 个 TEM-1 assay per-assay ρ ≥ ESM2-650M 参考 − 0.02 | 阴性结果章节（预置模板） |
| G3b | 阶段 5 | KPC-2 有益集 AUROC 显著高于 one-hot / 同源基线 | 阴性结果章节（预置模板） |
| G4 | 阶段 6 | LoRA-600M ΔAUROC 经 10-seed + TOST 判等价（±0.02） | 经济学结论，停调参 |
| G5 | 阶段 9 | ESM3 许可适配 + 资源允许 | 砍生成模块 |

### 并行调度（目标：三机同时有活）

| 窗口 | rtx4070 | M3 Max | M4 Air |
|---|---|---|---|
| T0 环境 | env + 权重 smoke test | env + CARD/BV-BRC 拉取 + Boltz/ESM3/ProSST 预热 | 仓库 + 文档 + CI |
| T1 数据工程/修正 | ProteinGym 零样本校准（ESM2/ESMC-600M，不依赖 BV-BRC） | AMRFinder calling → 聚类 → BLDB 抓取 → DMS/临床面板整理 → **3.6 六件** | 数据卡模板、审计脚本、proposal v4 |
| T2 基准期 | 嵌入提取分片 → 主表 1（研究 A） | 嵌入分片（MPS）+ ProSST 结构 token 排队 + 6B 量化零样本（**研究 B 阶段 5 与阶段 4 并行**） | 图表文档 |
| T3 微调/重头戏 | LoRA-600M + fullFT-300M 3-seed | fullFT-600M / LoRA-6B / Boltz-2 复合物 / ESM3 设计 / SAE + bootstrap | 案例报告初稿 |
| T4 收尾 | KPC 案例评测 | 渲染 + 复测 | 报告 + 打包 + demo |

调度机制：跨机种子级并行（4070 跑 seed 1/2，m3max 跑 seed 3）；长任务 nohup + `logs/`；**G2 出来前不启动微调**；**G3a/G3b 只改报告不改流水线**；**阶段 5 可与阶段 4 并行**（真值线独立）；每阶段与每个决策门（G0'–G5）暂停并向用户汇报结论再进下一步。

## 7. 风险登记册

| 风险 | 概率 | 对策 |
|---|---|---|
| ESMC 零样本平庸（官方 0.405 < 0.414） | 已证实 | 打分器面板化 + DMS/临床面板验证，零样本不再是单点依赖；ESMC 转任表征/微调/结构主干 |
| **整株药敏被误当变异真值（归因谬误）** | 已证实（91.9% 泄漏 / 108,227 行错归因） | 双研究结构硬隔离：研究 A 真值只到 genome × drug；研究 B 真值只来自 DMS/酶学/定向进化/临床面板 |
| **标签来源混入 predicted** | 已证实（11,074 行，5 主表药各 791 行） | 三级分类 + confirmed-only；剔除留痕 audit_v3；数据卡逐行记来源 |
| BLDB 无批量导出/API | 高 | 脚本化抓取三家族 + 缓存；失败降级手工 ~50 关键临床变异 |
| bla 氨基酸级标签缺失（等位名无坐标） | 已证实（对账 D5） | `08_ambler_map.py` 前置阶段 4（研究 B 侧）；未映射前变异级 join 不开闸 |
| 克隆结构主导表型计数 | 中 | genome_clonal 切分 + G1.5 五数字（去克隆单位、top-3 ST 占比）把关 |
| Boltz-2 分布外（共价抑制剂/底物） | 已证实 | 只报相对 Δ + ipTM（≥3 采样中位、固定种子），正文声明分布外 |
| ProSST 结构 token 成本高（~5k 次结构预测） | 中 | TEM-1 面板双机排队；只保留临床面板为硬性交付 |
| ESM3 衍生模型许可约束 | 中 | 衍生命名/标注约束落 methodology；G5 把关，不适配即砍 |
| 小样本微调过拟合 | 中 | 嵌套 CV + 3-seed + LoRA 优先 |
| 8G 显存贴顶/OOM | 中 | 梯度检查点 + 小 batch + 梯度累积；仍贴顶则任务移交 m3max |
| time 切分无真实前瞻窗（数据止于 2023） | 已证实 | 回顾性边界 ≤2017\|2018–2023（已签署，test 5,089 基因组/2,745 标签行）+ 预训练截止声明表；前瞻宣称只对 cutoff<边界模型 |
| 零样本全面阴性 | 中 | G3a/G3b 预置阴性章节："零样本在临床耐药预警的边界"——人设就是诚实 |
| 范围蔓延 | 高 | 每阶段有决策门（G1.5/G5 门控砍分支），绝不顺延总范围 |

**预案矩阵（可行性兜底）**

| 故障 | 预案 |
|---|---|
| 雷电/网线互联失败 | 降级 Wi-Fi rsync + git；git 是唯一硬依赖 |
| 4070 Ubuntu/驱动装不上 | **全量转 m3max**（嵌入/微调/结构 MPS 全可行，只是慢）；4070 后补 |
| ESMC MIT 权重 gated 受阻 | 2024-12 非商用版（学术微调允许，衍生命名约束入文档） |
| BV-BRC API 变更/限流 | NCBI Pathogen Detection FTP + BigQuery 替代 |
| BLDB 抓取被封 | 只手工整理 ~50 个关键临床变异（Ω-loop + 已知决定簇） |
| mlst 字段大面积缺失 | mash 距离聚类 fallback（v4 已内置为 genome_clonal 的第二分组键） |
| ProSST / GEMME 跑不通 | 报告官方榜单数字 + 自家 ESMC/ESM2 复现，不阻塞主线 |
| Boltz-2 MPS 失败 | 4070 降采样参数试跑；再败砍独立证据线（非关键路径） |
| ESM3 许可不适配（企业资助等） | 砍阶段 9，不影响主线 |
| 零样本全面阴性 | G3a/G3b 预置阴性章节，照常完成其余模块 |

## 8. 交付物与叙事

1. **GitHub 仓库**：完整复现管线 + 数据卡（含来源三级分类与 n_rows/n_genomes 双列统计）+ methodology + interview 文档（QSAR 仓库同款**四件套**：主结果表、诚实阴性结果、复现脚本、methodology.md）+ sha256 清单（规范化排序表）+ Release 大文件。主表按研究 A / 研究 B 分列，不混报。
2. **报告**：bioRxiv 规格；阴性结果章节预置（零样本边界 / 微调经济学 / SAE 期望管理均可阴性成文）。
3. **组合叙事**：QSAR（小分子一侧，诚实基准）→ AMR-pLM（蛋白/靶一侧，临床预警 + 机制解释）→ 第三期候选：抑制剂 × 变异联合预测（两仓库合并，预测某 KPC 变异对某抑制剂组合的反应）。"计算 + 耐药机制 + 湿实验"三线合一，差异化无人能复制。

---

## 附录 A：文献核查与审计记录摘要

**第一轮（事实核实与修正，开工时写入 `docs/literature_audit.md`）**

| # | 初稿说法 | 核实结果 | 方案调整 |
|---|---|---|---|
| 1 | "Biohub 于 2026-05 发布 ESMC" | 部分真实：ESMC 首发 2024-12（EvolutionaryScale）；2026-05-27 Biohub 发整合包（ESMC+ESMFold2+ESM Atlas 68 亿/11 亿）；仅 300M/600M/6B | 引用更正 |
| 2 | ESMC "协议受限风险" | 基本解除：2026-05 新权重 MIT（HF gated 接受即可下）；2024-12 老权重非商用（衍生命名/标注约束） | 主线用 MIT；G0' 记录许可 |
| 3 | "VenusRAR 0.551；旧线 ≈0.41" | 数字真实；VenusRAR 是 6 模型+LLM agent 集成框架（arXiv:2602.00197）；VenusREM 0.518 检索增强；ESM2-650M = 0.414 | 对标注明框架/检索属性 |
| 4 | "PLM-SAE：114 集 +0.138" | 张冠李戴：零样本版整体仅 +0.005；+0.138 是监督 steering（96 集）；基于 ESM-3 | SAE 主打机制解释，steering 复现降为附带 |
| 5 | KPC D179Y 机制 + "131 个变异" | 真实（Taracila/Alsenani 2022；Karaiskos 2025 转引 NCBI）；D179Y 整体催化效率下降，"增强水解"是简化 | 案例用文献精确表述 |
| 6 | 数据源可获取性 | 五项均真实，但 BLDB 无批量导出/API | BLDB 改脚本抓取三家族，风险维持高 |

**第二轮（SOTA 审计，2026-10-09，v3 核心依据）**

| 模块 | 前沿实况 | 方案处置 |
|---|---|---|
| ESMC 零样本 | ESM-C-300M = 0.406、600M = 0.405，低于 ESM2-650M 的 0.414 | 零样本面板化；ESMC 转表征/微调/结构主干 |
| 零样本顶尖线 | GEMME 0.455；ProSST-2048 0.507（单模型王）；VenusREM/AIDO-RAG 0.518（检索）；VenusRAR 0.551（框架） | 打分器面板 + 五条线位置报告 |
| DMS 资产 | 无 KPC-2 CZA 全基因 DMS；可得 KPC-2 定向进化集（40 替换/18 轨迹）、CTX-M-14 子集（~323 突变，邮件索取）；OXA-48 无 DMS | 面板扩面 + 临床变异面板；OXA-48 明确不覆盖 |
| 复合物结构+亲和力 | Boltz-2 MIT 权重；m3max 64G（boltz-community MPS 分支）已实测 ~294 aa 端到端跑通；亲和力头训于非共价 → 共价/底物分布外 | KPC 案例独立证据线，只取相对 Δ + ipTM + 分布外声明 |
| 生成式设计 | ESM3 仅 1.4B 开放（`esm3-sm-open-v1`，非商用：学术+衍生允许，命名/标注约束）；7B/98B 仅 API | 新增复敏变异设计模块；许可落 G5 |
| 第二标签源 | NDARO/AMRFinderPlus 点突变库仅含染色体靶点，不含 bla；BigQuery/FTP 通畅 | bla 功能真值仍靠 DMS/酶学/临床面板；染色体点突变降为研究 A 辅助分析线 |

**第三轮（v4 依据：双审计 + audit_v3 对账，2026-10-14/15）**

| 审计/对账发现 | 数字/证据 | 方案处置（v4） |
|---|---|---|
| 整株药敏升格变异级 = 归因谬误（Claude 审计 / GPT 审计） | 实证 ~91.9% 基因组级泄漏；108,227 行错归因 | 双研究结构：A = genome × drug；B = 等位级，真值只来自功能实验 |
| BV-BRC 来源三级分类（对账 audit_v3） | confirmed 356,908 / predicted 11,074 / unverified 20,124 行；predicted 涉 791 基因组 | 监督只用 confirmed；predicted/unverified 剔除留痕 |
| G1 重判（对账 audit_v3 `g1_counts.csv`） | CZA-AVI 严格 lab-only：Ec 107 / Kp 260 基因组 < 300；旧 "Kp CZA 760 达标"废止 | CZA-AVI 降为设计内案例研究药；G1 四条件 + 克隆 QC |
| `collection_year` 实测上界（对账 audit_v3） | 最大 2023；2024+ 行级验证为零 | time 切分签署回顾性边界 ≤2017\|2018–2023（test 5,089 基因组/2,745 标签行）；新增预训练截止声明表 |
| 切分分组键错位（Claude 审计） | 行级/蛋白簇级切分无法约束菌株克隆传播 | genome_clonal（mlst，fallback mash）为研究 A 主判；G2 绑定 + 相对判据 |
| G3 单门过粗（GPT 审计） | 单一 TEM-1 门无法覆盖 KPC-2 有益集 | 拆 G3a（4 assay，δ=0.02）/ G3b（有益集 vs one-hot/同源） |
| 统计口径行级偏倚（对账） | 行数 ≠ 独立样本量；行级 bootstrap 克隆相关性失真 | 分组 bootstrap；n_rows/n_genomes 同报；BH-FDR；WT 断言；规范化 sha256 |
| bla 行无氨基酸坐标（对账 D5） | 变异总表 bla 行只有等位名 | `08_ambler_map.py` 前置阶段 4（研究 B 侧） |

---

## 附录 B（2026-10-26 追加）：as-executed 执行偏差与 waiver 记录（不改写预注册历史）

> 本附录只**追加**执行与预注册的偏差，正文预注册条目一律不改写；历史 LOG 条目
> 保留时点记录。权威勘误汇总见 `experiments/LOG.md` 2026-10-26 总勘误条。

| # | 预注册条目（正文位置） | as-executed | 影响与口径 |
|---|---|---|---|
| 1 | G3b：面板最优打分器显著高于 one-hot **与同源（家族内 WT-LR）**基线，分组 bootstrap **ΔCI 下界 > 0**（§6 阶段 5） | 原只跑 one-hot（Ω-loop / known-decision）与随机基线；**2026-10-31 已补跑 WT-LR 基线与差值 CI（阴性）**：WT-LR OOF AUROC 0.7372，6B（0.7578）vs WT-LR Δ=**+0.0206 [−0.1404, 0.1672]**，对 one-hot 两口径 ΔCI_lo 亦 ≤0，`g3b_full_prereg_pass=False` | **仍不得称完整预注册 PASS**（从"缺基线"变为"基线齐、判定不通过"）；6B AUROC 0.758（ProSST 行 tied 口径 **0.709 [0.646, 0.770]**，B=10,000——勘误 `prosst_untied_head_2026-11-02`：旧 0.461 [0.369, 0.551] 系随机 LM head、废止）照报；ProSST 对 onehot_omega 的 ΔCI_lo **首次 >0**（+0.106 [0.003, 0.213]），但对 known_decision 与 WT-LR 的 CI 跨 0 ⇒ 门判仍不过 |
| 2 | G4：**10-seed 标定 + TOST 等价界 ±0.02**（§6 阶段 6 / 决策门总表） | **3-seed + TOST 等价界 ±0.01**（`scripts/28_g4_tost.py`）；五档 **0/39**（严格翻盘判据 ΔCI_lo>0） | 结论方向不变（无一格可信增益）；引用必须带 as-executed 口径；预注册 10-seed 不追溯补跑 |
| 3 | G2：最强非 pLM 基线 = **3-mer / 规则工具取强**（RGI / AMRFinderPlus） | **规则工具线已跑（2026-10-31）**：RGI（CARD localDB）+ AMRFinderPlus 双工具、2,676 基因组（manifest 17 G1 cells）、B=10,000 paired delta vs presence logreg——rgi 中位 AUROC **0.500**（0 正/17 显著负、中位 Δ −0.4695）、amrfinderplus 中位 **0.804**（0 正/10 负/7 等效、中位 Δ −0.1665）、spot-check 48/48 一致；对照另含 presence-logreg/rf/xgb 头 + pooled_kmer 重建基线（`scripts/27_kmer_recon_baseline.py`） | G2 判定（genome_clonal ΔCI_lo>0 格数 0/17，未过）在含规则工具的完整对照下成立；"vs 规则工具"字样**可引用（带 as-executed + drug-class 映射签核注记）**；结论口径 = **规则工具不敌 presence logreg 基线**（这使 G2 "presence 规则已很强"更扎实），**不得写成"pLM 胜出"**（pLM 嵌入同样 0/17） |
| 4 | 数据工程规范 1：**95% 一致性去近重复**（训练用）+ 40% 建簇（切分用）（§3） | **95% 去重原未执行**（历史 waiver）；**2026-10-28/30 已补做并收口**——等位正式 random 敏感性 = **`dedup95_balanced`**（balanced train/test/excluded=51017/12670/0 与 base 相同、共享簇=0；15 格配对 logreg 0 显著正/7 显著负/8 不确定等）；**全基因组最终口径 = `genome_ani99_grouped` ANI99 grouped bootstrap 零损失**（Mash 2.3 得 219 簇、train/test 51017/12670/0 不变、purge 仅诊断 train 747/915；22 格配对 logreg 2/6/14、rf 0/1/21、xgb 4/1/17；time 折同口径（零损失，57919/2745/3023 不变）39 OK 格 logreg 1/5/7、rf 2/2/9、xgb 2/1/10、11 格显著性翻转）；time balanced 不采用（原 time 队列继续）；40% 建簇未用作切分键 | **不改 audit_v3/原四折/原门判/当前 time 队列**；原 random 0/17 在 balanced/ANI99 grouped 下也不完全稳健、但 ANI99 grouped 不支持"pLM 全面胜出"、引用带敏感性注记；**绝不写"所有切分基线更强"或"pLM 全面胜出"**（LOG 2026-10-28/30） |
| 5 | 每个主实验跑**全套四切分**（§5 统计规矩） | G4 五档实跑 **random** 折（+ ft03 **genome_clonal 救援折**，0/19 同判）与 **family 折（2026-10-27 收菜：39 格 TOST 0/8/2/6/23，两格 superior）**；**time 折已收齐（2026-10-31：39 格 TOST 6/1/0/21/11——0 superior/6 equiv/1 inferior；配套 `dedup95_purged_time` 净化敏感性已完成）** | **已验收（2026-10-31）：四切分 as-executed 收口（random 0/39、genome_clonal 救援 0/19、family 0/8/2/6/23、time 6/1/0/21/11）**；整体 = random 全阴、family 两格正向、time 0 superior/6 equiv/1 inferior；预注册 10-seed+TOST±0.02 vs as-executed 3-seed+TOST±0.01 差异照旧标注；**禁止把"所有切分都基线更强"写成结论**（family 有两格 CI 全正）；补跑方案 `docs/rerun_plan_2026-10-26.md`（P1），已收口（2026-10-31） |
| 6 | genome_clonal = BV-BRC `mlst` 序列型，缺失 fallback mash（§5 切分矩阵） | 实际 = **MLST ST-clone split**（物种前缀 ST 克隆组）；mash fallback 未用上；**1,523 个 UNMAPPED 基因组按独立单例组**处理 | 正名不改 artifact key/数组/校验和；**不是 40% identity 隔离**；UNMAPPED 单例稀释克隆集中度，按保守方向解读 |
| 7 | RQ5 多任务 trade-off 主结果（3-seed 口径） | **已补齐 3-seed 主口径 18.16%±2.42pp**（s42-filtered/s43/s44、ddof=1，n_carrier=334/折；s42 为 joint 口径复算、非重训，`scripts/rv02b_rq5_3seed.py`） | 双 seed 17.96%±3.4pp 降为历史敏感性（`results/ft03/rq5_final.txt` 留档）；实测对照 Kp 0/46 |
| 8 | 阶段 9 生成设计 → G5 采信 | **G5 双轨（2026-10-26）**：**GO for exploratory hypothesis generation**——ESM3 生成线作为低成本探索工具正式保留（96 生成→13 过闸、S181T 唯一双打分器正向支撑探索用途），可入展望/后续候选生成；**NO-GO for validated/adopted design**——多模型打分不能替代实验，S181T 仅 `candidate, not validated` | 不得写"已验证/已采纳设计/临床可用"；升级 validated 须同载体同宿主 WT 对照、测序确认、CAZ-AVI/ceftazidime/meropenem MIC ≥3 次独立生物学重复 + 预注册判定阈值（均未做，不虚构结果）；许可按 `licenses/ESM3-open.LICENSE` 快照表述（非商用 + "ESM" 命名 + "Built with ESM" 标注；企业/商用另行签约，不作无限制商用断言） |
| 9 | 附录/§3 数据资产行 "KPC-2 定向进化集（Nat Ecol Evol 2026…）" 的年份写法 | 仓库内证据（DOI 号段 `s41559-025-02804-6`、素材文件名 `41559_2025_2804_*`）指向 **2025**；正式卷期年以出版社元数据为准 | **已归一为 2025（2026-11-01，living docs）**：§3 数据资产行与全仓 docs/*.md 引用统一写 Nat Ecol Evol 2025 + DOI `10.1038/s41559-025-02804-6`；`experiments/LOG.md` 历史条目（2026-10-10 当时写 2026）不改写 |

**另记（SAE/统计口径，2026-10-27 收口）**：SAE 显著 latent 计数已切换为
pooled family×latent BH 全局 FDR 口径（**已再生**，runbook §6）——全局显著
latent 唯一计数 dict4096=993 / dict32768=3099 / dict1024_l1x5=230 /
dict1024_l1x15=218；旧跨家族 min-q 口径（q=0.018 1 个边缘命中）**仅留历史**。
**四档原 gate 全未过的科学结论不变**；显著关联计数不得写成 gate 通过或
临床解释。**G2 rules 已补跑（2026-10-31，见 runbook §8.2 状态注记与 LOG 2026-10-31 条）**：
规则工具不敌 presence logreg（rgi 中位 AUROC 0.500、amrfinderplus 中位 0.804）；
**95% 去重敏感性已收口（2026-10-28，最终策略）**——正式 random 敏感性 =
**`dedup95_balanced`**（train 不缩水 51017/12670/0、共享簇=0；15 格配对
logreg 0 显著正/7 显著负/8 不确定、mean Δ −0.118098，presence logreg 均值
0.751417 / embedding 0.633319；结构限制：部分格 test=0，不称全 17 格完整
验证）；`dedup95_purged`（16 格）与 `dedup95_purged_time`（9 格）**仅作极端
压力测试**；**time balanced 不采用**（结构失衡，原 time 队列继续）。原
random 0/17 **在 balanced 下也不完全稳健**、引用需谨慎，**不改原门判**
（runbook §8.1/§8.1b、LOG 2026-10-28 三条）。**区分**：等位簇敏感性
**不作全基因组结论**——**全基因组最终口径已收口（2026-10-30）**：
**`genome_ani99_grouped` ANI99 grouped bootstrap 零损失**（Mash 2.3 得
219 簇、train/test 51017/12670/0 不变、purge 仅诊断 train 747/915；
22 格配对 logreg 2/6/14、rf 0/1/21、xgb 4/1/17；**time 折同口径
（零损失，57919/2745/3023 不变）**：39 OK 格 logreg 1/5/7、rf 2/2/9、
xgb 2/1/10，对原 genome_id bootstrap **11 格显著性翻转**）——原 0/17 非完全稳健
但**不支持"pLM 全面胜出"**（runbook §8.1c、LOG 2026-10-30）；
**G4 family（2026-10-27 收菜）** 39 格分母齐、TOST ±0.01/B=10,000：
equiv 0 / inferior 8 / **superior 2** / uncertain 6 / not_eval 23——两格
superior 均 E. coli ceftazidime logreg（tier4 Δ=+0.183739 [0.112557,
0.256915]、ft03 Δ=+0.162610 [0.084945, 0.239771]，n_test=275、3-seed、
CI 全正），为**真实 family 外推正向证据**（非异常）；random 原 0/39 保留；
**time 折已收齐（2026-10-31：39 格 TOST 6/1/0/21/11）**——整体 = random 全阴、family 两格正向、
time 0 superior/6 equiv/1 inferior，**已验收（2026-10-31）：四切分 as-executed 收口**（random 0/39、genome_clonal 救援 0/19、family 0/8/2/6/23、time 6/1/0/21/11；预注册 vs as-executed 差异照旧标注），**禁止把"所有切分都基线更强"写成结论**（runbook §5、
LOG 2026-10-27）。

</details>
