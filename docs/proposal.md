# AMR-pLM：面向临床的 β-内酰胺酶耐药变异预警系统
## 项目方案 v3 定稿（2026-10-09）

> v3 定稿（2026-10-09），基于 kimik3 初稿 + 两轮文献/可行性联网核查（核查记录摘要见附录）。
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

2026 年 10 月的领域坐标（均已联网核实，见附录）：

- 主干模型已换代：ESMC（ESM Cambrian）由 EvolutionaryScale 于 **2024-12 首发**；团队 2025-11 并入 Biohub 后，**2026-05-27** 发布 world-model 整合包（ESMC + ESMFold2 + ESM Atlas：68 亿蛋白 / 11 亿结构）。规格**仅 300M / 600M / 6B** 三档，新权重为 MIT 许可。本项目以 ESMC-600M 为表征/微调/结构主干，ESM-2 650M 为对照。
- 零样本现实（v3 关键修正）：官方榜单实测 **ESM-C-300M = 0.406、ESM-C-600M = 0.405，低于 ESM2-650M 的 0.414**——ESMC 零样本平庸是已证实事实。因此零样本**不得只靠 ESMC ΔLLR**，改为多打分器面板（见 §4）。对标五条线：**0.414**（ESM2-650M 单模型旧线）/ **0.455**（GEMME，MSA 单模型）/ **0.507**（ProSST-2048，序列+结构 token 单模型王）/ **0.518**（VenusREM，检索增强）/ **0.551**（VenusRAR，6 模型 + LLM agent 集成框架）——报告位置时注明框架与检索属性。
- 可解释性前沿：PLM-SAE 数字需修正——零样本版 217 个 DMS 集中 114 个有提升但**整体仅 +0.005**；**+0.138 是监督 steering（96 集）**，且基于 ESM-3。**耐药场景还没人做过 SAE 拆解**——本模块价值在机制解释而非刷分，期望按 +0.005 量级管理。
- 领域共识（2026 年综述）：AMR 机器学习的瓶颈是数据质量、表征与对新临床分离株的泛化——与本项目的同源/时间双切分设计完全对口。
- **诚实基准人设**：随机切分虚高、阴性结果如实报告，是本项目在领域里的差异化立场；"零样本在临床耐药预警的边界"本身即为可发表结论。

## 2. 五个研究问题（RQ）

| # | 问题 | 对应争议 |
|---|---|---|
| RQ1 | 严格同源分层下，pLM 嵌入 vs k-mer / 规则工具的真实差距？ | AMR 文献普遍随机切分、分数虚高 |
| RQ2 | 零样本打分（多面板）能否预警训练时不存在的变异？ | ProteinGym 式评测向临床耐药场景迁移 |
| RQ3 | 冻结嵌入 / LoRA / 全量微调，小数据下谁值得？ | 工程实践争议，无系统答案；微调经济学五档曲线 |
| RQ4 | 模型（及 SAE 拆出的单特征）关注的位点是否落在已知耐药决定簇？ | 可解释性 × 机制知识（独家优势） |
| RQ5 | 能否同时预测"耐药 + 附带敏感性"这对 trade-off？ | KPC × CAZ-AVI 临床真实场景 |

**故事核（贯穿全项目的临床案例）**：KPC 变异导致的头孢他啶-阿维巴坦（CAZ-AVI）耐药。截至 2025 年 3 月 NCBI 已收录 131 个抑制剂耐药型 KPC 变异，且仍在增长；Ω-loop 的 **D179Y** 突变削弱阿维巴坦抑制、改变头孢他啶水解特性，同时反常地恢复美罗培南敏感性（机制表述用文献精确版：D179Y 整体催化效率下降，初稿"增强水解"是简化——Taracila 2022 NMR、Alsenani 2022；"131"出自 Karaiskos 2025 转引 NCBI refgene 动态目录）。能同时预测"对 A 耐药、对 B 复敏"的模型才具有临床意义——这是规则工具（只认已收录变异）做不到、纯计算背景的人也讲不透的部分。**执行红线：D179Y 等 Ω-loop 变异全程剔除出训练。**

## 3. 数据资产清单

| 数据源 | 内容 | 用途 | 获取方式 |
|---|---|---|---|
| CARD + RGI | 耐药基因本体、参考序列、现有规则工具 | 基线对照 + 参考序列库 | card.mcmaster.ca 下载 + RGI CLI |
| NCBI AMRFinderPlus / Pathogen Detection | 参考基因目录 + 点突变库（2026-08 版 1515 条，**仅染色体靶点** ftsI、ompK35/36 等，不含 bla 酶点突变） | 金标准变异目录、规则基线、染色体任务族标签 | NCBI FTP / amrfinder 更新包 / BigQuery |
| ResFinder / PointFinder | 染色体突变目录（同样不含 bla） | 染色体任务族交叉校验 | 官方下载 |
| BV-BRC（PATRIC） | 基因组级 AMR 表型（MIC + S/I/R），大肠杆菌/肺炎克雷伯菌等 | 主监督数据集，经管线升为变异级标签 | BV-BRC API / FTP 批量拉取（p3 CLI） |
| BLDB（bldb.eu） | β-内酰胺酶专门库：TEM/SHV/CTX-M/KPC 的 curated 突变-表型、Ambler 编号；**无批量导出/API** | 机制验证金标准 | **脚本化抓取三家族页面**（HTML 解析 + 缓存）；失败降级手工整理 ~50 个关键临床变异 |
| ProteinGym | TEM-1 DMS（Firnberg 2014 多药浓度梯度、Stiffler 2015；Judge 2024 双突变；2025 饱和图谱） | 零样本校准主面板 | proteingym.org / HuggingFace |
| DMS 扩面 | **无 KPC-2 CZA 全基因 DMS**；可得 KPC-2 定向进化集（Nat Ecol Evol 2026，CAZ 选择下 40 个有益替换 / 18 条轨迹，补充材料）、CTX-M-14 活性位点 DMS（Commun Biol 2023，~323 突变、3 种选择压力，脚本需邮件索取） | 零样本验证面板扩面 | 文献补充材料 / 作者索取；**OXA-48 无 DMS，明确不覆盖** |
| 临床变异面板 | BLDB 收录 + NCBI refgene KPC 清单 + 文献 MIC 报道（D179Y 等） | 零样本半定量验证 + Phase 4 案例 | 脚本整理 + 2024–2026 文献精读（领域优势环节） |

**标签管线（v3 新增，基因组级 → 变异级）**：BV-BRC 基因组级 AST 下载 → assembly 下载 → AMRFinderPlus（nucc）调用 bla 基因/点突变 → 变异清单 → 与基因组级 AST join（多 bla 基因按"基因-基因组对"展开并保留集合特征）→ 变异级标签；折点版本与冲突规则入数据卡。

**数据工程规范**（沿用 QSAR 仓库标准）：

1. 去重与聚类：MMseqs2 linclust，40% 一致性建簇（切分用），95% 去近重复（训练用）；
2. Ambler 编号统一：以 BLDB 比对为准，所有变异映射到标准编号；
3. 标签协调：MIC → S/I/R 按 CLSI/EUCAST 折点，记录折点版本与冲突处理规则；
4. 溯源：每行数据的来源、下载日期、版本写入数据卡；sha256 + 原始文件快照，复现脚本一键重建；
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

## 5. 评估设计

**切分矩阵**（每个主实验都跑全套）：

| 切分 | 目的 |
|---|---|
| random 80/20 | 对照诊断，暴露文献虚高 |
| MMseqs2 40% 簇切分 | 诚实泛化：新同源家族 |
| 家族外推（TEM+SHV 训练 → CTX-M 测试） | 极限泛化 |
| 时间切分（≤2023 训练 → 2024–2026 测试） | 模拟真实耐药监测预警 |

**任务族**：主任务族为 bla 酶变异级耐药标签（BV-BRC + BLDB + 文献）；**第二任务族为染色体突变**（NDARO/PointFinder 点突变 + BV-BRC 染色体表型，如 ftsI、ompK35/36；仅染色体靶点，不含 bla 突变），由 G1.5 门控。

**指标**：二分类 AUROC / AUPRC / 临床阈值下 MCC；MIC 与 DMS 用 Spearman；预警排序用 top-k recall；选择预测（拒判）用 risk-coverage 曲线；校准用 ECE。
**统计规矩**（沿用 QSAR）：3-seed 均值 ± std；Δ 效应量 + paired bootstrap（B=10,000）95% CI；frozen splits 复现校验失败即 abort；数据卡 + sha256 + 溯源；LOG.md newest-first 带机器署名与 commit；ruff 100 + pytest slow + CI 第 1 天生效；决策门结论必落 LOG.md。

## 6. 执行计划（按依赖序，不设日历周数）

### 阶段 0 · 互联就绪验收（开工前置）
- 用户侧：4070 装 Ubuntu 24.04 + 驱动/CUDA 12.x + miniforge + `openssh-server`（主机名 `rtx4070`，网线静态 IP）；m3max 开远程登录 + 雷电网络（主机名 `m3max`）；本机 `~/.ssh/config` 配两个 Host 并 `ssh-copy-id`；GitHub 私有仓库 `amr-plm`。
- 验收判据：`ssh m3max hostname`、`ssh rtx4070 nvidia-smi` 免密；M3 `mps.is_available()`；rsync 1GB 校验和一致；三机 git clone 成功。

### 阶段 1 · 仓库骨架与文档（M4 Air）
- QSAR 同款：目录骨架（scripts/ data/ docs/ results/ figures/ experiments/）、`pyproject.toml`（ruff 100 + pytest slow）、`environment.yml` + `requirements.txt`、CI、`.gitignore`。
- `docs/proposal.md`（本 v3 定稿）、`docs/literature_audit.md`（两轮核查逐条含 URL）、`docs/methodology.md` 骨架、`experiments/LOG.md` 建立。
- **里程碑**：骨架 + 文档三件 + CI 第 1 天生效。

### 阶段 2 · 环境与权重（三机并行）→ G0'
- **rtx4070**：conda env `amr`（torch cu12x、peft、xgboost、mmseqs2、rgi、transformers）；`Biohub/esm` 官方代码 + `biohub/ESMC-600M`（MIT）+ ESMC-300M + ESMFold2；嵌入 smoke test。
- **m3max**：MPS + MLX 环境；ESMC-6B 量化通路；boltz-community（MPS 分支）+ Boltz-2 权重；ESM3-1.4B（`evolutionaryscale/esm` 包，非商用许可接受记录）；ProSST 权重与代码；mmseqs2；BV-BRC p3 CLI。
- **M4 Air**：轻量文档/notebook 环境。
- **里程碑**：三机 smoke test 全过（含一条 TEM-1 序列端到端打分）。
- **决策门 G0'**：MIT 权重许可确认（HF gated，接受许可即可下）；未过 → 回退 2024-12 非商用版（学术可用，衍生命名约束入文档）。

### 阶段 3 · 数据工程（主战场 M3 Max）→ G1 + G1.5
- 脚本链：CARD 下载 → AMRFinderPlus 库更新 → BV-BRC AST 拉取 → assembly 下载 → AMRFinderPlus 调用 → 变异级标签构建 → MMseqs2 聚类（95% 去近重复 / 40% 建簇）→ Ambler 映射 → BLDB 三家族抓取+缓存 → ProteinGym 整理 → KPC-2 定向进化集 + CTX-M-14 DMS 整理 → 临床变异面板 → frozen splits（random / 40% 簇 / 家族 / 时间）→ 染色体任务族。
- **里程碑**：数据卡 v1 + 各药类别样本量统计表。
- **决策门 G1**：某药类别标注 <300 → 降级为案例研究，不进主表。**决策门 G1.5**：染色体突变数据量/质量达标 → 进主表，否则砍第二任务族。

### 阶段 4 · 诚实基准矩阵 → 主表 1 → G2
- 嵌入提取（4070 主力 + m3max 分片，按家族分片、落一片同步一片）→ 3-mer+LR/RF、RGI、AMRFinderPlus、冻结嵌入+XGB/MLP × 四切分；AUROC/AUPRC/临床阈值 MCC + ECE；3-seed + paired bootstrap。
- **里程碑**：主表 1——random 与同源切分的分数落差（本项目的"random vs scaffold"时刻）。
- **决策门 G2**：冻结嵌入同源切分 AUROC ≥0.75；未过 → 重心转向零样本 + DMS 路线。

### 阶段 5 · 零样本预警（多打分器面板）→ 主表 2 → G3
- **打分器面板**：ESMC-600M ΔLLR、ESMC-6B 量化 ΔLLR、ESM-2 650M ΔLLR、ProSST-2048（结构 token 经 ESMFold2 生成；TEM-1 全面板 ~5k 次单条结构预测，双机排队可承受，临床面板轻量）；GEMME 列为富余期可选。
- **验证面板**：ProteinGym TEM-1×2（对标 per-assay ESM2-650M 参考值）+ KPC-2 定向进化集 + CTX-M-14 子集 + 临床变异面板 + BV-BRC 时间切分 top-k recall（≤2023 → 2024–2026 新临床变异）；OXA-48 不覆盖。明确报告对五条线 0.414 / 0.455 / 0.507 / 0.518 / 0.551 的位置（注明框架/检索属性）。
- **决策门 G3（重标定）**：主判据 = TEM-1 per-assay Spearman 不低于 ESM2-650M 同题参考（执行时从 ProteinGym 榜单 CSV 取精确值）；全局均线 0.414/0.507 仅作位置报告。全部面板 <0.30 → 写入预置的"零样本在临床耐药预警的边界"阴性结果章节，后续模块照常。
- **里程碑**：主表 2 + 零样本能力边界结论。

### 阶段 6 · 微调经济学（五档曲线）→ 主表 3 → G4
- frozen-600M+head（基线）/ LoRA-600M（4070，bf16+梯度检查点+累积）/ fullFT-300M（4070）/ fullFT-600M（m3max 64G 统一内存，bf16+检查点，慢但可行）/ LoRA-6B（m3max，stretch 档）。同源切分 + 嵌套 CV；多任务序数头支撑 RQ5。
- **里程碑**：主表 3——微调收益 vs 成本五档曲线。
- **决策门 G4**：LoRA-600M 相对冻结提升 <0.02 AUROC → 记录为经济学结论，不再追加调参。

### 阶段 7 · 临床案例：KPC × CAZ-AVI（叙事核心 + 独立证据线）
- D179Y 等 Ω-loop 变异全程剔除出训练 → 测试模型能否预测"CAZ-AVI 耐药 + 美罗培南复敏"反向对 → 与 RGI / AMRFinderPlus 正面 PK（规则工具在此必败——只认已收录变异）。
- **Boltz-2 独立证据线**：WT vs 关键变异的 KPC×配体复合物**相对亲和力 Δ + ipTM**（m3max MPS，≥3 次采样取中位、固定种子）。只取相对值，不与实验 Ki 绝对值对标；正文声明阿维巴坦共价抑制剂、头孢他啶可水解底物 → 亲和力头训于非共价、分布外。
- 机制表述用文献精确版。
- **里程碑**：案例研究报告（独立成节，面试主讲故事）。

### 阶段 8 · SAE 可解释性 × 结构
- esmc-600m 嵌入（1152 维）上训 ReLU SAE（扩 32×、词典 ~40,960，参考 PLM-SAE/InterPLM）；单特征 → Ambler 位点归因。
- top 特征对已知决定簇（Ω-loop 164–179、Ser70、SDN motif）的超几何富集检验（BLDB 金标准）；ESMFold2 出 WT 与关键变异结构 → PyMOL 归因-结构叠合图。
- 期望管理：零样本增益按 +0.005 量级预估；价值在"没人拆过耐药机制"。
- **里程碑**：机制富集分析 + 结构图组。

### 阶段 9 · 复敏变异设计（新增模块）→ G5
- **ESM3-1.4B masked/条件生成**：以 KPC 序列为骨架，对 Ω-loop 及周边位点掩码生成候选变异 → 经阶段 5 打分器面板 + 阶段 6 微调模型重打分 → 排序输出"预测复敏"候选表 → 与文献已知复敏变异对照（命中即报告）。
- 许可：Cambrian 非商用（学术 + 微调 + 衍生明确允许；衍生模型"ESM" 命名 + "Built with ESM" 标注约束落 methodology）。
- **决策门 G5**：学术身份/资助情况不适配许可，或 G4 后资源不足 → 砍模块（非关键路径，不影响主线）。
- **里程碑**：候选表 + 对照命中报告（阴性同样入正文）。

### 阶段 10 · 打包发布
- GitHub 仓库四件套（主结果表、诚实阴性结果、复现脚本、methodology）+ sha256 清单 + Release 大文件（QSAR 同款 fetch_artifacts 模式）。
- bioRxiv 规格报告（含阴性结果章节模板）；若零样本或 SAE 出正面结果可投 workshop（MLCB / AI4Science 类）；可选 HF Spaces demo（输入序列 → 耐药风险 + 位点归因图）。

### 决策门总表

| 门 | 位置 | 判据 | 未过处置 |
|---|---|---|---|
| G0' | 阶段 2 | MIT 权重许可确认 | 回退 2024-12 非商用版（学术可用） |
| G1 | 阶段 3 | 每药标注 ≥300 | 降案例研究 |
| G1.5 | 阶段 3 | 染色体突变数据量/质量达标 | 砍第二任务族 |
| G2 | 阶段 4 | 冻结嵌入同源切分 AUROC ≥0.75 | 转零样本 + DMS 路线 |
| G3 | 阶段 5 | TEM-1 per-assay ρ 达 ESM2-650M 同题参考 | 阴性结果章节（预置模板） |
| G4 | 阶段 6 | LoRA-600M 增益 ≥0.02 AUROC | 经济学结论，停调参 |
| G5 | 阶段 9 | ESM3 许可适配 + 资源允许 | 砍生成模块 |

### 并行调度（目标：三机同时有活）

| 窗口 | rtx4070 | M3 Max | M4 Air |
|---|---|---|---|
| T0 环境 | env + 权重 smoke test | env + CARD/BV-BRC 拉取 + Boltz/ESM3/ProSST 预热 | 仓库 + 文档 + CI |
| T1 数据工程 | ProteinGym 零样本校准（ESM2/ESMC-600M，不依赖 BV-BRC） | AMRFinder calling → 聚类 → BLDB 抓取 → DMS/临床面板整理 | 数据卡模板、审计脚本 |
| T2 基准期 | 嵌入提取分片 → 主表 1 | 嵌入分片（MPS）+ ProSST 结构 token 排队 + 6B 量化零样本 | 图表文档 |
| T3 微调/重头戏 | LoRA-600M + fullFT-300M 3-seed | fullFT-600M / LoRA-6B / Boltz-2 复合物 / ESM3 设计 / SAE + bootstrap | 案例报告初稿 |
| T4 收尾 | KPC 案例评测 | 渲染 + 复测 | 报告 + 打包 + demo |

调度机制：跨机种子级并行（4070 跑 seed 1/2，m3max 跑 seed 3）；长任务 nohup + `logs/`；**G2 出来前不启动微调**；**G3 只改报告不改流水线**；每阶段与每个决策门（G0'–G5）暂停并向用户汇报结论再进下一步。

## 7. 风险登记册

| 风险 | 概率 | 对策 |
|---|---|---|
| ESMC 零样本平庸（官方 0.405 < 0.414） | 已证实 | 打分器面板化 + DMS/临床面板验证，零样本不再是单点依赖；ESMC 转任表征/微调/结构主干 |
| BLDB 无批量导出/API | 高 | 脚本化抓取三家族 + 缓存；失败降级手工 ~50 关键临床变异 |
| BV-BRC 标签噪声大 | 中 | 限定 β-内酰胺酶基因 + 严格折点规则；标签审计独立成节（QSAR ultra-potent audit 同款） |
| Boltz-2 分布外（共价抑制剂/底物） | 已证实 | 只报相对 Δ + ipTM（≥3 采样中位、固定种子），正文声明分布外 |
| ProSST 结构 token 成本高（~5k 次结构预测） | 中 | TEM-1 面板双机排队；只保留临床面板为硬性交付 |
| ESM3 衍生模型许可约束 | 中 | 衍生命名/标注约束落 methodology；G5 把关，不适配即砍 |
| 小样本微调过拟合 | 中 | 嵌套 CV + 3-seed + LoRA 优先 |
| 8G 显存贴顶/OOM | 中 | 梯度检查点 + 小 batch + 梯度累积；仍贴顶则任务移交 m3max |
| 零样本全面阴性 | 中 | G3 预置阴性章节："零样本在临床耐药预警的边界"——人设就是诚实 |
| 范围蔓延 | 高 | 每阶段有决策门（G1.5/G5 门控砍分支），绝不顺延总范围 |

**预案矩阵（可行性兜底）**

| 故障 | 预案 |
|---|---|
| 雷电/网线互联失败 | 降级 Wi-Fi rsync + git；git 是唯一硬依赖 |
| 4070 Ubuntu/驱动装不上 | **全量转 m3max**（嵌入/微调/结构 MPS 全可行，只是慢）；4070 后补 |
| ESMC MIT 权重 gated 受阻 | 2024-12 非商用版（学术微调允许，衍生命名约束入文档） |
| BV-BRC API 变更/限流 | NCBI Pathogen Detection FTP + BigQuery 替代 |
| BLDB 抓取被封 | 只手工整理 ~50 个关键临床变异（Ω-loop + 已知决定簇） |
| ProSST / GEMME 跑不通 | 报告官方榜单数字 + 自家 ESMC/ESM2 复现，不阻塞主线 |
| Boltz-2 MPS 失败 | 4070 降采样参数试跑；再败砍独立证据线（非关键路径） |
| ESM3 许可不适配（企业资助等） | 砍阶段 9，不影响主线 |
| 零样本全面阴性 | G3 预置阴性章节，照常完成其余模块 |

## 8. 交付物与叙事

1. **GitHub 仓库**：完整复现管线 + 数据卡 + methodology + interview 文档（QSAR 仓库同款**四件套**：主结果表、诚实阴性结果、复现脚本、methodology.md）+ sha256 清单 + Release 大文件。
2. **报告**：bioRxiv 规格；阴性结果章节预置（零样本边界 / 微调经济学 / SAE 期望管理均可阴性成文）。
3. **组合叙事**：QSAR（小分子一侧，诚实基准）→ AMR-pLM（蛋白/靶一侧，临床预警 + 机制解释）→ 第三期候选：抑制剂 × 变异联合预测（两仓库合并，预测某 KPC 变异对某抑制剂组合的反应）。"计算 + 耐药机制 + 湿实验"三线合一，差异化无人能复制。

---

## 附录 A：文献核查记录摘要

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
| 第二标签源 | NDARO/AMRFinderPlus 点突变库仅含染色体靶点，不含 bla；BigQuery/FTP 通畅 | bla 标签仍靠 BV-BRC+BLDB+文献；新增染色体任务族（G1.5 门控） |
