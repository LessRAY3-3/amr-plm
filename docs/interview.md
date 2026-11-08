# Interview preparation notes

> **2026-11-09 单组CI勘误（优先于下文历史计数）**：grouped-time六个单组测试行的CI不可估计；logreg/rf/xgb正/负/不确定/不可估计为1/3/7/2、1/2/8/2、1/0/10/2。其余33格有8格区间判定变化，旧“11格翻转”不再作为现行统计。点估计未改，日期纠错另行报告。[勘误与工件](single_group_ci_erratum_2026-11-09.md)。


> **2026-11-09 补充限制**：已发现精确组装重复及部分外层/内部验证交叉；RF/XGBoost在修复重训后有方向变化，因此不能回答“只是重复几株、结论完全不变”。旧G4与旧7/10仅为历史开发结果，未自动获得精确去重认证；参见[修复报告](exact_sequence_repair_results_2026-11-09.md)。

> **2026-11-08 现行口径**：A4.1 为已揭盲数据上开发的探索性原型，7/10 不是独立确认；零显著回退不证明非劣效。跨家族复现与外部未使用队列验证不同。ANI99 grouped 只处理相关性；V=1⇒AUROC=0.5 仅限 embedding-only 确定性模型和双类测试集。最新补充结果与限制见 [审核报告](audit_results_2026-11-08.md)。

本文件是**面试/答辩准备材料**，与技术文档（`README.md` 与
[`methodology.md`](methodology.md)）刻意分开：用来排练口径，不是记录事实的
source of record——每条说法的依据都在 `docs/proposal.md` **v4**、
`experiments/LOG.md`（含 2026-10-26 总勘误条）与 `data/README.md` 数据卡里。
**未跑的实验一律不报数字**；2026-10-26 起本文件按 v4 口径与终版门判对齐
（历史"待跑/预期"段落改写为终判口径，不再保留已完成阶段的占位）。

## 1. 一句话定位

**在冻结多轴切分并披露残余同源共享的前提下，检验当代蛋白语言模型能否对"还没见过的新耐药变异"
提前预警，其决策依据是否符合已知耐药机制，以及距离临床可用还差多远。**

组合叙事（两仓库一条线）：QSAR（小分子一侧，诚实基准）→ **AMR-pLM（蛋白/靶
一侧，临床预警 + 机制解释）**→ 第三期候选：抑制剂 × 变异联合预测。差异化 =
"计算 + 耐药机制 + 湿实验"三线合一。

## 2. 六个 RQ：为什么是问题 / 我们怎么做 / 预期怎么答

### RQ1 · genome/ST/family/time 多轴评估下，pLM 嵌入 vs k-mer / 规则工具的真实差距？

- **为什么是问题**：AMR 机器学习文献普遍用随机切分，分数虚高；2026 年综述把
  数据质量、表征、对新临床分离株的泛化列为领域瓶颈——"到底强多少"没人给过
  诚实答案。
- **我们怎么做**：每个主实验跑四切分（**random 80/20、genome_clonal（MLST
  ST-clone split，非 40% identity 隔离）、家族外推 TEM+SHV→CTX-M、时间
  ≤2017|2018–2023**，`collection_year`）；frozen splits 复现校验失败即 abort；
  3-seed mean±std + paired bootstrap（B=10,000）95% CI；对手 = presence 特征
  （logreg/rf/xgb）、3-mer/pooled_kmer、冻结 ESMC-600M/ESM-2 650M 嵌入。
  **口径注意**：95% 近重复去重原未执行（历史 waiver），**2026-10-28/30
  已补做并收口**——等位正式 random 敏感性 = **`dedup95_balanced`**（15 格；
  logreg 0 显著正/7 显著负/8 不确定），**全基因组最终口径 =
  `genome_ani99_grouped` ANI99 grouped bootstrap 零损失**（Mash 2.3 得
  219 簇、train/test 51017/12670/0 不变、purge 仅诊断 train 747/915；
  22 格 logreg 2/6/14、rf 0/1/21、xgb 4/1/17；time 折同口径（零损失）
  39 OK 格 logreg 1/5/7、rf 2/2/9、xgb 2/1/10、对原 genome_id bootstrap
  11 格显著性翻转）；原 random 0/17 在 balanced
  与 ANI99 grouped 下不完全稳健，但 ANI99 grouped **不支持"pLM 全面胜出"**
  ——引用需带注记，不是全面翻盘；time balanced 不采用（原 time 队列继续）；
  预注册的 RGI/AMRFinderPlus 规则工具对照**已补跑（2026-10-31）**：rgi
  中位 AUROC 0.500（0 正/17 显著负）、amrfinderplus 中位 0.804（0 正/10 负/
  7 等效）——**规则工具不敌 presence logreg 基线**（引用带 as-executed +
  drug-class 映射注记；不得说成"pLM 胜出"——pLM 嵌入同样 0/17）。
- **终判怎么答**：主表 1 的核心是 **random 与克隆切分的落差**（"random vs
  clone"时刻，presence 中位 AUROC 0.96–0.98）；G2（genome_clonal 上冻结嵌入
  ΔCI_lo>0 vs 最强非 pLM 基线）**未过：0/17 格** → 主线切研究 B。诚实切分下
  pLM 相对 presence 的差距**原 G2 主比较未建立增量**；限定性新证据是 family 折上嵌入
  10/24 格翻盘（外推区才出现增量），如实报为条件性阳性。

### RQ2 · 零样本打分（多面板）能否预警训练时不存在的变异？

- **为什么是问题**：ProteinGym 式零样本评测要迁移到临床耐药场景，没人系统验证
  过；且**官方实测已经证明 ESMC 零样本平庸**（ESM-C-300M 0.406、600M 0.405，
  低于 ESM2-650M 的 0.414）——单点依赖任何单一打分器都会翻车。
- **我们怎么做**：多打分器面板（ESMC-600M ΔLLR、ESMC-6B 量化 ΔLLR、ESM-2 650M
  ΔLLR、ProSST-2048 结构 token；GEMME 可选）；验证面板 = ProteinGym TEM-1×4
  （Deng 2012 / Firnberg 2014 / Jacquier 2013 / Stiffler 2015，突变规模
  989–4,996）+ KPC-2 定向进化集 + CTX-M-14 DMS + 临床变异
  面板 + BV-BRC 时间切分 top-k recall；对标五条线 0.414 / 0.455 / 0.507 / 0.518 /
  0.551（报告位置时注明框架与检索属性）。
- **终判怎么答**：G3a（TEM-1 per-assay Spearman ≥ ESM2-650M 同题参考 − 0.02）
  **8/8 PASS**（6B−ESM2 ΔSpearman +0.020~+0.056，CI 下界全正）；G3b（KPC-2
  5,567 单突变 vs 37 beneficial）6B AUROC **0.758**，点估计高于 one-hot 与随机
  ——预注册的 **WT-LR 基线与差值 CI 已跑（2026-10-31，阴性）**：vs WT-LR
  （OOF 0.7372）Δ=+0.021 [−0.140, 0.167]，对 one-hot 两口径 ΔCI_lo 亦 ≤0，
  **g3b_full_prereg_pass=False，仍不得称完整预注册 PASS**（基线齐、判定
  不通过；照直说）。全库扫描（189 assay）未见稳定的三模型总体优势、逐 assay 异质——"零样本在临床
  耐药预警的边界"章节按此成文。

### RQ3 · 冻结嵌入 / LoRA / 全量微调，小数据下谁值得？

- **为什么是问题**：微调经济学是工程实践争议，耐药这种小样本场景没有系统答案；
  "上大模型"往往没有收益证据。
- **我们怎么做**：五档曲线 frozen-600M+head / LoRA-600M（4070）/ fullFT-300M
  （4070）/ fullFT-600M（m3max 64G）/ LoRA-6B（m3max，stretch）；多轴切分 +
  嵌套 CV + 3-seed；**G2 出来前不启动微调**（调度红线）。
- **终判怎么答**：G4 五档经济学曲线**收官 0/39 严格翻盘**（tier1 冻结头 0/5、
  tier2 LoRA-600M 0/5、tier3 fullFT-300M 0/5、tier4 fullFT-600M 0/5、tier5
  多任务 0/19；ΔCI_lo>0 判据）——**能力越强、伤得越重**（tier4 五格全部显著劣）。
  TOST 等价检验（as-executed 3-seed、等价界 ±0.01）：0 格可信增益、17 格显著劣。
  口径边界照直说：random 折（+ ft03 genome_clonal 救援同判）如此；
  **family 折 2026-10-27 另报**：39 格 TOST 0 等价 / 8 劣 / **2 优** /
  6 不确定 / 23 不可评估——两格优均 E. coli ceftazidime logreg（tier4
  Δ=+0.1837 [0.1126, 0.2569]、ft03 Δ=+0.1626 [0.0849, 0.2398]，n_test=275、
  CI 全正），**真实 family 外推正向证据、不是异常**，不得淡化也不得说成
  family 全面翻盘；**time 折已收齐（2026-10-31：39 格 TOST 6/1/0/21/11——0 superior/6 equiv/1 inferior；配套 dedup95_purged_time 净化
  敏感性已完成）**。预注册是 10-seed ±0.02。诚实答案即
  "random 上监督微调无可辩护增量；family 外推有两格正向证据；time 折已收齐
  （2026-10-31：0 superior/6 equiv/1 inferior）"，
  整体**已验收（2026-10-31）：四切分 as-executed 收口**（random 0/39、
  genome_clonal 救援 0/19、family 0/8/2/6/23、time 6/1/0/21/11；预注册
  10-seed+TOST±0.02 vs as-executed 3-seed+TOST±0.01 照旧标注），
  **不要说"所有切分都基线更强"**。

### RQ4 · 模型（及 SAE 拆出的单特征）关注的位点是否落在已知耐药决定簇？

- **为什么是问题**：可解释性 × 机制知识是独家组合；**耐药场景还没有人做过 SAE
  拆解**。但期望必须管理：PLM-SAE 零样本版整体只有 **+0.005**（+0.138 是监督
  steering 且基于 ESM-3，不是我们的主线，引用别张冠李戴）。
- **我们怎么做**：esmc-600m 嵌入（1152 维）上训 ReLU SAE（扩 32×、词典 ~40,960）
  + integrated gradients 兜底；单特征 → Ambler 位点归因；top 特征对已知决定簇
  （Ω-loop 164–179、Ser70、SDN motif）做超几何富集（BLDB 金标准）；ESMFold2 出
  WT 与关键变异结构做归因-结构叠合。
- **预期怎么答**：按 +0.005 量级管理预期，**价值在机制解释而非刷分**——"没人拆过
  耐药机制"是贡献点；富集检验显著性如实报告（不显著也是结果）。

### RQ5 · 能否同时预测"耐药 + 附带敏感性"这对 trade-off？

- **为什么是问题**：临床真实问题是"这个变异让 CZA 失效的同时，碳青霉烯是否复敏"
  ——单标签分类器和只认已收录变异的规则工具都回答不了（见 §3 故事核）。
- **我们怎么做**：共享酶表示 + 每药一个序数回归头（MIC 分级）的多任务头；
  测试对象含 D179Y 等 Ω-loop 变异（**全程剔除出训练**，见 §3 红线）；与
  RGI / AMRFinderPlus 正面 PK。
- **终判怎么答**：多任务头**系统性高估** trade-off 模式——预测 "CAZ-AVI R ∧
  meropenem S" 达 **18.16%±2.42pp**（3-seed mean±std，s42-filtered/s43/s44、
  ddof=1，n_carrier=334/折；逐 seed 0.1856/0.2036/0.1557，s42 为 joint 口径
  复算、非重训），同折实测 **0/46**（全库 4,957 携带者仅 1 株，0.020%）。
  历史双 seed 值 17.96%±3.4pp 只作敏感性参考。规则工具只能报告
  收录目录内等位基因，对目录外新变异无覆盖（可验证的覆盖性限制）；案例主问题
  （"CAZ-AVI 耐药 + 美罗培南复敏"反向对）的答案：微调头不可采信，预警单位是
  **等位组合**（KPC-31 = D178Y+H272Y 型 vs KPC-3 = 仅 H272Y 型），零样本功能
  排序 + 组合注释才是可辩护链路。

### RQ6 · 救援定律：pLM 的增量在哪种切分上真实存在，能不能部署？

- **为什么是问题**：RQ1 同时给出"原 G2 主比较未建立增量"和"family 外推 10/24 翻盘"两条
  互相拉扯的事实——外行会问"到底有用没用"。可回答的问法是：增量**存在于哪些格**、
  由什么控制、能否在不伤已知格的前提下取出来。"有没有用"要换成"在哪一格有用、
  那一格能不能上线"。
- **我们怎么做**：跨 genome/ST/family/time 的比较、谱系与表示分析、有限标签预算/模型扫描，以及条件路由回放。各环节有不同选择历史，不能合成一个已独立确认的理论。
- **终判怎么答**：family pip-tazo 的 presence 0.145 → embedding 0.959，Δ+0.814 [0.636,0.973] 能复现，但 test 只有2R/300S。年代匹配后 embedding 降为0.631；原嵌入对家族置换/随机身份编码的点估计胜出比例由18/20、20/20降为11/20、13/20。该格 presence 测试标签经验 oracle=1，不能说表示必然缺少区分信息。
- **有限模型边界**：head-start 的指定 logreg 曲线及 protocol oracle 0.609未追平embed0 0.638；更宽六模型 test-selected scan达canonical 0.739，不能推广为普遍不可约。
- **部署怎么说**：A4.1 fail-closed 7/10（CI口径10/10）是开发后描述；random/time未观察到显著回退不等于非劣效。H3旧m4/lbfgs回放揭示logreg 4/6回退，新win4070_stat采用不同solver/事后容差验收；两套不能混引。未来部署证据需冻结规则后在未参与开发的外部队列检验，并逐格报告拒判与覆盖率。

## 3. 故事核：KPC × CAZ-AVI 的标准讲法

**标准版本（背下来，数字与机制一个字都不能松）：**

1. **临床背景**：KPC 是肠杆菌科最主流的碳青霉烯酶之一，头孢他啶-阿维巴坦
   （CAZ-AVI）曾是最后一线；但抑制剂耐药型 KPC 变异持续出现。
   **"截至 2025 年 3 月 NCBI 已收录 131 个抑制剂耐药型 KPC 变异"——这个数字的
   口径是 Karaiskos 2025 综述转引 NCBI refgene 动态目录**（引用要说全这串）。
   我们自己的临床面板用 db 2026-08-07.1 快照，实测 **185 个 IR 标注 KPC 等位基因**
   （面板 710 行，其中 CZA 相关 442 行 / 200 个去重变体）——**131 和 185 是两个
   不同时点/口径，不要混用**，被追问就讲清楚：131 是文献转引的 2025-03 时点，
   185 是我们 2026-08 数据库快照的实测，目录一直在涨。
2. **D179Y 机制（精确版，禁止"增强水解"这种简化）**：Ω-loop（Ambler 164–179）的
   **D179Y 以抑制解除为主**——削弱阿维巴坦的抑制、改变头孢他啶的水解特性；同时
   **整体催化效率是下降的**（初稿"增强水解"是简化，已修正）；代价是反常地
   **恢复美罗培南敏感性**。机制证据：Taracila 2022 NMR（不同构象解释 CAZ/AVI
   耐药与 MEM/IMI 敏感并存）、Alsenani 2022（Ω-loop destabilization 结构机制）。
   一句话版：**"抑制解除为主、整体催化效率下降、附带碳青霉烯复敏"**。
3. **为什么这是模型的机会**：能同时预测"对 A 耐药、对 B 复敏"的模型才有临床
   价值；规则工具只认已收录变异，纯计算背景的人讲不透这个机制——这正是我们的
   差异化。
4. **执行红线（表明不是叙事包装）**：**D179Y 等 Ω-loop 变异全程剔除出训练**，
   案例评测测的是真外推；机制表述全程用文献精确版。
5. **独立证据线**：Boltz-2（MIT，m3max MPS 实测）出 WT vs 关键变异的
   KPC×配体复合物**相对亲和力 Δ + ipTM**（≥3 次采样取中位、固定种子）；**只报
   相对值**，正文声明阿维巴坦是共价抑制剂、头孢他啶是可水解底物，亲和力头训于
   非共价、属分布外——绝不与实验 Ki 绝对值对标。
6. **数据弹药**：无 KPC-2 CZA 全基因 DMS（如实说），但我们有 KPC-2 定向进化集
   （76 行 / 18 轨迹 / 40 个替换，OCR 转录 + CDS 逐格校验）+ CTX-M-14 活性位点
   DMS（1,020 行）+ 临床变异面板 710 行，全部逐行溯源入 sha256 manifest。

## 4. 数据/工程亮点（2026-10-10 时点记录；模型终判见 §2 各 RQ 与 §6）

1. **ESMC 零样本平庸是官方事实，我们不遮**：ProteinGym 官方榜单
   ESM-C-300M = **0.406**、ESM-C-600M = **0.405**，低于 ESM2-650M 的 **0.414**。
   **对策是方案层面就定好的**：零样本面板化、不单点依赖 ESMC ΔLLR；ESMC 转任
   表征/微调/结构主干（它的 MIT 权重与工程可用性仍然是我们选它的理由）。
   本项目自有零样本数字后来已跑（G3a 8/8、G3b 6B 0.758），与官方全局平庸
   **不矛盾**——TEM-1 是高同源 DMS 特例，全库 189 assay 未见稳定的三模型总体优势。
2. **三机分工把可行域算清楚了**：m4air = 编排/写作/文档/git；m3max（64G 统一
   内存）= CPU 重活与吃不下的 GPU 任务（ESMC-6B、ESMFold2、Boltz-2、聚类、数据
   工程）；win4070（8G）= 单卡串行 GPU 队列（嵌入、LoRA-600M、fullFT-300M）。
   实测：ESMC-600M 在 4070 峰值仅 2.31 GB（队列余量充足），**ESMFold2 在 4070
   加载即 OOM → 移交 m3max，MPS bf16 下 TEM-1 折叠 44.9s、KPC-2 46.3s**
   （pLDDT 0.9786 / 0.9701）——分工不是拍脑袋，是被 OOM 和冒烟数字逼出来的。
3. **数据工程的硬证据**：BV-BRC 实测 AST **388,106 行**（排除 XGBoost 预测行的
   "实测口径"），**m3max 与 win4070 独立拉取 sha256 逐字节一致**；BLDB 无导出
   接口 → 脚本抓取 **879 酶 879 解析成功、0 失败**；染色体任务族 catalog
   **1,567 行、可检测性 7/7 PASS、p=0.2 配对期望 ≈1.41M**（G1.5 已 GO）。
4. **诚实阴性结果人设**：随机切分虚高要暴露、阴性结果照实报告、不改口径不挑
   seed、决策门无论过否都写进 LOG。零样本 / 微调经济学 / SAE 三个模块都预置了
   阴性章节——**"零样本在临床耐药预警的边界"本身就是我们敢承诺的可发表结论**。

## 5. 尖锐问题与应答要点（12 问）

1. **"你们怎么防同源泄漏？"**
   四切分全套（random / **genome_clonal = MLST ST-clone split** / family 外推
   TEM+SHV→CTX-M / time ≤2017|2018–2023）+ 1,523 个 UNMAPPED 基因组按独立
   单例组处理；时间切分只用采样时间（`collection_year`，不用入库时间）；
   frozen splits 复现校验失败即 abort；主表 1 就是专门暴露 random 虚高的。
   照直说的限制：genome_clonal **不是 40% identity 隔离**（family 折按注释家族外推，仍非全序列同源阈值隔离）；**95% 近重复去重已补做并收口**（2026-10-28/30，等位正式 =
   `dedup95_balanced`，**全基因组最终 = `genome_ani99_grouped` ANI99
   grouped bootstrap 零损失**、purge 仅诊断——原 random 指标在两个口径下
   不完全稳健，但 ANI99 grouped 不支持"pLM 全面胜出"，如实带注记；
   **time 折同口径 39 OK 格 logreg 1/5/7、rf 2/2/9、xgb 2/1/10、
   对原 genome_id bootstrap 11 格显著性翻转**；原
   time 队列继续不受影响）。
2. **"BV-BRC 标签噪声那么大，你们的数字可信吗？"**
   三条防线：①**来源三级分类 + confirmed-laboratory only**（剔除 11,074 条
   `predicted` 与 20,124 条 `unverified`，audit_v3 留痕；XGBoost 预测行混进来
   就是自证循环）；②标签取**报告 SIR**（`mic_policy=disabled`——占位折点
   **未参与最终标签**，CLSI/EUCAST 从未签核版本、不引用版本号），intermediate
   与冲突组 drop 留痕；③缺口如实标注（如 E. coli ceftriaxone/cefpodoxime
   S/I/R 覆盖率低、Kp ampicillin 97.7% R 是固有耐药 sanity）。另外双机独立
   拉取 sha256 一致（只证字节一致、不证标签真实——真实性靠来源分类）。
3. **"为什么不用 AlphaFold？"**
   主线问题是**序列变异预警**，结构是证据线不是主线：我们用 ESMFold2（与 ESMC
   同生态、MIT、m3max 实测 46s/293aa 出高置信结构）生成 WT/关键变异结构与
   ProSST 的结构 token，用 Boltz-2 出复合物**相对**亲和力（AlphaFold 系不直接
   给配体相对亲和力）。要结构预测精度对比可以补，但那回答不了 RQ1–RQ3。
4. **"ESMC 零样本只有 0.405，你们选它是不是选错了？"**
   0.405/0.406 是**官方榜单事实，我们方案里第一轮核查就写进去了**；选它是因为
   表征/微调/结构主干的工程与许可优势（MIT、300M/600M/6B 三档、ESMFold2 同栈），
   **零样本从来不是它的单点任务**——面板里同时有 ESM-2 650M 与 ProSST-2048。
   若阶段 5 全面板零样本阴性，就写"边界"章节。
5. **"跟 VenusRAR 0.551 比，你们在哪？"**
   五条线位置如实报告：0.414（ESM2-650M 单模型）/ 0.455（GEMME）/ 0.507
   （ProSST-2048 单模型王）/ 0.518（VenusREM 检索增强）/ 0.551（VenusRAR =
   6 模型 + LLM agent 集成框架）——**报告位置必须注明框架与检索属性**；G3 的
   判据是 TEM-1 per-assay 同题对 ESM2-650M，不是和集成框架拼全局均线。
6. **"每个药才几百个样本，够训练吗？"**
   G1 门就是干这个的：v4 判据 = **confirmed-only ≥300 基因组 + R≥30 + S≥30 +
   克隆 QC** 四条件同时满足才进主表，不够就降级案例研究、不硬凑——终判
   **17 PASS / 5 CASE_ONLY**（CAZ-AVI：Ec 107 / Kp 260 → 案例药）。样本量一律
   报 `n_genomes` 与克隆去重 n，**不用行数论证**。小样本下优先冻结嵌入 + LoRA、
   3-seed + grouped bootstrap；结果是五档微调 0/39，如实报。
7. **"同源/标签问题解决了，为什么还信你们的 D179Y 故事不是包装？"**
   红线在先：Ω-loop 变异全程剔除出训练；机制表述用 Taracila/Alsenani 精确版
   （抑制解除为主、整体催化效率下降），不用"增强水解"这类简化；配 Boltz-2 独立
   证据线（只报相对 Δ + ipTM + 分布外声明）；与 RGI/AMRFinderPlus 正面 PK，
   规则工具的失败模式是结构性的（只认已收录变异）。
8. **"SAE 会不会白做？（零样本才 +0.005）"**
   期望管理先说出口：零样本增益按 +0.005 量级预估，+0.138 那个数是监督 steering
   且基于 ESM-3，不是我们承诺的东西。价值主张是**耐药机制的 SAE 拆解没人做过**
   ——top 特征对 Ω-loop/Ser70/SDN 的富集检验 + 结构叠合图；富集不显著就如实报。
9. **"许可能不能商用？企业资助怎么办？"**
   biohub 三仓（ESMC-300M/600M/6B、ESMFold2）**G0' 实测 = 公开 MIT**，可训练、
   可发布衍生权重，快照在 `licenses/`；**ESM3（`esm3-sm-open-v1`）是非商用**：
   学术 + 微调 + 衍生允许，但衍生模型要带 "ESM" 命名与 "Built with ESM" 标注，
   **企业资助/商业合作需要与权利方另行签约**——条款不适配就砍阶段 9（G5），
   不影响主线。
10. **"如果结果全是阴性呢？"**
    人设就是诚实：三个模块（零样本边界 / 微调经济学 / SAE 期望管理）都有预置
    阴性章节模板，决策门无论过否都落 LOG；**阴性不改口径、不挑 seed**。已经发生
    的先例：G0' 我们把"gated 需 token"的前提用实测推翻了，ESMFold2 在 4070 OOM
    我们就写 OOM 并移交——报告的是世界的样子。
11. **"救援存在，为什么还不能宣称普遍优势？"**
    存在性是限定任务、切分和比较模型的结论。family 10/24、G4 family两格superior与random负向结果可以并存。有限模型未追平不等于信息论不可约；family pip-tazo的表示经验上限=1，且新实验显示年代匹配会削弱对映射负对照的优势。
12. **"条件路由能上生产吗？"**
    当前证据不足以支持部署有效性。A4.1是在已揭盲数据上开发的探索性原型；旧m4/lbfgs H3回放工件AUROC对齐，但logreg仍4/6回退。新win4070_stat工程验收采用liblinear_dual和事后统计容差，不能把验收当独立泛化或等效性证明。需要冻结规则后取得独立队列，逐格比较presence、embedding和route，同时披露coverage和拒判。

## 6. 措辞红线（引用数字前自查）

- **零样本 0.405/0.406 是 ProteinGym 官方数字**，不要说"我们测得 0.405"；
  本项目自有零样本数字是 G3a/G3b（TEM-1 四 assay、KPC-2 全扫）与 189-assay
  全库扫描——官方全局平庸与我们 TEM-1 上 6B 反超两处都真，分开标注。
- **131**（Karaiskos 2025 转引 NCBI refgene，2025-03 时点）与 **185**（我们
  db 2026-08-07.1 面板实测 IR 等位基因）不可混用，报数必带口径。
- D179Y 只说**"抑制解除为主、整体催化效率下降、碳青霉烯复敏"**，不说"增强水解"。
- SAE 的 **+0.005 是零样本整体增益**；+0.138 是监督 steering（ESM-3、96 集），
  引用即张冠李戴；SAE 自身显著 latent 计数已用 pooled family×latent BH 全局
  FDR 口径再生（2026-10-27，全局显著 latent 993/3099/230/218），旧跨家族
  min-q 仅留历史；**四档原 gate 全未过的科学结论不变**——显著关联数量不得
  写成 gate 通过，更不得作临床解释。
- **G4 random 折报 0/39（五档）**，"0/34""0/29"是废止口径；**family 折
  2026-10-27 另报**：39 格 TOST 0 等价 / 8 劣 / **2 优** / 6 不确定 /
  23 不可评估，两格优均 E. coli ceftazidime logreg（CI 全正，真实正向
  证据）；**time 折已收齐（2026-10-31：39 格 TOST 6/1/0/21/11——0 superior/6 equiv/1 inferior；配套 dedup95_purged_time 已完成）**。
  as-executed 边界：random + family 已收菜、time 已收齐（2026-10-31），
  **已验收（2026-10-31）：四切分 as-executed 收口**（random 0/39、
  genome_clonal 救援 0/19、family 0/8/2/6/23、time 6/1/0/21/11）；
  **禁止说"所有切分都基线更强"**（family 有两格 CI 全正）；
  TOST 3-seed ±0.01（预注册 10-seed ±0.02）。
- **RQ5 报 18.16%±2.42pp（3-seed 主口径，s42-filtered/s43/s44、ddof=1）**；
  17.96%±3.4pp 为历史双 seed 敏感性参考，17.7±2.4%（fleet）与 18.0±2.4%
  （ddof=0）废止；s42 是 joint 口径复算、不是重训。
- **ProSST G3b CI 用 B=10,000 tied 口径 0.709 [0.646, 0.770]**；旧随机 LM 头值
  0.461 [0.369, 0.551] 与 B=1000 旧值一并废止（勘误 `prosst_untied_head_2026-11-02`：
  checkpoint 缺 `cls.predictions.decoder.weight`，transformers 5.x 随机初始化该头
  ⇒ 旧值不可复现；tied 后 ProSST 从"最弱/近随机"改为**居中偏上**，且对
  onehot_omega 首次通过 ΔCI_lo>0，但 G3b 仍不因此变 PASS）。引用 ProSST 必须
  用 `*_tied` 产物并核对头 sha `42146fdf9793…`。
- **G3b 不得称完整预注册 PASS**（2026-10-31 已补 WT-LR 基线与 ΔCI，阴性：vs WT-LR OOF 0.7372 Δ=+0.021 [−0.140, 0.167]，ΔCI_lo≤0——**基线齐、判定不通过**，不再是"缺基线"）。
- **G5 = GO for exploratory hypothesis generation；NO-GO for validated/adopted
  design**：ESM3 生成线作为低成本探索工具正式保留（可入展望/后续候选生成）；
  S181T 只能说 **"唯一湿实验验证候选（candidate, not validated）"**，不得说
  已验证/已采纳/临床可用。多模型打分不能替代实验；升级 validated 需同载体
  同宿主 WT 对照、测序确认、CAZ-AVI/ceftazidime/meropenem MIC ≥3 次独立
  生物学重复 + 预注册判定阈值（均未做，不虚构）。
- **决策门状态按 `methodology.md` 的终判表报**（G2 未过 / G3a PASS / G3b 未达
  完整预注册 PASS / G4 random 0/39 + family 两格 superior（time 已收齐
  2026-10-31：0 superior/6 equiv/1 inferior；**已验收 2026-10-31：四切分
  as-executed 收口**） /
  G5 双轨：探索 GO、采纳 NO-GO）。
- **sha256 只证明字节一致，不证明标签真实**：双机拉取 sha256 一致只说明传输/存储
  无损；标签真实性靠来源三级分类（`confirmed_laboratory` / `predicted` /
  `unverified`），监督标签只取 `confirmed_laboratory`，其余剔除并在 audit_v3 留痕。
- **不得用行数论证样本量**：报数必须给 `n_genomes` 与克隆去重后的 n；行数 ≠
  独立样本量（同基因组多行、克隆传播都会把行数撑大）。
- **CAZ-AVI 严格 lab-only 口径 = Ec 107 / Kp 260 基因组（均 <300）**：按 G1 门
  是**设计内的案例研究药，不进主表**；旧的"Kp CZA 760 达标"（行数/非 lab-only）
  与 "n=292/104"（无可核实定义）均已废止，任何场合不再引用。
- **救援链数字一律带口径**：A4.1开发后fail-closed 7/10（CI口径10/10）、A4对照6/10（CI9/10）；不得称独立确认。H3旧m4/lbfgs回放和新win4070_stat分别引用；新canonical已按事后容差验收，仍不是部署保证。
- **新颖不保证救援**：V=1⇒AUROC=0.5仅限确定性embedding-only模型、双类测试集；逆命题不成立。所测阈上可信翻盘6/49=12.2%是描述性比例，不能升级为通用机制定律。
- **有限扫描不是理论上限**：protocol leading oracle 0.609<0.638；full六模型canonical 0.739>0.638（旧m4 0.726）。所述leading三格ΔCI均含0，不证明无增益，也不能泛指全部格；test-selected结果须披露乐观选择。
- **输入拒判必须落实**：缺嵌入而选中embedding输出STRUCTURAL_GAP、risk_score=NaN；无可用调用/未知物种显式拒判。完整genome manifest对账，prediction_usable是下游使用闸。旧DEFAULT_NO_OOF分数仅诊断。
- **D 线已封顶**：joint ProSST-tied **3/14 未破** indep 4/14（格集合完全一致，
  结构信息被 indep 通道吸收）；融合 OOF 全阴（z-mean4 0.746117、Δ −0.0116；
  greedy 0.739722）；**G3b 多打分器维度以 6B 单打 0.7578 为准**，in-sample
  0.7628 不得引用为泛化增益。
- **E 线已关闭 / LoRA-6B 已终止**：E3（78 条 train 侧序列 LoRA-MLM）family 折
  4 正/6 负、mean Δ −0.110（pip-tazo 0.959→0.366）；LoRA-6B **1/15 留档、
  不作推断**、G4 门判不依赖该线。

## 7. 简历条目块（2026-11-04 H 线收口后口径，简历/BD 用）

> 本节是**简历与自我介绍的推荐措辞**（口径与 §2/§6、`methodology.md` 终判表
> 一致）；旧简历口径"MMseqs2 聚类去近重复"**废止不再使用**——MMseqs2 40%
> 建簇未用作切分键、95% 去重是事后敏感性，防泄漏的主口径另有其物，照下述写。

- **防泄漏切分体系（原"MMseqs2 聚类去近重复"口径废止）**：**MLST ST-clone
  分组与切分契约**——四切分（random / genome_clonal = MLST ST-clone split /
  family 外推 TEM+SHV→CTX-M / time ≤2017|2018–2023）冻结入库、contract 校验、
  复现失败即 abort；1,523 个 UNMAPPED 基因组按独立单例组保守处理。
- **近重复校正**：**Mash ANI99 全基因组簇 grouped bootstrap 零损失校正
  （219 簇）**——Mash 2.3（k=21、sketch 1000、d≤0.01）聚 219 个全基因组簇，
  CI 按近重复簇重采样；base random train/test 51017/12670/0 零损失不变；
  原随机切分指标（0/17）在该口径下不完全稳健、但 ANI99 grouped 也不支持
  "pLM 全面胜出"，引用带敏感性注记。
- **G4 四切分 as-executed 验证（已验收 2026-10-31）**：**random 0/39、
  genome_clonal 救援 0/19、family 2 superior（39 格 TOST 0/8/2/6/23）、
  time 0 superior/6 equiv/1 inferior（39 格 TOST 6/1/0/21/11）**——预注册
  10-seed+TOST±0.02 vs as-executed 3-seed+TOST±0.01 如实标注；**禁说
  "所有切分都基线更强"、禁说"pLM 全面胜出"**；family 两格 superior 均为
  E. coli ceftazidime logreg（CI 全正），如实报为 family 外推正向证据，
  不外推为 family 全面翻盘。
- **条件性增益与探索性路由（2026-11-08审核口径）**：在冻结的多轴划分中识别部分家族外推增益，开展表示等价类、随机身份/家族内置换与删除影响分析；披露小样本、残余同源共享和测试反馈使用。实现完整输入对账及缺嵌入拒判，固定bundle前后重放一致。A4.1仅为探索性原型，独立队列验证尚缺。
