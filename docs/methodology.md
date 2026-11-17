# Methodology

> **2026-11-09 单组CI勘误（优先于下文历史计数）**：grouped-time六个单组测试行的CI不可估计；logreg/rf/xgb正/负/不确定/不可估计为1/3/7/2、1/2/8/2、1/0/10/2。其余33格有8格区间判定变化，旧“11格翻转”不再作为现行统计。点估计未改，日期纠错另行报告。[勘误与工件](single_group_ci_erratum_2026-11-09.md)。


> **2026-11-09 数据隔离修复**：4对规范化组装内容相同；文件字节SHA唯一不能证明序列唯一。新的计算去重代表规则、完整注册表、外层/内部隔离检查及旧split默认拒绝机制见[精确重复修复](exact_sequence_repair_results_2026-11-09.md)。原四折和对应模型仅保留历史复现；已重跑的基线与尚未重训的G4不能混写为同一“修复后结果”。paired Δ使用三seed平均概率的集成AUROC，seed AUROC mean±std另列，两者不混用。

> **2026-11-08 审核勘误（现行解释）**：A4.1 为使用既有测试反馈迭代得到的探索性原型；7/10 为开发后描述性结果，缺少独立确认数据，零显著回退不等于非劣效。ANI99 grouped 仅调整相关性下的重采样，不消除跨侧同源共享。V=1⇒AUROC=0.5 仅限双类测试集、仅依赖该嵌入的确定性模型；逆命题不成立。“不可约”仅指已测模型/协议/预算未稳定复现增益，非普遍定理。G3b 是已知有益集合 vs 未标注扫描背景，不是实验确认的阳性/阴性或临床预测任务。H3 已于 11 月 8 日完成 `win4070_stat` 验收（LOG 记载），采用事后追认的统计粒度容差及 liblinear_dual；下文旧 m4/lbfgs 回放数字保留为历史结果，不能与新版混用。详情见 [审核后执行协议](audit_followup_2026-11-08.md)。

> **本轮补充分析已完成**：110 格中 72 格可评估，600 个负对照映射全部保留。family pip-tazo 增益复现，但仅 2 个耐药测试样本；其 presence 经验 oracle=1，年代匹配后负对照优势减弱。完整结果与限制见 [审核结果](audit_results_2026-11-08.md)及[工件索引](claim_artifact_index_2026-11-08.md)。

> 阶段 1 建骨架；本版 **2026-10-10** 按阶段 0–3 实测填实：只写"已经确定的事实"
> （来源：`experiments/LOG.md` 2026-10-09/10 全部条目、`data/README.md` 数据卡、
> `docs/proposal.md` v3、`docs/setup_*.md` 三机环境记录），未跑的一律标
> **待定 / 阶段 X 填写**，不写任何未执行的结果。深细节入口，README 指向本文件。
>
> **2026-10-26 对齐补记**：以下内容已按 v4 口径与终版门判更新——切分实况
> （random / genome_clonal / family / time，genome_clonal 正名为 MLST ST-clone
> split）、时间边界 ≤2017|2018–2023、标签管线产物名（`audit_v3/labels_genome_drug.csv`）、
> CAZ-AVI 严格口径（Ec 107 / Kp 260，CASE_ONLY）、折点口径（reported SIR 为主，
> 占位折点未用于最终标签）与决策门终判。历史阶段叙述保留为时点记录，不再作为
> 现行口径引用；偏差与 waiver 见 `experiments/LOG.md` 2026-10-26 总勘误条与
> `docs/proposal.md` 执行偏差附录。

## Data

总则（沿用 QSAR 标准，见 `AGENTS.md` 数据工程规范）：数据卡以 `data/README.md`
为索引，登记每个源的**来源 URL / 下载日期 / 版本 + 获取脚本 + 产出机器**；原始文件
不入库，`data/raw/sha256sums.txt` 是唯一 force-add 的 manifest（含 sha256 与行数）；
`processed/` 小文件入库，大数组（npz 等）由脚本再生并记命令与输入版本。

### 六源清单（截至 2026-10-10 的实测状态）

| # | 源 | 版本 / 口径 | 状态 | 产出 |
|---|---|---|---|---|
| 1 | BV-BRC AST（Data API，RQL） | API v1.9.3，快照 2026-10-10 | **已拉取** | `processed/bvbrc_ast_raw.csv` 388,106 行 + `bvbrc_ast_stats.csv` 22 行 |
| 2 | BLDB（bldb.eu） | 站点自报 Last updated 2026-09-21 | **已抓取**（无导出接口，脚本抓取） | `processed/bldb_mutations.csv` 50 行 + 三家族 879 酶页缓存（FASTA 793 条） |
| 3 | CARD + RGI | CARD 数据 **4.0.2** / RGI **6.0.8**（win4070） | **已安装加载**；**规则基线已跑（2026-10-31）**：genome_clonal 17 格 AUROC 中位 **0.500**（max 0.503）、对 presence logreg **0 正/17 显著负**（中位 Δ −0.4695）——不敌 presence 基线（LOG 2026-10-31 G2 rules 条） | `~/localDB`（card.json 38 MB） |
| 4 | AMRFinderPlus DB / NDARO / PointFinder | DB **2026-08-07.1**（软件 4.2.7）、NDARO 同日快照、pointfinder_db 4.1.1@44ce624 | **已下载解析** | `processed/chromosomal_mutation_catalog.csv` 1,567 行 + 报告 |
| 5 | ProteinGym（TEM-1 四 assay） | Deng 2012 / Firnberg 2014 / Jacquier 2013 / Stiffler 2015（v1.3 substitutions zip，sha256 `3a837662…3b921`） | **已下载并入校验**（2026-10-15 G3a；2026-10-20 扩面 8 集） | 零样本校准主面板 + `raw/proteingym*` manifest |
| 6 | DMS 扩面 + 临床变异面板 | KPC-2 定向进化、CTX-M-14 DMS、NCBI refgene 面板 | **已入库**（2026-10-10） | 76 / 1,020 / 710 行三个 processed 表 |

### 1. BV-BRC AST（主监督表型，基因组级）

- **接口**：`https://www.bv-brc.org/api/`，RQL 语法（非 Solr `q=`），公开只读，
  服务端自动 `fq=public:true`；分页 10k、限速 ≤4 req/s、429/5xx 指数退避、
  parts+state 字节级断点续传（`scripts/03_bvbrc_pull.py`）。
- **物种口径**：`taxon_lineage_ids` 含 562 / 573 的全部基因组——`eq(taxon_id,T)`
  只精确匹配、不自动含亚种（562：精确 115,518 vs lineage 119,464，另有 2,424 个株级
  taxid；573：39,628 vs 42,829，378 个株级 taxid），故先枚举 lineage 成员 taxid
  再 `in(taxon_id,(...))` 分块拉取。
- **"实测"口径（G1 关键）**：`genome_amr` 中**无 `computational_method` 的行**——
  排除 XGBoost 预测的 SIR/MIC（562 上预测 6,975,879 行 ≫ 实测 246,191 行），同时
  纳入 `evidence` 为空的 legacy 实测行。
- **药名归一**：小写、`_`/`-` → `/` 后精确匹配目标药；组合药排除（ampicillin/sulbactam、
  cefotaxime 与 ceftazidime+clavulanic acid、imipenem/relebactam、
  meropenem/vaborbactam、ceftolozane/tazobactam 等，复核清单
  `logs/bvbrc/antibiotic_names.tsv`）；别名 piperacillin-tazobactam、
  ceftazidime-avibactam 已归一并入。
- **产出与复现**：明细 388,106 行 = E. coli 247,059 + K. pneumoniae 141,047，
  join 基因组元数据 162,293 条，远低于 500 万行截断线；**m3max 与 win4070 独立全量
  拉取，sha256 逐字节一致**（raw `e2dc82f8…` / stats `2ca4a282…`），双机可复现性
  验证通过。m3max 中途掉线（01:37–01:50）后从 240,000/246,191 断点续传成功。
- **字段口径**：时间字段 = `genome.collection_year` / `collection_date`
  （时间切分主用）+ 记录级 `genome_amr.date_inserted`（**入库时间、非采样时间**，
  不用于切分）；质量过滤用 `genome.contigs` / `genome_status`；地理
  `isolation_country` / `geographic_location`；宿主 `host_name`。

### 2. BLDB（机制验证金标准，无批量导出/API）

- **现实约束（已核实）**：BLDB **没有批量导出、没有 API**；robots.txt 404（无协议
  可循）；HTTPS :443 TLS 握手被重置，全部请求走 `http://bldb.eu`。
  `scripts/09_bldb_scrape.py` 按 `Enzymes.php` 家族树 → `BLDB.php?prot=A` 分节酶表 →
  逐酶 `M-BLDB.php?prot=…` 突变页 + `seq_prot/*.fasta` 抓取，限速 ≥1.5 s/请求、
  UA 标明研究用途、≤3 次指数退避，原始 HTML/FASTA 缓存 `data/raw/bldb_cache/`
  （gitignored，断点续传；复跑 0 请求 / 800 缓存命中）。
- **实测结果（2026-10-10）**：三家族酶数 **879**（TEM 289 / CTX-M 289 / KPC 301），
  解析成功 **879/879、失败 0**；FASTA 793/793（86 个酶页无序列链接）；突变页 5 个、
  解析 58 行，归属三家族 **50 行**（TEM-1 29 / CTX-M 7 / KPC-2 14），8 行 Toho-1
  属非目标家族跳过。sha256 `cb77ca62…`。
- **列的现实**：M-BLDB 实际列 = `Ambler class | Protein name | Mutations | PubMed ID |
  DOI | PDB structures | Hydrolytic profile`——**无 substrate/MIC/R-S 表型/独立
  Ambler 编号列**，CSV 对应列一律留空未编造（详见
  `data/processed/bldb_scrape_report.md`）。Ambler 编号统一仍以 BLDB 比对为准。
- 失败降级预案：抓取被封 → 手工整理 ~50 个关键临床变异（proposal §7）。

### 3. CARD + RGI（规则基线）

- win4070：`conda install rgi` → **RGI 6.0.8**（自带 blast 2.16.0+ / diamond 2.2.8 /
  prodigal 2.6.3）；CARD `latest/data`（tar.bz2 4.37 MB）解出 card.json（38 MB）→
  `rgi load --card_json … --local`，产物 `~/localDB`（37M）。
- **CARD 数据版本 4.0.2**（`rgi database --local -v`）。用法注意：`rgi main --local`
  必须在 `~/`（localDB 所在目录）下运行。
- 角色：临床现状规则基线，只在"已收录变异"上强；与 pLM 同切分正面 PK **已跑（2026-10-31）**——genome_clonal 17 格 RGI AUROC 中位 **0.500**（0 正/17 显著负、中位 Δ −0.4695），不敌 presence logreg 基线（`scripts/29b_rules_baseline.py`，LOG 2026-10-31）。

### 4. AMRFinderPlus / NDARO / PointFinder（金标准变异目录 + 染色体任务族）

- **版本**：AMRFinderPlus 软件 4.2.7、**DB 2026-08-07.1**（`AMRProt-mutation.tsv`
  蛋白级 + `AMR_DNA-*.tsv` DNA 级；DB 无 PMID 列，按 allele 从 NDARO 回填）；
  NDARO `ReferenceGeneCatalog.txt` **2026-08-07.1**（11,457 行，sha256
  `fa41ade0…`，raw 缓存入库 manifest）；ResFinder `pointfinder_db` **4.1.1@44ce624**
  （bitbucket 深克隆，`<species>/resistens-overview.txt`）。
- **NDARO 内容边界（已核实）**：点突变库**仅含染色体靶点**（ftsI、ompK35/36 等，
  2026-08 版 1,515 条），**不含 bla 酶点突变** → bla 变异级标签只能靠 BV-BRC 升格
  + BLDB + 文献；NDARO 点突变用于交叉校验并支撑第二任务族。
- **基因组 calling 管线**：`scripts/04_download_assemblies.py` + `05_amrfinder_call.py`
  （可续传、claim 安全、15 分钟 amrfinder 超时即进程组 kill 不重试、stale claim 30 分钟
  回收）。生产路径已验证：`amrfinder -n contigs -O <org>` 可出蛋白级突变标签。

### 5. ProteinGym（零样本校准主面板）

- 主面板 = **TEM-1 四个 assay**（as-executed）：Deng 2012、Firnberg 2014、
  Jacquier 2013、Stiffler 2015（突变规模 989–4,996）；2026-10-20 另扩面
  8 个非 TEM 单蛋白集（VIM-2/APH/AAC/DHFR/MTH3/TPMT/CYP2C9/HRAS），
  与 TEM-1 四集合成 12 集子集（含 6B）。
- G3 主判据 = TEM-1 **per-assay Spearman** 不低于 ESM2-650M 同题参考
  （δ=0.02）；全局均线 0.414/0.507 仅作位置报告。
- **状态：已下载并入校验**（2026-10-15 G3a / 2026-10-20 扩面）：v1.3
  substitutions zip sha256 入 `raw/sha256sums.txt`；逐文件来源 URL/日期/sha256
  见数据卡 `raw/proteingym_ext/sources_append.tsv` 段。

### 6. DMS 扩面与临床变异面板（2026-10-10 三件套，m4air）

- **KPC-2 定向进化集**（`scripts/10_kpc2_directed_evolution.py` → 76 行轨迹表
  **`data/processed/kpc2_directed_evolution_trajectory.csv`**，2026-10-26 由
  数据链批改名、避免与 raw 金标撞名；raw 37 行有益金标 =
  **`data/raw/kpc2/kpc2_directed_evolution.csv`**，路径不变）：
  Dabos et al. *Nat Ecol Evol* 2025（doi:10.1038/s41559-025-02804-6，PMID 40739338；
  **年份口径已归一为 2025（2026-11-01）**：正式卷期年以出版社元数据为准 = 2025，
  与 DOI 号段 `s41559-025-` 及素材文件名 `41559_2025_2804_*` 一致；历史文档
  （含 `experiments/LOG.md` 当时条目）另见的 2026 写法系在线/卷期年混用，
  不改写历史日志；引用一律带 DOI）
  SI `MOESM1` + Source Data `MOESM4` + KPC-2 CDS（KF724506）。Supp. Table 2 是**位图
  无文本层** → Vision OCR + 人工读图转录 18 线×4 轮 61 个有数据格，脚本每次运行拿
  CDS 重校验每格（参考碱基、密码子效应、与印刷 aa 列一致）。76 行 = 61 格×新发 aa
  替换（9 个无新替换格记 `none`）；18 条轨迹；**40 个不同 mutation 字符串**
  （= 摘要 "40 different substitutions"；前体坐标去重 39）。**编号制（按表内
  实际列）**：`mutation` 列 = **论文 Ambler**（如 D179Y）、`position` = Ambler
  位点、`position_precursor` = **sequential**（如 178）——锚点 Ambler 179 ≡
  sequential 178。论文内部问题按原样收录
  （D4 R2 印 `c600t` 应为 `c599t`、S196Y/S197Y 双写法、S1 第 3 轮 CAZ MIC 两源冲突
  2048 vs 1024 两列并存）。
- **CTX-M-14 活性位点 DMS**（`scripts/11_ctxm14_dms.py` → 1,020 行）：
  Judge/Palzkill *Commun Biol* 2023（doi:10.1038/s42003-023-04422-z）Supp Data 1/2。
  1,020 行 = 17 位点 × 20 aa × 3 条件；fitness 按论文 Eq.1（log10，WT=0）原样收录；
  用 Data 1 计数重算 rep1 交叉校验：ampicillin 333/333、cefotaxime 334/334 精确一致
  （max |Δ|=5e-6）；**ceftazidime 313/331 存在 aa 级偏移（max |Δ|=1.47）**，按
  Supp Data 2 原样收录、不改口径（README 注记）。
- **临床变异面板**（`scripts/13_clinical_variant_panel.py` → 710 行）：四源合并——
  NCBI Pathogen Detection Reference Gene Catalog（FTP `Data/latest/
  ReferenceGeneCatalog.txt`，db 2026-08-07.1）295 个 blaKPC 等位基因逐一对 KPC-2
  参考蛋白 diff（513 事件 + 1 参考行）+ BLDB 50 行拆单突变（106）+ Hobson 2022 AAC
  Table 1 的 65 个 CAZ-AVI 抵抗变体 × 结构区域（89）+ Karaiskos 2025 正文 D179Y
  表型对（1 行；**该文并无变异表**）。**185 个 IR 标注 KPC 等位基因**（db
  2026-08-07.1；Karaiskos 引 NCBI 2025-03 口径为 131）；CZA 相关 442 行 / 200 个
  去重 KPC 变体名；编号混用以 `numbering` 列区分（NCBI = KPC-2 前体坐标，其余 =
  Ambler）。Hobson Table S3 被 Cloudflare 挡未取到 → Hobson 行 `confidence=medium`。
- **明确不覆盖**：无 KPC-2 CZA 全基因 DMS；**OXA-48 无 DMS，不覆盖**。

### G1 主表药清单（10 药 + 2 个 K. pneumoniae 专属）

落地口径在 `scripts/14_build_labels.py` 的 `G1_DRUGS` allowlist（11 药，脚本注释
"nine shared + two K. pneumoniae additions"，proposal §5）：

- **双物种共享 9 药**（pilot S/I/R 行级标注口径两侧均 ≥300）：ampicillin、
  piperacillin/tazobactam、cefotaxime、ceftazidime、ceftriaxone、aztreonam、
  meropenem、imipenem、ertapenem。
- **K. pneumoniae 专属（追加）2 药**：**cefpodoxime**、**ceftazidime/avibactam**
  （pilot 行级口径 Ec 176/107、Kp 723/760）。**v4 confirmed-only 终判更正（现行
  口径）**：ceftazidime/avibactam 严格 lab-only 基因组数 = **Ec 107 / Kp 260**，
  均 <300 → **CASE_ONLY（设计内案例研究药，不进主表）**；pilot 的 "Kp 760" 是
  行级/非 lab-only 旧口径，**已废止，任何场合不再引用为"达标"**。
- **"10 药"的另一口径**：按 **AST 记录数**（≥300 基因组），cefpodoxime-Ec 有
  2,956 个基因组 → 共享侧可计 **10 药**（11 药去掉 ceftazidime/avibactam，
  Ec 侧 CZA 仅 162 个 AST 基因组）。两个口径只差 cefpodoxime 一行——**终判以
  v4 confirmed-only + 克隆 QC 的 `g1_counts_with_clones.csv` 为准**。
- **≥300 标注门是分析期过滤器**，不写进 allowlist（脚本注释原文）。

Pilot 实测 11 个目标药（BV-BRC，样本量 = ≥1 S/I/R 记录的基因组数 n 与
R% = ≥1 R 基因组 / ≥1 S/I/R 基因组）：

| 目标药 | E. coli n / R% | K. pneumoniae n / R% |
|---|---|---|
| ampicillin | 6,670 / 57.0% | 4,156 / 97.7% |
| piperacillin/tazobactam | 6,530 / 7.3% | 4,308 / 54.4% |
| cefotaxime | 6,726 / 19.5% | 2,466 / 72.3% |
| ceftazidime | 7,327 / 14.0% | 4,647 / 70.7% |
| ceftriaxone | 1,126 / 50.8% | 3,239 / 78.6% |
| cefpodoxime | 176 / 58.5% | 723 / 68.2% |
| aztreonam | 1,370 / 23.4% | 4,211 / 73.7% |
| meropenem | 6,029 / 1.9% | 5,876 / 34.0% |
| imipenem | 1,843 / 7.2% | 3,860 / 38.0% |
| ertapenem | 1,046 / 20.8% | 3,205 / 50.1% |
| ceftazidime/avibactam | 107 / 3.7% | 760 / 16.8% |

- **方向性 sanity 已核对**：K. pneumoniae ampicillin 97.7% R = 固有耐药；
  E. coli meropenem 1.9% R。**已知缺口**：E. coli ceftriaxone/cefpodoxime 的
  S/I/R 覆盖率低（大量行有 MIC 无表型；**占位折点未参与最终标签**，见标签管线
  节的折点口径声明）；CZA 的 E. coli n=107 偏小。
- **G1 门终判（v4，现行口径）**：confirmed-only 基因组计数 + 克隆 QC →
  **17 PASS / 5 CASE_ONLY**（对账 `audit_v3/g1_counts_with_clones.csv`，
  2 格带 CLONE_WARNING：Kp aztreonam、Kp imipenem）。上表 pilot 为样本量
  摸底（行级 S/I/R 口径），**不作达标论证**；未过线的药按 proposal 降为
  案例研究（CAZ-AVI 即此列）。

### G1.5 染色体任务族（第二任务族，已 GO）

- **catalog**（`scripts/12_chromosomal_task.py` → `chromosomal_mutation_catalog.csv`）：
  **1,567 行**（去重 578 个 taxon×突变组合），一行 = 源×物种×突变×药物：
  - amrfinderplus_db（2026-08-07.1）：Ec 430 行/305 突变/47 药，Kp 150/125/15
  - ndaro（2026-08-07.1）：Ec 446/313/47，Kp 164/132/17
  - pointfinder_db（4.1.1@44ce624）：Ec 266/110/32，Kp 111/106/7
  - 跨源重叠（descriptor 交集）：AMRFinder∩NDARO = Ec 304 / Kp 124（同源库）；
    AMRFinder∩PointFinder = Ec 75 / Kp 10（命名+覆盖差异）
- **可检测性实测 7/7 PASS**（7 项 amrfinder 实测含阴性对照）：`gyrA_S83L` 蛋白 +
  `-O Escherichia` → `gyrA_S83L/POINTP`；`ompK36_A21V` + `-O
  Klebsiella_pneumoniae` → POINTP；16S_A523C `-n` → POINTN；**gyrA CDS 内 S83L 仅
  核苷酸输入 `-n` → `gyrA_S83L/POINTX`**（= 基因组生产路径 `amrfinder -n contigs
  -O <org>` 可出蛋白级突变标签）；阴性对照（省略 `-O` / 野生型 / 库外突变 S83C）
  均 0 行。
- **配对量级预估**（对 bvbrc 12,912 Ec + 9,954 Kp 基因组；Tier A = 药名精确、
  Tier B = 药物类展开到实测药）：上界 A **2.14M**、上界 B **7.04M**；携带率
  p=0.05/0.2/0.5 → **0.35M / 1.41M / 3.52M**（p=0.2 中位：Ec 758k + Kp 649k，
  即 **~1.4M 配对**）。
- **G1.5 结论：进（GO）**——判据 = 可检测性全 PASS 且 p=0.2 期望 ≥10,000，
  实际 ≈1.41M，超阈约两个量级。
- **caveat（如实报告）**：AMRFinderPlus **只报库内突变**（absence of POINT ≠ 无
  突变）；蛋白突变要求与参考 WP 蛋白比对命中；NDARO POINT_DISRUPT（15 条）不逐条
  对应 AMRFinder 输出（frameshift 走 INTERNAL_STOP/PARTIAL）；AMRFinder/NDARO
  药名多为药物类（QUINOLONE/CARBAPENEM…），与药敏级配对需类→药展开（报告 Tier B
  口径）；PointFinder 为药级注释可直接配。

### 标签管线（基因组级 AST → genome × drug 标签；v4 现行口径）

> **v4 口径声明**：v3 的"基因组级 AST join 变异清单 → 变异级（gene_seq_id
> pair 级）标签"升格线**已废止**（归因谬误，proposal §1）。现行产物 =
> **`data/processed/audit_v3/labels_genome_drug.csv`**（63,687 行 genome × drug，
> sha256 `38a5a4f6…a2e`），实现见 **`scripts/14_build_labels.py`**
> （`--out-dir data/processed/audit_v3`）；旧名 `labels_gene_drug.csv`
> **不存在、不得引用**。AMRFinder 变异长表（`amrfinder_variants.csv`）按基因组
> 聚合为**检出/未检出联合特征**（`gene_inventory.csv`），不作表型标签。

- **样本单元** = **genome × drug**（研究 A）；监督只用来源三级分类的
  `confirmed_laboratory` 行（predicted / unverified 剔除并计数，audit_v3 留痕）。
- **AST 聚合（记录 → genome × drug）**：每条记录取**报告 SIR 字符串**
  （resistant→R、susceptible→S；空/`not defined`→无标签）；intermediate 与
  冲突组按现行策略 **drop**（`intermediate_policy=drop`、`conflict_policy=drop`，
  见 `audit_v3/data_audit.json`）；组内 R/S 冲突丢弃，见 Splits 节。
- **折点口径（明说，不虚构版本）**：最终标签**以 reported SIR 为主**，
  `mic_policy=disabled`——**占位折点表未参与最终标签**；CLSI/EUCAST
  **从未签核任何版本**，任何场合不得引用折点版本号。脚本内置的
  Enterobacterales 占位折点表（CLSI-M100 风格数值）仅为 MIC 回退接口
  （`--breakpoints` 覆盖位），本次未启用；未来若接入 MIC→S/I/R，须先将
  **带版本的折点 JSON** 入数据卡再重跑 14 号。
- **家族标注**：从 allele 名解析 CTX-M / TEM / SHV / KPC / OXA，解析不出 → OTHER。
- **样本量纪律**：行数 ≠ 独立样本量；一律同报 `n_genomes` 与克隆去重后 n
  （proposal §5 双计数）；各类别样本量表入 `data/README.md` 数据卡。

## Splits

四套切分全部冻结、版本化（`data/processed/splits/`，contract 校验和在
`*.json`；npz/csv/json 四件套已入库），生成与自校验实现见
**`scripts/15_make_splits.py`**。**as-executed 四切分（2026-10-26 正名）**：

| 切分 | 定义（as-executed） | 目的 |
|---|---|---|
| random | 基因组 80/20 seeded shuffle（seed=42），test genomes = ceil(0.2×n_genomes)，再映射至标签行 | 对照诊断，暴露文献随机切分虚高 |
| genome_clonal | **MLST ST-clone split**：`clone_group` = 物种前缀 ST（如 `Ec_ST131`，`genome_clones.csv`），克隆组不跨 train/test | 诚实泛化：新克隆/新 ST |
| family | train = TEM + SHV，test = CTX-M，**其余家族整对排除**（家族外推） | 极限泛化（新家族） |
| time | **`collection_year` ≤2017 train、2018–2023 test**（已签署边界；缺失年份排除出该切分） | 回顾性边界模拟耐药监测预警 |

- **genome_clonal 正名与限制**：语义 = **MLST ST-clone split**，**不是 40%
  identity 隔离**——预注册的 MMseqs2 40% 簇切分未以该形态执行（家族外推由
  family 折 TEM/SHV→CTX-M 承担）；1,523 个无变异表行/未 MLST 的 **UNMAPPED
  基因组按独立单例组**处理（contract 记 `unmapped_singletons`/`unmapped_policy`，
  保守稀释克隆集中度）。冻结 artifact key（`genome_clonal.npz` 等）、数组与
  校验和**不改**，只正名文档语义。
- **切分单元**：标签行索引（`{split}.npz` train/test/excluded 行号 +
  `labels_sha256` 完整性字段）+ `{split}.csv` 对照表；泄漏断言
  train∩test genome = 0 且 group = 0（4/4 过）。
- **现行标签协调规则**：同一 genome×drug 的 confirmed 实测 S/R 记录冲突即丢弃（conflict_policy=drop）；不冲突时保留唯一类别。any-R 只属于历史 pilot 的计数定义，不用于最终监督标签。MIC 折点未参与最终标签。
- **时间切分字段纪律**：只用采样时间（`collection_year`/`collection_date`）；
  `genome_amr.date_inserted` 是入库时间，**不参与切分**，避免用"未来才入库"的
  记录泄漏。
- **去重与建簇参数**（AGENTS.md 数据工程规范 1）：规范 = 95% 一致性去近重复
  （训练用）+ 40% 一致性建簇（切分用），工具 MMseqs2 linclust（m3max /
  win4070 已装同版 18.8cc5c）。**as-executed：原四折训练未做 95% 去重
  （历史 waiver）**；**2026-10-28 已补做并收口**（m4air 仓库内
  `third_party/mmseqs-18-8cc5c`，354 allele→74 簇）。**最终策略**：
  正式 random 敏感性 = **`dedup95_balanced`**（确定性 128 起点爬山，
  train/test/excluded=51017/12670/0 与 base 相同、共享簇=0；15 格配对
  B=10,000、3-seed——logreg 0 显著正/7 显著负/8 不确定（mean Δ −0.118098）、
  rf 3/3/9、xgb 2/5/8；presence logreg 均值 0.751417 / embedding 0.633319；
  结构限制：73% 开发行在 9540 基因组巨簇内、部分格 test=0，不称全 17 格
  完整验证；runbook §8.1）；**`dedup95_purged`（16 格）与
  `dedup95_purged_time`（9 格）仅作极端压力测试**；**time balanced 不采用**
  （结构失衡，仅诊断，原 time 队列继续；runbook §8.1b）。
  **不改 audit_v3/原四折/原门判/当前 time 队列**；原 random 0/17 在
  balanced 下也不完全稳健、引用带敏感性注记。40%
  建簇亦未用作切分键。**区分与最终口径（2026-10-28/30）**：上述等位簇
  dedup95 家族（member/rep 为 allele_id）只作敏感性/压力测试，**不作
  全基因组结论**——**共享 95% 等位 ≠ 全基因组近重复**。**全基因组最终
  口径已收口：`genome_ani99_grouped` ANI99 grouped bootstrap 零损失**——
  13,502 assemblies 经 **Mash 2.3**（k=21、sketch=1000、d≤0.01）得
  **219 个全基因组簇**；base random train/test/excluded=**51017/12670/0
  完全不变、未删任何样本**，`group_ids`=99% 簇根、
  `purpose=clustered_bootstrap`、`group_key=cluster_id`——CI 按近重复簇
  相关性重采样、不把每行当独立样本。**95% purge 与 99% purge 诊断分别
  只剩 train 747/915——均为过度损失诊断、不作主方案**。配对
  （B=10,000、3-seed，66 行全部 OK、22 格）：logreg 2 显著正/6 显著负/
  14 不确定（mean Δ −0.0209216）、rf 0/1/21（+0.0041063）、xgb 4/1/17
  （+0.0157892）——原 G2 random 0/17 **不是完全稳健**，但 ANI99 grouped
  **也不支持"pLM 全面胜出"**。**time 折同口径已跑（2026-10-30 夜）**：
  `splits_genome_ani99_grouped_time`（base time 57919/2745/3023 完全不变、
  零损失）；66 行 = 39 OK / 15 SINGLE_CLASS_TEST / 12 UNAVAILABLE_CLASS_
  COUNTS（状态与原 time 一致），OK 格 logreg 1 正/5 负/7 不确定（mean Δ
  −0.0875790）、rf 2/2/9（+0.0313474）、xgb 2/1/10（+0.0645338）；对原
  genome_id bootstrap 点估计最大变动 0.0028 但 **11 格显著性翻转**（簇
  校正加宽 CI、边缘显著消失或翻转），CAZ-AVI/Kp imipenem 部分格 CI 宽为
  零（测试集簇过少的低信息格）。**不改 audit_v3/原四折/原门判/当前 time
  队列**；family 0 跨侧簇不受影响，time 队列继续（runbook §8.1c、
  LOG 2026-10-30）。
- **执行红线**：D179Y 等 **Ω-loop 变异全程剔除出训练**（proposal §2；
  Ω-loop/Ser70/SDN motif 等决定簇留给测试与案例研究）。
  **实现口径（2026-10-25 终审澄清）**：排除表按 **sequential 坐标窗口
  163–182**（`study_b_d179y_exclusion.csv`，reason 列
  `omega_loop_sequential_163_182`）实现。该窗口是文献 Ω-loop
  （Ambler 164–179）经 KPC +1 锚点（Ambler 179 ≡ 序列 178）换算后的
  **保守超集**（多含序列 179–182 四个位置，方向 fail-closed：多剔不少剔，
  D179Y 红线本体恒在窗内）。注意 sequential→Ambler 偏移**随家族不同**
  （实证 TEM 为 +2、KPC 为 +1，见 `scripts/08_ambler_map.py` 锚点记录），
  非 KPC 家族的窗内等位可能落在 Ambler Ω-loop 之外——该口径局限已在
  报告局限节注明，不影响已产出的 fail-closed 结论。
- **frozen splits 复现校验**：QSAR `gnn_01` 同款——切分**从同一输入重建第二遍**，
  与盘上文件逐项比对（npz 数组、csv、labels 文件 sha256），**任一不一致即非零
  退出 abort，不许静默继续**；校验失败同样记录进 `experiments/LOG.md`。
- 切分索引版本 = `data/processed/splits/*.json` contract（含 labels sha256、
  `unmapped_policy` 等字段）；首次冻结记录见 LOG 2026-10-15「阶段 4 非 pLM
  半区收官」与 3.6-d 重冻结条目。

## Models

### 阵容与许可状态

| 层 | 方法 | 角色 | 许可 / 状态（2026-10-10） |
|---|---|---|---|
| 传统基线 | 氨基酸 3-mer + LogReg/RF | 必须跑赢才有故事的下限 | **已跑**（pooled_kmer 重建版 `27_kmer_recon_baseline.py`：k-mer 不超 presence） |
| 规则基线 | RGI 6.0.8 + CARD 4.0.2；AMRFinderPlus 4.2.7 + DB 2026-08-07.1 | 临床现状；只在已收录变异上强 | **已跑（2026-10-31，genome_clonal 17 格、B=10,000 paired vs presence logreg）**：rgi 中位 AUROC **0.500**（0 正/17 显著负、中位 Δ −0.4695）、amrfinderplus 中位 **0.804**（0 正/10 负/7 等效、中位 Δ −0.1665）——**规则工具不敌 presence logreg 基线**（引用带 as-executed + drug-class 映射注记；LOG 2026-10-31） |
| 冻结嵌入 | ESMC-600M / ESM-2 650M 均值池化 + XGB/MLP | 主力工程方案 | **已跑**（G2 0/17 未过；family/time 补测见 LOG 10-24）；**biohub 三仓 = MIT（G0' 实测）** |
| 零样本面板 | ESMC-600M ΔLLR、ESMC-6B 量化 ΔLLR、ESM-2 650M ΔLLR、ProSST-2048（结构 token 经 ESMFold2）；GEMME 富余期可选 | RQ2；不单点依赖 ESMC | **已跑**（G3a 8/8 PASS；G3b 6B 0.758；ProSST **0.709 [0.646, 0.770]**（tied LM head）——勘误 `prosst_untied_head_2026-11-02`：旧 0.461 [0.369, 0.551] 系 checkpoint 缺 LM head 被 transformers 5.x 随机初始化，不可复现、废止）；GEMME 只查未装 |
| 微调五档 | frozen-600M+head / LoRA-600M / fullFT-300M / fullFT-600M / LoRA-6B（stretch） | RQ3 微调经济学曲线 | **已跑（LoRA-6B stretch 档：2026-11-04 决策终止，1/15 留档不作推断——G4 门判不依赖）**：random 五档 **0/39**（+ ft03 genome_clonal 救援）；**family 两格 superior**（2026-10-27，E. coli ceftazidime logreg）；time 折已收齐（2026-10-31：39 格 TOST 6/1/0/21/11——0 superior/6 equiv/1 inferior；配套 dedup95_purged_time 净化敏感性已完成）；as-executed 3-seed + TOST ±0.01 |
| 多任务 | 共享酶表示 + 每药一个序数回归头（ft03，S/R 二值） | RQ5 trade-off | **已跑**（ft03 0/19；RQ5 = **18.16%±2.42pp** 3-seed 主口径，历史双 seed 17.96%±3.4pp） |
| 可解释性 | ReLU SAE on esmc-600m 嵌入（1152 维，扩 32×、词典 ~40,960）+ integrated gradients 兜底 | RQ4；期望按 +0.005 量级管理 | **已跑（阴性）**：四档 gate 全未过；integrated gradients 兜底未跑；pooled BH 全局计数已再生（993/3099/230/218，2026-10-27），min-q 仅留历史 |
| 结构 | ESMFold2（WT 与关键变异、ProSST 结构 token）；Boltz-2 复合物相对亲和力 | 案例/机制证据线 | ESMFold2 **MIT（G0' 实测）**，4070 加载即 OOM → **移交 m3max（已跑通）**；Boltz-2 **MIT**（m3max MPS 实测 ~294 aa 端到端） |
| 生成设计 | ESM3-1.4B（`esm3-sm-open-v1`） | 阶段 9 复敏变异设计（探索性假设生成） | **G5 双轨**：探索 GO / 采纳 NO-GO；许可 = 非商用（快照 `licenses/ESM3-open.LICENSE`，衍生命名/标注限制，不作无限制商用断言），见 License notes |

### 已实测的冒烟事实（非评测结果，无 seed）

- **win4070（8G）**：ESMC-600M 峰值 2.314 GB / forward 0.047s；ESMC-300M
  1.314 GB / 0.029s；ESM-2 650M 2.524 GB / 0.20s（表征取 `last_hidden_state`，
  `pooler_output` 是随机初始化，勿用）；**ESMFold2 加载即 OOM**（峰值 7.281 GB /
  7.62 GB，6.58B 参数 fp32 ≈26.3 GB）→ 结构任务按分工移交 m3max。
- **m3max（64G 统一内存 / Metal 上限 51.8 GiB）**：ESMC-6B（fp32 6 分片 25.4 GB，
  纠正"bf16 12G"预估）MPS bf16 冒烟 = MPS 峰值 13.01 GiB driver、forward 冷 0.84s /
  热 0.39s、80 层 hidden states；ESMC-600M MPS 峰值 2.01 GiB、热 0.05s；
  **ESMFold2 MPS bf16**（官方档 num_loops=10 / steps=50，单序列无 MSA，seed=0）：
  TEM-1 264aa fold **44.9s**、pLDDT 0.9786、pTM 0.9939；KPC-2 293aa fold
  **46.3s**、pLDDT 0.9701、pTM 0.9484（两个 MPS 必补丁：外层 `autocast("mps", bf16)`
  + Kabsch `det` 升 fp32，见 `docs/setup_m3max.md`）。**mlx-community 无 ESMC 量化版**
  （0 结果，已核）。
- ESM 官方代码按 `github.com/Biohub/esm` 安装（win4070/m3max 均为 commit 43b4548 =
  esm 3.4.1.post1），smoke test 过才进下游；`esm.pretrained` 只提供 ESM3/ESMC 加载器，
  ESM-2 走 transformers。

### 嵌入缓存契约

npz 存**序列 id + 层均值池化 + sha256**；换模型/换层即换文件名，下游只读缓存。
分片按家族切、落一片同步一片（阶段 4）。

### 超参与配置（as-executed 收口）

超参搜索空间未做系统搜索：各线以固定配置单跑（配置与 provenance 见各脚本
docstring 与 `results/**/provenance*.json`）；零样本 ΔLLR 为未标定加性和分
（面板口径）；SAE 四档固定配方（dict 4,096/32,768/1,024-L1×5/×15）。原"阶段
4/5/6/8 填写"占位以此收口，不再保留待填标记。

## Rescue line（A4/B4/C4/D4/H1–H4）：协议与产物

> 本节登记救援链（二波/三波/H 线）的**方法学口径**，供 `docs/report_draft.md`
> 4.7 与附录 C 的数字溯源；逐格产物在 `results/`。**本节为增量登记，不改上文任何
> 门判**——H 线不属于 G0'–G5 决策门。

### 切分

- **`splits_early_warning/`（B4a/B4a.2 与 H3 回放）**：时间外推设计——train
  `collection_year` ≤2009（1223 基因组，纯 TEM/SHV）、test 2010–2017（392 基因组，
  纯 CTX-M），12,936 预警行（有 AST 4,773 / 无 AST 8,163）。**与主 time 折
  （≤2017|2018–2023）不是同一折**：主折 presence 饱和（中位 0.975）、本折 presence
  塌方——"没有 presence 塌方就没有救援空间"，两折方向不矛盾。
- **era-matched 家族/SHV/TEM 臂（B4-2）**：按测试期配平训练期的家族/年代/谱系
  组成，用于把"家族新颖"与"年代漂移"分离；另加 n_mut 轴作对照。
- **非 bla 前瞻（H2）**：v1 五臂 + v2 十四臂 = **22 臂**（可评价 20 臂）；
  每臂 = 靶家族基因 × 药物格 × 非 bla 域；**重采样以 genome 为单位
  （`genome_id`，B=10,000）**——与主表 ANI99 簇级重采样不是同一口径，引用不得混用。
- **谱系目录（B4b.2a/2b）**：按 BLDB 家族树 + 突变数 / 份额 / 均值贡献做**描述性
  解剖**，不产推断统计，不单独用于判据。

### 估计量

- **Δ / flip / credible_flip**：定义与报告 4.7 一致；`credible_flip = flip ∧
  reportable(ΔCI_lo>0) ∧ not train_fragile`，由同一实现产出（`verdict` 列随
  配对表落盘），**写作侧不得重算**。
- **bootstrap**：grouped paired bootstrap、**B=10,000**、测试单元按 `group_ids`
  重采样、索引对齐断言、**不重训**；3-seed mean±std 为主读数，单 seed 只作诊断。
- **reportable / train_fragile**：`reportable` = ΔCI_lo>0；`train_fragile` = 格内
  train 侧阳性数低于最小计数门（判不可信、不进 credible 计数）；两字段与 verdict
  同时落盘，禁止事后补判。

### 双条件（H2 v2）

- **`n_vec_cell`** = 该格测试侧**去重后的不同嵌入向量数**；机制闸
  `n_vec_cell == 1 ⟹ AUROC ≡ 0.500` 实现为 **fail-closed 自检**（不满足即标
  DEGENERATE、不参与可信计数），实测 69/69 零反例。
- **剂量-响应**：格内去均值 OLS（Δ ~ log2(n_vec_cell)，格内去均值吸收格级基线），
  **层内/臂内 bootstrap**给 ρ 的 CI；**cell 级 ρ 与 arm 级合并 ρ 分开报**，
  非 bla 域单列——臂级剂量-响应不得外推为"越新颖越好"。
- **阈值 (1, 2]** 为 as-executed 区间；反例（sul1 / SHV Kp-ceftazidime / oqxA）
  随表留档，不得回避。

### 路由 gate（A4.1，of record）

- **条件路由**：novelty≤t 选 presence，否则选 embedding 或 embedding+zs；不是三族 OOF 加权平均。
- **zs 否决**：仅当 OOF AUROC(embedding+zs)>AUROC(embedding) 时保留 zs 候选；相等或非有限均禁 zs。0.02 margin 只约束 t=-1 的全 embedding 哨兵，不是 zs 否决阈值。
- **DEFAULT_NO_OOF**：t=0 且禁 zs；novelty>0 仍可走 embedding，但结果标结构缺口、不可信，统计验收按失败计。它不等于实际退回 presence。
- **阈值存储**：fan/novelty 阈值存 `routing_params.jsonl`（repr 全精度），读取用
  `float_precision="round_trip"` 并入 bundle 完整性校验；**禁止从 CSV 读回阈值**
  （`t=1/7` 曾低 1 ULP 且严格不等式，导致 17 个基因组静默切错臂）。
- **判据两口径**：**fail-closed**（终值口径；缺 OOF/单类即算回退）与
  **CI 过零**（CI 不含 0 才算回退）**必须并列披露**，不得单报其一。
- **排名预算**：每格每臂容量 `ceil(10%×n)`，附 `*_tie_frac_at_cut` 披露压线并列；
  该口径仅用于**同格同容量两臂对照**，不得跨格比较。

### 预注册协议（B4-2 / TEM 新轴）

- **先冻结**：计划文件与评测代码 sha256（`*.sha256` sidecar）先写入再点火；跑后
  出**偏差清单**，零偏差也须明文写"零实质偏差"。
- **half1 面**：一半数据定臂/定方向，另一半做确认（同 cell 面、不同轴）；
  **cell-level 非独立**据此如实标注，只用基因组级重采样给 CI。
- **fail-closed 自检**：判据不满足即 FAIL / NOT_EVALUABLE，**不得改判据补跑**；
  TEM 新轴 fail-closed 15/15 全 PASS、偏差零。

### 部署回放（H3）

- **工件 parity**：`deploy_report` 与 canonical route 逐格 AUROC 比对（**tol
  1e-9**），另跑**六档漂移探针 72 项**；实测 15 项 max|Δ| = 0.00e+00、非跨机项
  worst 5.55e-17。
- **路由档**：NOVEL_DETECTED / STRUCTURAL_GAP / IN_DISTRIBUTION；结构缺口格
  **照出分但不给可信分**（进清单、不进命中率聚合、不作决策依据）。
- **canonical 现状（2026-11-08）**：`results/router_deployment_canonical/win4070_stat/` 已验收（见 LOG）。新口径为 liblinear_dual + 按格统计粒度容差，其中 0.05×SE 项是事后追认；rf 部分漂移只披露。上文 tol=1e-9、maxΔ=0 的数值属于旧 m4/lbfgs 回放，不代表新版逐位等价，也不是正式等效性检验。
- **bug 留档**：阈值读回精度 bug 与"固定 0.5 切割不报警"两个真 bug 的修复口径见
  报告 4.7.7；两处修复均入 bundle 完整性校验。

### SAE 承载归因（H4）

- 9 个救援格 × 8 档词典（dict 4096/32768 + LAST 空间）；**T1** = 家族/谱系列在
  词典轴上的显著性与 `q_within_arm`；**T2** = 探针跨档方向一致性；**T3** =
  权重×字典中心化 R² 与 top-10 latent 正贡献质量占比。
- 四档 gate 沿用原 SAE 判据——**全 NOT MET**；退化档恒 0.500 作为管道正确性信号；
  同配方不 transfer 到 LAST 空间（cos 0.621/0.258 死字典；要扫 last-space 须按
  MSE 重标 l1）。

## Statistics

- **主结果一律 3-seed mean ± std**；**Δ 效应量 + paired bootstrap（B=10,000）
  95% CI**（[2.5, 97.5] 分位；测试单元配对重采样、索引对齐断言，不重训）。
- **frozen splits 复现校验失败即 abort**，不许静默继续；失败记录进 LOG。
- **每个主实验跑全套四切分**（random / genome_clonal / family / time）——
  **as-executed deviation**：G4 五档实跑 random（+ ft03 genome_clonal 救援）
  与 **family（2026-10-27 收菜，39 格 TOST 两格 superior、其余非正向）**，
  **time 折已收齐（2026-10-31：39 格 TOST 6/1/0/21/11——0 superior/6 equiv/1 inferior；配套 dedup95_purged_time 净化敏感性已完成，
  runbook §8.1b）**——**已验收（2026-10-31）：四切分 as-executed 收口
  （random 0/39、genome_clonal 救援 0/19、family 0/8/2/6/23、time
  6/1/0/21/11）**（预注册 10-seed+TOST±0.02 vs as-executed 3-seed+TOST±0.01
  差异照旧标注）；**禁止把"所有切分都基线更强"写成结论**（random 全阴 ≠ 全切分
  基线更强——family 有两格 CI 全正的正向证据）（LOG 2026-10-26/27/28/31）。
- **指标口径**：二分类 AUROC / AUPRC / 临床阈值下 MCC；MIC 与 DMS 用 Spearman；
  预警排序用 top-k recall；选择预测（拒判）用 **risk-coverage 曲线**；校准用
  **ECE**（10 bin equal-width，区间 [0,1]，逐 bin 权重 n_b/n、项 |校准率−均概率|，
  与 `scripts/16_kmer_baseline.py::ece` 同实现；主表实测为 presence logreg 的
  `s_presence`——3-seed 均值概率，见 `results/ft_paired_delta/ece_presence_logreg.csv`）。
  配套分类指标的决策阈值 0.5 为 **diagnostic 口径**，非临床验证操作点。
- **决策门（G0'–G5）结论必落 `experiments/LOG.md`**（newest first；每条含日期、
  问题、方法、headline 数字——没有就写 N/A、commit 短 hash、产出机器署名；跨机
  并行分别署名）。
- **救援线引用纪律（2026-11-04）**：终值一律带 **canonical 出处 + fail-closed**，
  **CI 过零口径并列披露**（A4.1 canonical 7/10 vs 10/10、A4 对照 6/10 vs 9/10）；
  H3 新 canonical 已按 11-08 事后统计容差验收；旧 m4 回放须注明 lbfgs 与 rf 5.97e-3 跨机漂移，不与新版混用；
  H2 的 14 个新臂只扩检 logreg（rf/xgb 待补），**唯一非 bla 救援是 logreg 特有**；
  **不得**引用 in-sample 融合 0.7628 为泛化增益（G3b 以 6B 单打 0.7578 为准）；
  **不得**称"新颖即救援"（双条件是必要条件、非充分条件）；**不得**把 H 线写进
  任何决策门终判。
- **阴性结果如实报告，不改口径、不挑 seed**（项目人设）。

### 决策门状态（终判，2026-10-26 对齐；历史判读过程见 `experiments/LOG.md`）

| 门 | 判据（v4） | 终判 |
|---|---|---|
| G0' | MIT 权重许可确认 | **通过**（biohub 三仓公开 MIT，见下） |
| G1 | confirmed-only ≥300 基因组 + R/S≥30 + 克隆 QC | **17 PASS / 5 CASE_ONLY**（CAZ-AVI：Ec 107 / Kp 260 → CASE_ONLY） |
| G1.5 | 五数字证据（R/S、去克隆单位、top-3 ST、规则基线增量、organism 核验） | **GO**（可检测性 7/7 + 配对期望 ≈1.41M；五数字已出，克隆修正见 LOG 10-15） |
| G2 | genome_clonal 上冻结嵌入 ΔAUROC vs 最强非 pLM 基线，CI_lo > 0 | **未过（0/17，原切分）**→ 主线切研究 B（as-executed 对照 = presence 头 + pooled_kmer；**规则工具已跑（2026-10-31）**：rgi 中位 AUROC 0.500（0 正/17 显著负）、amrfinderplus 中位 0.804（0 正/10 负/7 等效），**规则工具不敌 presence logreg 基线**——G2 判定在含规则工具的完整对照下成立，**不得写成"pLM 胜出"**；**95% 敏感性 2026-10-28 已收口**：正式 = `dedup95_balanced`（15 格，logreg 0/7/8），purged/_time 仅压力测试——0/17 在 balanced 下不完全稳健，不改门判） |
| G3a | 4 个 TEM-1 assay per-assay ρ ≥ ESM2-650M 参考 − 0.02 | **PASS（8/8）**（TEM-1 四 assay，ΔSpearman +0.020~+0.056） |
| G3b | KPC-2 有益集 AUROC 显著高于 one-hot **与 WT-LR** 基线（ΔCI_lo > 0） | **未达完整预注册 PASS**：6B AUROC 0.758；**WT-LR 基线与差值 CI 已跑（2026-10-31，阴性）**——vs WT-LR（OOF 0.7372）Δ=**+0.021 [−0.140, 0.167]**，对 one-hot 两口径 ΔCI_lo 亦 ≤0，`g3b_full_prereg_pass=False`——**仍不得称完整预注册 PASS**（基线齐、判定不通过） |
| G4 | 五档经济学；预注册 = 10-seed + TOST ±0.02 | **random 五档 0/39 翻盘**（as-executed：3-seed + TOST ±0.01）+ **family 两格 superior**（2026-10-27：E. coli ceftazidime logreg，tier4 Δ=+0.1837、ft03 Δ=+0.1626，CI 全正；39 格 TOST 0/8/2/6/23）；**time 折已收齐（2026-10-31：39 格 TOST 6/1/0/21/11——0 superior/6 equiv/1 inferior；配套 dedup95_purged_time 已完成）**——整体 random 全阴、family 两格正向、time 0 superior/6 equiv/1 inferior，**已验收（2026-10-31）：四切分 as-executed 收口（random 0/39、genome_clonal 救援 0/19、family 0/8/2/6/23、time 6/1/0/21/11；预注册 10-seed+TOST±0.02 vs as-executed 3-seed+TOST±0.01）**，见 `docs/rerun_plan_2026-10-26.md`、LOG 2026-10-27/28/31 |
| G5 | ESM3 许可适配 + 资源允许 → 是否采信生成设计线 | **双轨：GO for exploratory hypothesis generation**（生成线作为低成本探索工具正式保留，可入展望/后续候选生成）；**NO-GO for validated/adopted design**（S181T 仅 `candidate, not validated`；多模型打分不替代实验） |

### 执行产物与残留待办（替代旧"待定 / 阶段 X 填写"占位）

- 主表数字均已产出：主表 1 = `results/kmer_baseline/` + `results/embed_baseline/`；
  主表 2 = `results/zero_shot_tem1_calibration/`、`results/g3b_kpc2/`、
  `results/zero_shot_full_pgym/`；主表 3 = `experiments/g4_tiers_summary.md` +
  `results/ft_paired_delta/`。报告见 `docs/report_draft.md` / `report_draft_en.md`。
- ECE 已实测（presence logreg mean ECE 0.039，`results/ft_paired_delta/`）；
  risk-coverage 曲线已于 2026-11-05 补做 descriptive 版
  （`results/risk_coverage/`：knee k=7/45.7% 覆盖、7/7 格 CI 全正、0 显著回退、
  中位 +0.270；全开 −0.042/8 回退；OOF选格历史相关ρ=−0.107）。这是旧回放的
  揭盲后格级选择，覆盖分母为重复的基因组×药物×模型记录，不是患者覆盖；不据此
  宣称已验证的工作点、临床风险或独立迁移。父来源字节已恢复，不等于全链科学认证，
  仍不入主表。学习曲线还存在跨训练比例任务组成变化，已修复聚合器并另存历史重算；
  修复输入下未重训前不作现行样本效率证据。见[派生曲线范围核查](derived_curve_scope_audit_2026-11-17.md)。
- SAE 富集检验显著计数已切换为 pooled family×latent BH 全局 FDR 口径
  （**已再生**，2026-10-27：全局显著 latent 唯一计数 993/3099/230/218，
  runbook §6 与 LOG 2026-10-27）；旧跨家族 min-q 口径仅留历史。**四档原
  gate 全未过的科学结论不变**，显著关联计数不得写成 gate 通过或临床解释。
- 本文件不预填任何未跑数字；历史"阶段 X 填写"占位已按上述现状收口。
- **救援线产物与残留（2026-11-04）**：
  - 已收口：二波/三波 family 折与跨家族复现（`results/multi_family_holdout/`、
    `results/early_warning/`、`results/rescue_lineage/`）、H2 v1/v2
    （`results/rescue_law_generalization/`、`results/rescue_law_generalization_v2/`）、
    已测模型/预算边界三臂（`results/irreducibility/`）、TEM 新轴与 B4-2 盲测
    （`results/prereg_confirm/`）、路由 of record **A4.1**（`results/router_deployment/`、
    `results/rf_canonical_v20261102/RECONCILE_REPORT.md`，fail-closed 7/10）、H4
    SAE 归因（阴性）。
  - **已验收（11-08）**：H3 win4070_stat canonical，采用新的 solver/事后统计容差；旧 m4 回放作为历史对照保留。
  - **待补**：B4a.2 ≤2015 窗 Ec/ceftazidime/rf
    一格敏感性（canonical 下 0.879→0.675、sig+→ns 的唯一跨机翻转）；LAST 空间
    SAE 需按 MSE 重标 l1 才可扫。H2 v2 十四臂 rf/xgb canonical 已于 2026-11-05
    补齐（`results/rescue_law_generalization_v2_canonical/`：28/28 not_replicated、
    可信翻盘 0、两道闸过；rf 跨机 1e-6 不成立已披露，判定稳定性以翻转 0 为准）。
  - **已关闭**：E 线（E3/E2 LoRA-MLM 自适应）、融合三方案（朴素/A2/A3）、
    **LoRA-6B（2026-11-04 终止，1/15 留档、不作推断）**；D 线封顶
    （joint ProSST-tied 3/14，未破 indep 4/14）。

## License notes

### G0' 实测（2026-10-10）：biohub 三仓均为公开 MIT 权重

对 `biohub/ESMC-300M`、`biohub/ESMC-600M`、`biohub/ESMFold2` 做 hf-mirror 匿名
`model_info` + 仓库文件清单核验（无 token、`gated=False`、`private=False`）：

- **三仓仓库内均无独立 LICENSE/COPYING 文件**；许可依据为模型卡 YAML + 官方声明：
  - 模型卡 `license`：ESMFold2 = `mit`；ESMC-300M/600M = `mit` + `other`
    （`license_link` 指向 `THIRD_PARTY_NOTICE.md`，内容是第三方依赖库许可清单，
    非权重本体条款）。
  - 官方 `github.com/Biohub/esm` README「Licenses」节原文：
    *"These models are available under the MIT license."*
- **G0' 结论：三仓权重许可 = MIT**，可用于本项目训练/微调/发布衍生权重；
  模型卡另附 Biohub Acceptable Use Policy（使用约束，非许可条款）。
- 逐仓许可快照（卡片元数据 + 文件清单 + MIT 全文 + THIRD_PARTY_NOTICE +
  本机 `~/esm/LICENSE.md` 的 md5）存 `licenses/biohub-*.LICENSE`，随仓版本化
  （现有 ESMC-300M / ESMC-600M / ESMC-6B / ESMFold2 四份）。
- 前述"ESMC 新权重需 HF gated 接受"的前提**已过时**（实测匿名可下）；
  `esm3-sm-open-v1` 非商用与 2024-12 日期戳老权重的回退线不涉及本次三仓，
  若后续引入再单独复核。
- 2024-12 老权重（非商用）仍作为 proposal 预案矩阵里的回退线：主线权重受阻时
  学术可用，衍生命名/标注约束入本文件。

### ESM3（`esm3-sm-open-v1`）非商用条款与衍生命名约束

- ESM3 仅 **1.4B（`esm3-sm-open-v1`）开放权重**，7B/98B 仅 Forge API；open 权重为
  **非商用许可**：**学术使用 + 微调 + 衍生模型明确允许**。
- **衍生约束（发布前必须执行）**：衍生模型命名需含 **"ESM"**，并按许可要求标注
  **"Built with ESM"**；衍生/分发前以仓库 LICENSE 原文为准逐条核对（**条款文本
  复核状态：核实中**——2026-10-10 已探针确认仓库匿名可下，LICENSE 全文复核与
  接受记录在阶段 2/5 完成后回写本节）。
- **企业资助需另行签约**：非商用条款意味着**任何企业资助/商业合作背景下使用
  ESM3（含阶段 9 的复敏设计模块）都需要与权利方另行签订商业许可**；本项目默认
  按学术身份执行。**G5 把关**：若资助/身份情况不适配该许可 → 直接砍阶段 9
  （非关键路径，不影响主线，proposal 预案矩阵）。
- 同类非商用回退线（2024-12 ESMC 老权重）有同样的衍生命名/标注约束，随阶段 2/5/9
  复核。

### 其余权重与数据许可状态

| 对象 | 状态 | 动作 |
|---|---|---|
| biohub ESMC-300M/600M/6B、ESMFold2 | **MIT（G0' 实测）** | 快照已在 `licenses/` |
| Boltz-2（`moritztng/boltz-2` 官方镜像） | **MIT**（proposal/literature_audit 核实） | 快照待补入 `licenses/`（阶段 7 前） |
| ESM-2 650M（facebook） | 公开权重已下；许可条款快照未入档 | 阶段 4 前补快照 |
| ProSST-2048（AI4Protein） | 公开权重已下；快照已入档但**模型卡未声明许可**（"More Information Needed"，上游代码仓待核验，见快照注记） | 已补快照（2026-10-15，m3 阶段 5）；上游许可核验后补录 |
| ESM3 `esm3-sm-open-v1` | **非商用**（快照 `licenses/ESM3-open.LICENSE` 三代并存；衍生须 "ESM" 命名 + "Built with ESM" 标注；企业/商用需另行签约——**不作无限制商用断言**） | G5 双轨结论见决策门表；升级 validated 的实验前置见 LOG 2026-10-26 G5 条 |
| CARD 4.0.2 数据 | 使用条款以 card.mcmaster.ca 官方页为准（学术使用为默认口径） | 阶段 4 前复核并入档 |
| BLDB / BV-BRC / ProteinGym / NCBI 数据 | 各源官方使用条款 | 随阶段 3/5 数据卡登记；复核节奏同上 |
