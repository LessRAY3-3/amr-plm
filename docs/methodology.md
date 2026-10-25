# Methodology

> 阶段 1 建骨架；本版 **2026-10-10** 按阶段 0–3 实测填实：只写"已经确定的事实"
> （来源：`experiments/LOG.md` 2026-10-09/10 全部条目、`data/README.md` 数据卡、
> `docs/proposal.md` v3、`docs/setup_*.md` 三机环境记录），未跑的一律标
> **待定 / 阶段 X 填写**，不写任何未执行的结果。深细节入口，README 指向本文件。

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
| 3 | CARD + RGI | CARD 数据 **4.0.2** / RGI **6.0.8**（win4070） | **已安装加载** | `~/localDB`（card.json 38 MB）；规则基线待跑（阶段 4） |
| 4 | AMRFinderPlus DB / NDARO / PointFinder | DB **2026-08-07.1**（软件 4.2.7）、NDARO 同日快照、pointfinder_db 4.1.1@44ce624 | **已下载解析** | `processed/chromosomal_mutation_catalog.csv` 1,567 行 + 报告 |
| 5 | ProteinGym（TEM-1 两个 assay） | Firnberg 2014 多药浓度梯度、Stiffler 2015 | **待阶段 5 下载与校验**（未入 sha256 manifest） | 零样本校准主面板 |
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
- 角色：临床现状规则基线，只在"已收录变异"上强；阶段 4 与 pLM 同切分正面 PK。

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

- 主面板 = **TEM-1 两个 assay**：Firnberg 2014（多药浓度梯度）、Stiffler 2015；
  扩面候选：Judge 2024 双突变、2025 饱和图谱（proposal §3）。
- G3 主判据 = TEM-1 **per-assay Spearman** 不低于 ESM2-650M 同题参考（执行时从
  ProteinGym 榜单 CSV 取精确值）；全局均线 0.414/0.507 仅作位置报告。
- **状态：待阶段 5 下载**——截至 2026-10-10 尚未入 `raw/sha256sums.txt`，下载后
  补数据卡行（来源 URL / 版本 / sha256）。

### 6. DMS 扩面与临床变异面板（2026-10-10 三件套，m4air）

- **KPC-2 定向进化集**（`scripts/10_kpc2_directed_evolution.py` → 76 行）：
  Dabos et al. *Nat Ecol Evol* 2026（doi:10.1038/s41559-025-02804-6，PMID 40739338）
  SI `MOESM1` + Source Data `MOESM4` + KPC-2 CDS（KF724506）。Supp. Table 2 是**位图
  无文本层** → Vision OCR + 人工读图转录 18 线×4 轮 61 个有数据格，脚本每次运行拿
  CDS 重校验每格（参考碱基、密码子效应、与印刷 aa 列一致）。76 行 = 61 格×新发 aa
  替换（9 个无新替换格记 `none`）；18 条轨迹；**40 个不同 mutation 字符串**
  （= 摘要 "40 different substitutions"；前体坐标去重 39）。论文内部问题按原样收录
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

- **双物种共享 9 药**（S/I/R 标注口径两侧均 ≥300）：ampicillin、
  piperacillin/tazobactam、cefotaxime、ceftazidime、ceftriaxone、aztreonam、
  meropenem、imipenem、ertapenem。
- **K. pneumoniae 专属（追加）2 药**：**cefpodoxime**、**ceftazidime/avibactam**
  ——E. coli 侧 S/I/R 标注 176 / 107（<300），K. pneumoniae 侧 723 / 760（≥300），
  主表这两药先只跑 Kp 侧。
- **"10 药"的另一口径**：按 **AST 记录数**（≥300 基因组），cefpodoxime-Ec 有
  2,956 个基因组 → 共享侧可计 **10 药**（11 药去掉 ceftazidime/avibactam，
  Ec 侧 CZA 仅 162 个 AST 基因组）。两个口径只差 cefpodoxime 一行，阶段 3 折点
  补标后以变异级标注 ≥300 统一终判。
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
  S/I/R 覆盖率低（大量行有 MIC 无表型，待折点补标）；CZA 的 E. coli n=107 偏小；
  cefpodoxime-Ec 补标后若 ≥300 即并回双物种共享侧（届时口径统一为 10+1）。
- **G1 门本身**（每药**变异级标注** ≥300 才进主表）尚未到判读时点——pilot 是样本量
  摸底，变异级标注要等 AMRFinder 基因组 calling 跑完 join 后才存在 → **G1 终判：
  阶段 3 填写**（未过线的药按 proposal 降级为案例研究）。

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

### 标签管线（基因组级 → 变异级）

确定部分：BV-BRC 基因组级 AST 下载 → assembly 下载（`04_download_assemblies.py`）
→ AMRFinderPlus（nucc）调用 bla 基因/点突变（`05_amrfinder_call.py`）→ 变异清单
`data/processed/amrfinder_variants.csv` → 与基因组级 AST join → 变异级标签
`data/processed/labels_gene_drug.csv`，实现见 **`scripts/14_build_labels.py`**
（Stage 4 step 1）：

- **样本单元** = 一个（genome, allele）**基因-基因组对**（`gene_seq_id =
  genome_id|allele`）；输出 = 每个 pair × 该基因组有 AST 记录的 G1 药一行；
  多 bla 基因按"基因-基因组对"展开并保留集合特征。
- **AST 聚合（基因组级 → pair 级）**：每条记录先取 `SIR_MAP` 标签
  （resistant→R、susceptible→S、intermediate→I；**nonsusceptible→R、
  SDD→I 为占位映射，待 methodology 签核**；空/`not defined`→无标签），SIR 为空
  再走 MIC → 折点回退；组内聚合 **any-R → R，否则 any-I → I，否则 S**；组内
  出现 >1 个不同标签 → `conflict_flag=True`（计数入运行日志）；无可解析标签的组
  丢弃并计数。
- **折点**：脚本内置 Enterobacterales **占位折点表**（CLSI-M100 风格数值，
  两物种共用），**版本/采纳待 methodology 签核**，可用 `--breakpoints
  {drug: [s_max, r_min]}` 覆盖；MIC 按报告原样比较（`<=`/`>` 删失号不重解释）。
- **家族标注**：从 allele 名解析 CTX-M / TEM / SHV / KPC / OXA，解析不出 → OTHER。
- **待定**：`amrfinder_variants.csv` 依赖基因组 calling 跑完（阶段 4 前）；正式
  折点版本与冲突处理规则、各类别样本量统计表 → **阶段 3/4 填写**（入
  `data/README.md` 数据卡）。

## Splits

四套切分全部冻结、版本化，每个主实验跑全套四切分（AGENTS.md 统计规矩）；
生成与自校验实现见 **`scripts/15_make_splits.py`**（Stage 4 step 2，索引产出
待阶段 4 首次生成）。

| 切分 | 定义（脚本实现口径） | 目的 |
|---|---|---|
| random | pair 级 80/20：seeded shuffle（`RANDOM_SEED=42`），test = ceil(0.2×n) | 对照诊断，暴露文献随机切分虚高 |
| mmseqs2_40 | pair 级整簇划分：`mmseqs2 easy-linclust --min-seq-id 0.4 --cov-mode 1 -c 0.8`（gene FASTA，header = `gene_seq_id`），**贪心最大簇优先**填满 20% test 桶，簇不跨 train/test | 诚实泛化：新同源家族 |
| family | train = TEM + SHV，test = CTX-M，**其余家族整对排除** | 极限泛化（新家族） |
| time | **`collection_year` ≤2023 train、2024–2026 test**，缺失/窗外年份排除出该切分 | 模拟真实耐药监测预警 |

- **切分单元**：**基因-基因组对**（`gene_seq_id`）——同一 pair 的所有药行落
  同一侧（防跨药行泄漏）；索引输出 `{split}.npz`（train/test/excluded 行号 +
  `labels_sha256` 完整性字段）+ `{split}.csv` 对照表。
- **any-R 标签协调规则**：基因组×药标签 = 该基因组该药全部实测记录聚合——
  **任一条 R 即判 R**（any-R；pilot 的 R% 即按此口径：≥1 R 基因组 / ≥1 S/I/R
  基因组）；pair 级再按上节 any-R → any-I → S 聚合。MIC → S/I/R 的折点判定
  （CLSI/EUCAST）、折点版本与冲突处理 → **待签核（阶段 3/4 填写）**并入数据卡。
- **时间切分字段纪律**：只用采样时间（`collection_year`/`collection_date`）；
  `genome_amr.date_inserted` 是入库时间，**不参与切分**，避免用"未来才入库"的记录
  泄漏。
- **去重与建簇参数**（AGENTS.md 数据工程规范 1，入数据卡）：
  **95% 一致性去近重复**（训练用）+ **40% 一致性建簇**（切分用），工具 = MMseqs2
  linclust（m3max / win4070 已装同版 18.8cc5c）。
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
- 索引版本号与首次生成记录 → **待阶段 4 填写**（随数据卡发布）。

## Models

### 阵容与许可状态

| 层 | 方法 | 角色 | 许可 / 状态（2026-10-10） |
|---|---|---|---|
| 传统基线 | 氨基酸 3-mer + LogReg/RF | 必须跑赢才有故事的下限 | 基线脚本已就位（`scripts/16_kmer_baseline.py`），待阶段 4 跑 |
| 规则基线 | RGI 6.0.8 + CARD 4.0.2；AMRFinderPlus 4.2.7 + DB 2026-08-07.1 | 临床现状；只在已收录变异上强 | 均已装（win4070 / m3max），待同切分评测（阶段 4） |
| 冻结嵌入 | ESMC-600M / ESM-2 650M 均值池化 + XGB/MLP | 主力工程方案 | 权重已下、smoke 通过；**biohub 三仓 = MIT（G0' 实测）**；ESM-2 许可快照待补 |
| 零样本面板 | ESMC-600M ΔLLR、ESMC-6B 量化 ΔLLR、ESM-2 650M ΔLLR、ProSST-2048（结构 token 经 ESMFold2）；GEMME 富余期可选 | RQ2；不单点依赖 ESMC | ESMC/ESM-2 已下；**ProSST-2048（AI4Protein）公开**、加载 smoke 通过；GEMME 只查未装；面板评测待阶段 5 |
| 微调五档 | frozen-600M+head / LoRA-600M / fullFT-300M / fullFT-600M / LoRA-6B（stretch） | RQ3 微调经济学曲线 | **G2 出来前不启动微调**（调度红线）；超参搜索空间待阶段 6 填写 |
| 多任务 | 共享酶表示 + 每药一个序数回归头（MIC 分级） | RQ5 trade-off | 待阶段 6 |
| 可解释性 | ReLU SAE on esmc-600m 嵌入（1152 维，扩 32×、词典 ~40,960）+ integrated gradients 兜底 | RQ4；期望按 +0.005 量级管理 | 待阶段 8 |
| 结构 | ESMFold2（WT 与关键变异、ProSST 结构 token）；Boltz-2 复合物相对亲和力 | 案例/机制证据线 | ESMFold2 **MIT（G0' 实测）**，4070 加载即 OOM → **移交 m3max（已跑通）**；Boltz-2 **MIT**（m3max MPS 实测 ~294 aa 端到端） |
| 生成设计 | ESM3-1.4B（`esm3-sm-open-v1`） | 阶段 9 复敏变异设计 | **非商用许可，核实中**（匿名可下已探针；条款复核 + G5 把关，见 License notes） |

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

### 待定项

超参搜索空间（3-mer / XGB / MLP / LoRA / fullFT）、零样本面板的温度与 ΔLLR 归一化、
SAE 训练超参 → **阶段 4/5/6/8 填写**。

## Statistics

- **主结果一律 3-seed mean ± std**；**Δ 效应量 + paired bootstrap（B=10,000）
  95% CI**（[2.5, 97.5] 分位；测试单元配对重采样、索引对齐断言，不重训）。
- **frozen splits 复现校验失败即 abort**，不许静默继续；失败记录进 LOG。
- **每个主实验跑全套四切分**（random / 40% 簇 / 家族外推 / 时间）。
- **指标口径**：二分类 AUROC / AUPRC / 临床阈值下 MCC；MIC 与 DMS 用 Spearman；
  预警排序用 top-k recall；选择预测（拒判）用 **risk-coverage 曲线**；校准用
  **ECE**（10 bin equal-width，区间 [0,1]，逐 bin 权重 n_b/n、项 |校准率−均概率|，
  与 `scripts/16_kmer_baseline.py::ece` 同实现；主表实测为 presence logreg 的
  `s_presence`——3-seed 均值概率，见 `results/ft_paired_delta/ece_presence_logreg.csv`）。
  配套分类指标的决策阈值 0.5 为 **diagnostic 口径**，非临床验证操作点。
- **决策门（G0'–G5）结论必落 `experiments/LOG.md`**（newest first；每条含日期、
  问题、方法、headline 数字——没有就写 N/A、commit 短 hash、产出机器署名；跨机
  并行分别署名）。
- **阴性结果如实报告，不改口径、不挑 seed**（项目人设）。

### 决策门状态（截至 2026-10-10）

| 门 | 判据 | 状态 |
|---|---|---|
| G0' | MIT 权重许可确认 | **通过**（biohub 三仓公开 MIT，见下） |
| G1 | 每药变异级标注 ≥300 | pilot 样本量证据已出（388k 行）；**变异级终判待阶段 3** |
| G1.5 | 染色体突变数据量/质量达标 | **GO**（7/7 可检测 + p=0.2 期望 ≈1.41M ≥ 10,000） |
| G2 | 冻结嵌入同源切分 AUROC ≥0.75 | 待阶段 4（出此前不启动微调） |
| G3 | TEM-1 per-assay ρ 达 ESM2-650M 同题参考 | 待阶段 5 |
| G4 | LoRA-600M 增益 ≥0.02 AUROC | 待阶段 6 |
| G5 | ESM3 许可适配 + 资源允许 | 待阶段 9（许可核实中） |

### 待定 / 阶段 X 填写

主表 1（诚实基准矩阵）、主表 2（零样本面板）、主表 3（微调经济学）的全部数字 →
**阶段 4/5/6 填写**；ECE 与 risk-coverage 实测曲线 → 阶段 4/5；SAE 富集检验 p 值 →
阶段 8。本文件不预填任何未跑数字。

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
| ESM3 `esm3-sm-open-v1` | 非商用，**核实中** | 阶段 2/5 复核 LICENSE 原文 + 接受记录；G5 把关 |
| CARD 4.0.2 数据 | 使用条款以 card.mcmaster.ca 官方页为准（学术使用为默认口径） | 阶段 4 前复核并入档 |
| BLDB / BV-BRC / ProteinGym / NCBI 数据 | 各源官方使用条款 | 随阶段 3/5 数据卡登记；复核节奏同上 |
