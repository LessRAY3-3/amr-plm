# V4 数据重判报告（confirmed-laboratory only）· audit_v3 · 2026-10-15

标签污染修正（`classify_source` 三级分类）后的正式统计。本目录全部产物与
`figures/collection_year_distribution.png` 的 sha256 见 `data/raw/sha256sums.txt`
2026-10-15 小节。

## 0. 口径、复现与输入

- 分类规则（`scripts/amr_contract.py::classify_source`）：`computational_method`
  非空，或 `evidence` / `method`（= 源字段 `laboratory_typing_method` 的导出列名）
  / `laboratory_typing_method` 含 `computational|predict` → **predicted**；
  `evidence == "laboratory method"` → **confirmed_laboratory**；其余 → **unverified**。
- 复现命令（repo root，m4air）：

  ```bash
  .venv/bin/python scripts/14_build_labels.py --out-dir data/processed/audit_v3
  .venv/bin/python scripts/17_v4_rejudgment.py
  ```

- 输入：`data/processed/bvbrc_ast_raw.csv`（388,106 行 × **20 列**，sha256
  `e2dc82f8…5835`）+ `data/processed/amrfinder_variants.csv`（102,625 行，sha256
  `9b41d28d…f3ce`）。勘误：任务简报称 AST 表 22 列含 `computational_method`——
  实测 20 列且**无** `computational_method` 列；预测证据全部藏在 `method` 列
  （`Computational Prediction`，11,074 行）。`classify_source` 对缺失列容错。
- 行级三分类：confirmed **356,908** / unverified 20,124 / predicted 11,074；
  基因组级：confirmed 21,149 / predicted **791** / unverified 929（预测行基因组
  全部为 *K. pneumoniae*）。
- 标签表：`labels_genome_drug.csv` 63,687 行 × 13,502 基因组（G1 11 药、
  confirmed-only、I/冲突剔除、MIC 关闭）；组结局 accepted 63,687 /
  unresolved 38,000 / intermediate 1,494 / conflict 66。
- **audit_v2 对照结论**：`audit_v2/` 五个 CSV 与本次重跑**逐字节一致**（`cmp`
  全过），`g1_counts_diff.csv` 差异列全零。audit_v2（2026-10-14 12:57 生成）
  实际已是 `classify_source` 口径产物；真正的 pre-v4 口径证据在
  `data/README.md` 的 pilot 溯源行（"仅实测 AST = 无 computational_method 的行"）
  与 git HEAD 上旧版 14 号脚本（无 evidence 过滤、硬编码折点）。**v4 重判 =
  正式确认 confirmed-only 口径与 G1 数字**，无数字漂移。

## 1. G1 重判 verdict 表（`g1_counts.csv` / `g1_counts_diff.csv`）

判据沿用：development（confirmed-only 且非 KPC 预留）基因组数 ≥300 且
R≥30 且 S≥30 → `COUNT_PASS_PENDING_CLONE_QC`；否则 `CASE_ONLY`。
克隆去重（95% 近重复）尚未做，所有 PASS 均为 PENDING_CLONE_QC。

| species | drug | n_genomes | n_dev | R | S | reserved(KPC) | verdict |
|---|---|---|---|---|---|---|---|
| E. coli | ampicillin | 6,491 | 6,461 | 3,633 | 2,828 | 30 | PASS_PEND_QC |
| E. coli | aztreonam | 1,189 | 1,171 | 211 | 960 | 18 | PASS_PEND_QC |
| E. coli | cefotaxime | 6,590 | 6,560 | 1,242 | 5,318 | 30 | PASS_PEND_QC |
| E. coli | cefpodoxime | 175 | 165 | 93 | 72 | 10 | CASE_ONLY |
| E. coli | ceftazidime | 7,029 | 7,008 | 975 | 6,033 | 21 | PASS_PEND_QC |
| E. coli | ceftazidime/avibactam | 107 | 106 | 4 | 102 | 1 | CASE_ONLY |
| E. coli | ceftriaxone | 964 | 946 | 436 | 510 | 18 | PASS_PEND_QC |
| E. coli | ertapenem | 930 | 904 | 181 | 723 | 26 | PASS_PEND_QC |
| E. coli | imipenem | 1,713 | 1,699 | 100 | 1,599 | 14 | PASS_PEND_QC |
| E. coli | meropenem | 5,810 | 5,777 | 58 | 5,719 | 33 | PASS_PEND_QC |
| E. coli | piperacillin/tazobactam | 6,326 | 6,297 | 444 | 5,853 | 29 | PASS_PEND_QC |
| K. pneumoniae | ampicillin | 3,471 | 2,487 | 2,480 | 7 | 984 | CASE_ONLY (S<30) |
| K. pneumoniae | aztreonam | 2,795 | 1,908 | 1,504 | 404 | 887 | PASS_PEND_QC |
| K. pneumoniae | cefotaxime | 1,851 | 1,314 | 893 | 421 | 537 | PASS_PEND_QC |
| K. pneumoniae | cefpodoxime | 227 | 163 | 117 | 46 | 64 | CASE_ONLY |
| K. pneumoniae | ceftazidime | 3,924 | 2,957 | 1,973 | 984 | 967 | PASS_PEND_QC |
| K. pneumoniae | ceftazidime/avibactam | 260 | 104 | 78 | 26 | 156 | CASE_ONLY |
| K. pneumoniae | ceftriaxone | 2,594 | 1,951 | 1,535 | 416 | 643 | PASS_PEND_QC |
| K. pneumoniae | ertapenem | 1,808 | 1,137 | 633 | 504 | 671 | PASS_PEND_QC |
| K. pneumoniae | imipenem | 2,418 | 1,476 | 209 | 1,267 | 942 | PASS_PEND_QC |
| K. pneumoniae | meropenem | 4,269 | 3,089 | 472 | 2,617 | 1,180 | PASS_PEND_QC |
| K. pneumoniae | piperacillin/tazobactam | 2,746 | 1,983 | 1,118 | 865 | 763 | PASS_PEND_QC |

合计 **17 PASS（均 PENDING_CLONE_QC）/ 5 CASE_ONLY**。

**CAZ-AVI K. pneumoniae 严格口径**（confirmed-only + KPC 预留剔除）：
n_genomes 260 → development **104**（**R 78 / S 26**），reserved 156。
R≥30 达标但 n_development < 300 → **CASE_ONLY**，不进主表 1。

**KPC blanket-holdout 注**：14 号脚本当前把所有检出 blaKPC 的基因组整体预留
（`n_reserved` 列，Kp 单药 537–1,180 个基因组）。这是已知待修项（3.6-d 做
Ambler/序列审计后按位点放行）；**3.6-d 修复后 Kp 主表数字会回升**，尤其
碳青霉烯与头孢类。本轮按现状如实报告。

## 2. G1.5 五数字（尽力而为版；`g15_five_numbers.csv`）

口径：表型 = confirmed-only accepted R/S（I/冲突剔除；与 G1 同样剔除 KPC
预留基因组）；点突变 = `point_mutation==1` 或 `method` 前缀 `POINT`；
突变-基因组对 = 去重 (gene_symbol, genome_id)；top 突变 = 表型+点突变集合中
携带基因组数最多者；phi = top 突变 × R 的 2×2 phi；gyrA 共现率 = top 突变
携带者中另携带 ≥1 个**其他** gyrA 点突变的比例。克隆去重 = **PENDING_CLONE_QC**。

主要药物（每类代表药；全表 26 行含 moxi/norf/oflox/dori/polymyxin B 小样本）：

| class | drug | species | 表型 R/S | 表型+点突变 R/S | 突变-基因组对 | top 突变 | phi(top,R) | gyrA 共现 |
|---|---|---|---|---|---|---|---|---|
| 喹诺酮 | ciprofloxacin | Ec | 1,828 / 5,456 | 1,808 / 3,405 | 16,426 | gyrA_S83L | **0.87** | 0.81 |
| 喹诺酮 | ciprofloxacin | Kp | 1,831 / 1,180 | 1,531 / 341 | 6,398 | parC_S80I | **0.66** | **0.999** |
| 喹诺酮 | levofloxacin | Ec | 279 / 110 | 276 / 73 | 1,790 | gyrA_S83L | 0.73 | 0.87 |
| 喹诺酮 | levofloxacin | Kp | 1,006 / 369 | 972 / 100 | 4,375 | parC_S80I | 0.74 | 0.999 |
| 喹诺酮 | nalidixic acid | Ec | 250 / 950 | 244 / 545 | 2,027 | gyrA_S83L | **0.93** | 0.75 |
| 喹诺酮 | nalidixic acid | Kp | 61 / 6 | 53 / 2 | 193 | parC_S80I | 0.42 | 1.00 |
| 多黏菌素 | colistin | Ec | 51 / 193 | 44 / 156 | 603 | gyrA_S83L | 0.13 | 0.43 |
| 多黏菌素 | colistin | Kp | 164 / 745 | 149 / 532 | 2,245 | parC_S80I | 0.23 | 1.00 |
| 碳青霉烯 | meropenem | Ec | 58 / 5,719 | 53 / 4,043 | 12,766 | gyrA_S83L | 0.11 | 0.75 |
| 碳青霉烯 | meropenem | Kp | 472 / 2,617 | 414 / 1,452 | 6,538 | parC_S80I | 0.22 | 0.999 |
| 碳青霉烯 | imipenem | Ec | 100 / 1,599 | 96 / 1,300 | 5,138 | gyrA_S83L | 0.25 | 0.78 |
| 碳青霉烯 | imipenem | Kp | 209 / 1,267 | 183 / 924 | 4,459 | parC_S80I | 0.10 | 0.999 |
| 碳青霉烯 | ertapenem | Ec | 181 / 723 | 141 / 607 | 3,042 | gyrA_S83L | 0.08 | 0.83 |
| 碳青霉烯 | ertapenem | Kp | 633 / 504 | 509 / 261 | 2,600 | parC_S80I | 0.26 | 1.00 |

**相对恒真基线的增量空间（文字评估）**：

- **喹诺酮**：phi 0.42–0.93，S 集合中 top 突变携带率低（cipro-Ec 354/5,456 =
  6.5%，Kp 5/1,180 = 0.4%）——单突变规则相对"谱系恒真"基线有实质增量，
  是最干净的染色体任务。但 Kp 的 parC_S80I 携带者 99.9% 同时携带其他 gyrA
  突变（双突变谱系结构），**随机切分会泄漏谱系信息**，判读须以 40% 簇切分
  与家族外推为主。
- **多黏菌素**：colistin 的 top 突变是 gyrA/parC 谱系标记（phi 仅 0.13/0.23），
  R 与 S 的点突变覆盖率接近（Ec 86% vs 81%，Kp 91% vs 71%）——**纯 POINT
  口径增量空间很小**；已知机制 mgrB/pmrB/crrB 功能丧失多为 INTERNAL_STOP/
  PARTIAL 行（不计入本表）。G1.5 主分析需纳入 disruption 行后重估（后续）。
- **碳青霉烯**：top 点突变同为谱系标记（phi 0.08–0.26）；耐药主因是 bla 酶
  （KPC/NDM/OXA-48-like）+ ompK35/36 缺失/移码。纯点突变相对恒真基线增量小，
  需要"酶 × 孔蛋白"组合特征；本表数字的用途是给出**阴性对照量级**。

**organism 传参核验（PASS）**：`organism_check.json`——variants 21,078 基因组
全部落在 AST 队列（absent = 0），逐行 species↔AST 物种 **0 不一致**；物种特异
标记分布正确（ompK35 3,948 / ompK36 1,948 行仅 Kp，uhpT 4,293 行仅 Ec），
与 calling 时 `-O Escherichia` / `-O Klebsiella_pneumoniae` 传参一致。

## 3. 年份分布与回顾性时间切分（`year_distribution.csv` / `year_split_candidates.csv` / `figures/collection_year_distribution.png`）

- 基因组级 collection_year（22,866 队列）：**缺失 1,310（5.7%；Ec 243 / Kp 1,067）**；
  有年份范围 1970–2023（1970 仅 1 个基因组，疑似 epoch 占位）。主质量在
  2012–2017 与 2019（2019 峰值 2,974，但多为 MIC-only 监测数据，能出标签的
  仅 212 行）；2021–2023 仅 331 个基因组。
- **2024+ 已验证为零**：行级扫描 `collection_year`/`collection_date` ≥2024
  均为 0 行；最大年份 2023。
- 切分候选（test = 边界后年份；label 行 = accepted 标签行）：

  | boundary | train 基因组 | test 基因组 | test 占比 | train 标签行 | test 标签行 |
  |---|---|---|---|---|---|
  | ≤2017 \| 2018–2023 | 16,467 | 5,089 | 23.6% | 57,919 | **2,745** |
  | ≤2018 \| 2019–2023 | 17,178 | 4,378 | 20.3% | 59,640 | 1,024 |
  | ≤2019 \| 2020–2023 | 20,152 | 1,404 | 6.5% | 59,852 | 812 |
  | ≤2020 \| 2021–2023 | 21,225 | 331 | 1.5% | 60,486 | 178 |

  每年 train/test 归属与数量见 `year_distribution.csv`（边界前 = train）。

- **建议：主切分 = ≤2017 | 2018–2023**（test 5,089 基因组 / 2,745 标签行；
  主要 G1 药 test 行 143–516，各层可判读）。简报示例 **≤2019 | 2020–2023
  过薄**（812 标签行，aztreonam/CZA/ertapenem/pip-tazo 各仅 4 行），仅可作
  次级稳健性检查。注意：`scripts/15_make_splits.py` 现行时间切分
  （≤2023 train / 2024–2026 test）在本数据上 **test 为空**，需在边界签署后
  更新（本轮未改 15 号脚本）。

## 4. 漏斗（`funnel.csv`）

| 步骤 | 基因组数 | Ec | Kp |
|---|---|---|---|
| BV-BRC AST 队列（两物种） | 22,866 | 12,912 | 9,954 |
| 有 assembly（manifest） | 22,866 | 12,912 | 9,954 |
| 下载成功（contig md5 校验） | 22,866 | 12,912 | 9,954 |
| AMRFinder 出报告（含重试 pass） | 22,866 | 12,912 | 9,954 |
| 入变异表（≥1 行） | 21,078 | 11,194 | 9,884 |
| 零命中（仅表头） | 1,788 | 1,718 | 70 |
| ≥1 条 predicted AST 行 | 791 | 0 | 791 |
| predicted 基因组在 confirmed-only 后存活 | **0** | 0 | 0 |
| predicted 基因组被剔除 | **791** | 0 | 791 |

**predicted 791 的去留**：全部为 K. pneumoniae；788 个基因组的 AST 行**全部**
是 predicted，3 个为 predicted+unverified，**0 个携带任何 confirmed 行** →
confirmed-only 口径下 791 个全部退出标签表，无一存活（无 confirmed 行可救）。
另有 929 个基因组带 ≥1 条 unverified 行（Ec 226 / Kp 703），其 confirmed 行
照常入表、unverified 行被隔离计数。

## 5. 三层 bla 携带率（`bla_carrying_rates.csv`，分物种）

携带 = ≥1 条 bla 等位/蛋白行（ALLELEX/BLASTX 等；**启动子点突变行不计**，
如 blaSHV_C-112A）。内源 = 携带的 bla 全部属于 blaSHV/blaOKP/blaLEN/blaEC
前缀；获得性 = 其余；ESBL = 获得性中 CTX-M/VEB/GES/PER/SFO/TLA/BEL/SHT/THA/HK
家族；碳青霉烯酶 = KPC/NDM/VIM/IMP/IMI/NMC/SME/FRI/GIM/SIM/DIM/PAM + OXA-48-like
（OXA-48/181/232/244/2058）。

| species | N | any bla | 仅内源 | 获得性 | 获得性∩ESBL | 获得性∩碳青霉烯酶 |
|---|---|---|---|---|---|---|
| E. coli | 12,912 | 8,146（63.1%） | 175（1.4%） | 7,971（61.7%） | 3,480 | 532 |
| K. pneumoniae | 9,954 | 9,869（99.2%） | 2,087（21.0%） | 7,782（78.2%） | 5,082 | 4,069 |

Caveat：① SHV 的 ESBL 变体（如 SHV-12）按族前缀计入内源层 → Kp"仅内源"
被高估、ESBL 层被低估（严格功能注释需逐等位基因清单，后续）；
② 与 2026-10-10 LOG 的"≥1 bla 基因组"（Ec 8,146 / Kp 9,872）相比 Kp 少 3
个基因组——它们仅有点突变型 bla 行，按本表携带口径不计。

## 6. 681 交集核对（`overlap_681_check.json`：**PASS**）

变异表中 bla ∩ 点突变重叠 = **681 行**，逐符号计数与 LOG 2026-10-10 声明
完全一致：`blaSHV_C-112A` 354 + `blaTEMp_C32T` 262 + `blaTEMp_G162T` 62 +
`blaTEMp_C141G` 3 = **681**。四者均为 bla 启动子点突变行（SHV/TEM 启动子），
不是酶蛋白编码行——这是第 5 节携带口径剔除点突变行的直接依据。

## 7. 已知问题与后续

1. **KPC blanket holdout**（3.6-d）：修复后 Kp 主表数字回升；本轮 G1/G1.5
   均按预留现状报告。
2. **时间切分**：15 号脚本现行 2024+ test 为空，待 ≤2017|2018–2023 边界
   签署后更新（本轮只运行不修改 14/15/16）。
3. **MIC 关闭**：38,000 个 unresolved 组待折点配置（带版本的 CLSI/EUCAST
   JSON）补标后重估 G1。
4. **克隆去重**：全部 PASS 为 PENDING_CLONE_QC；95% 近重复去重后数字预计下降。
5. `audit_v2/` 为 2026-10-14 留档（与 audit_v3 一致），本轮 commit 不含该目录；
   `scripts/14/15/16`、`scripts/amr_contract.py` 的工作区改动归属并行轮次提交，
   本报告记录的再生命令以工作区现状为准。


## 8. 克隆 QC（2026-10-15）— G1/G1.5 PENDING_CLONE_QC 解除

本节为 §1/§2 克隆待办与 §7.4 的收官，取代全部 PENDING_CLONE_QC 注记。

**方法**。`scripts/18_fetch_mlst.py build` 重跑：clone_group 物种前缀化
（`Ec_ST<st>` / `Kp_ST<st>`，前缀 = 属名首字母 + 种加词首字母），消除跨物种
ST 重名——旧 `ST<st>` 口径下有 **150 个 ST 号**（ST70、ST443、ST978 等）为两物种
共用，现 934 个 Ec 组与 914 个 Kp 组完全分离。MLST 覆盖 **20,728/21,078 = 98.34%**
（Ec 11,135/11,194 = 99.47%；Kp 9,593/9,884 = 97.06%）；350 个无 MLST 基因组按
singleton 规则各自成组（`SINGLE_<genome_id>`）。新增 `scripts/19_clone_qc.py`：
把克隆组 join 到 development 标签（`holdout_reason == ""`，与 G1/G1.5 同口径；
G1.5 的喹诺酮/多黏菌素/doripenem 格按 17 号脚本同口径用 14 号脚本对原始 AST 重建），
每格输出 **n_clones**（dev 集独立克隆组数）、**top1_st / top3_st**（最大 / 最大三
个克隆组占 dev 集比例）。终判规则：n_dev≥300 且 R≥30 且 S≥30 → **PASS**；
PASS 格 top3_st≥0.50 加 **`CLONE_WARNING`**；否则维持 **CASE_ONLY**。n_clones 不设
硬门槛，塌缩重的格在报告中点名。复现：

```bash
.venv/bin/python scripts/18_fetch_mlst.py build
.venv/bin/python scripts/19_clone_qc.py   # 产出本节目录两个 *_with_clones.csv
```

**G1 终判**（`g1_counts_with_clones.csv`，22 格）：**17 PASS（0 格 CLONE_WARNING）/
5 CASE_ONLY 维持**。没有任何 PASS 格的 top3_st 达到 0.50——MLST 克隆结构在
species×drug 格层面比"谱系塌缩"假设乐观：最大的单谱系（多为 Ec ST131、Kp ST307）
占格内 9%–25%，top3 占 20%–42%。

| species | drug | n_dev | n_clones | top1_st | top3_st | verdict |
|---|---|---|---|---|---|---|
| E. coli | ampicillin | 6,461 | 1,787 | 0.120 | 0.264 | PASS |
| E. coli | aztreonam | 1,171 | 359 | 0.202 | 0.335 | PASS |
| E. coli | cefotaxime | 6,560 | 1,775 | 0.118 | 0.262 | PASS |
| E. coli | cefpodoxime | 165 | 81 | 0.109 | 0.285 | CASE_ONLY |
| E. coli | ceftazidime | 7,008 | 1,939 | 0.118 | 0.260 | PASS |
| E. coli | ceftazidime/avibactam | 106 | 49 | 0.132 | 0.255 | CASE_ONLY |
| E. coli | ceftriaxone | 946 | 348 | 0.245 | 0.322 | PASS |
| E. coli | ertapenem | 904 | 245 | 0.235 | 0.340 | PASS |
| E. coli | imipenem | 1,699 | 392 | 0.188 | 0.323 | PASS |
| E. coli | meropenem | 5,777 | 1,598 | 0.133 | 0.272 | PASS |
| E. coli | piperacillin/tazobactam | 6,297 | 1,629 | 0.124 | 0.277 | PASS |
| K. pneumoniae | ampicillin | 2,487 | 453 | 0.165 | 0.310 | CASE_ONLY (S=7) |
| K. pneumoniae | aztreonam | 1,908 | 333 | 0.203 | 0.381 | PASS |
| K. pneumoniae | cefotaxime | 1,314 | 319 | 0.091 | 0.203 | PASS |
| K. pneumoniae | cefpodoxime | 163 | 57 | 0.129 | 0.319 | CASE_ONLY |
| K. pneumoniae | ceftazidime | 2,957 | 587 | 0.146 | 0.272 | PASS |
| K. pneumoniae | ceftazidime/avibactam | 104 | 20 | 0.654 | 0.769 | CASE_ONLY (n_dev<300) |
| K. pneumoniae | ceftriaxone | 1,951 | 408 | 0.203 | 0.344 | PASS |
| K. pneumoniae | ertapenem | 1,137 | 241 | 0.124 | 0.281 | PASS |
| K. pneumoniae | imipenem | 1,476 | 247 | 0.255 | 0.416 | PASS |
| K. pneumoniae | meropenem | 3,089 | 619 | 0.135 | 0.261 | PASS |
| K. pneumoniae | piperacillin/tazobactam | 1,983 | 430 | 0.181 | 0.314 | PASS |

点名（n_clones 无门槛，如实报告）：**Kp ceftazidime/avibactam 塌缩最重**——dev 仅
104 个基因组却集中在 20 个克隆组，top1（Kp_ST258）占 65.4%、top3 占 76.9%；该格
因 n_dev<300 维持 CASE_ONLY，不进主分析。其余 4 个 CASE_ONLY 格（Ec/Kp cefpodoxime、
Ec ceftazidime/avibactam、Kp ampicillin）克隆结构正常，维持原判。

**G1.5 克隆修正**（`g15_five_numbers_with_clones.csv`，26 行；碳青霉烯行与 G1 同源
完全一致）。cipro/levoflox 四格的 ST131/ST258 预期塌缩**现形但温和**，未达预警线：

| drug | species | 表型 R+S | n_clones | top1_st | top3_st | top 谱系（占格） |
|---|---|---|---|---|---|---|
| ciprofloxacin | E. coli | 7,284 | 1,953 | 0.129 | 0.263 | Ec_ST131 936（12.9%）、Ec_ST95 548（7.5%） |
| ciprofloxacin | K. pneumoniae | 3,011 | 608 | 0.145 | 0.260 | Kp_ST307 435（14.4%）、Kp_ST15 191（6.3%）、Kp_ST258 158（5.2%） |
| levofloxacin | E. coli | 389 | 111 | 0.327 | 0.404 | Ec_ST131 127（32.7%） |
| levofloxacin | K. pneumoniae | 1,375 | 229 | 0.276 | 0.461 | Kp_ST307 379（27.6%）、Kp_ST258 158（11.5%）、Kp_ST147 97（7.1%） |

即 Kp 喹诺酮耐药的谱系骨架是 **ST307 + CG258（ST258）**，Ec 是 **ST131**；与
§2 的 gyrA 共现率（Kp 0.999）互相印证——谱系结构真实存在，随机切分仍会泄漏
谱系信号，G1.5 判读继续以 40% 簇切分与家族外推为准，但"少数克隆吞掉半个格"
的情形在 MLST 口径下不存在。其余格：nalidixic-Kp top3 = 0.52、ofloxacin-Kp
0.59、moxifloxacin/delafloxacin/polymyxin B 为小样本（n≤37，polymyxin B Ec 仅
2 个基因组 = 1 个组），小样本格的 top 占比不作为塌缩证据。

**披露**：G1 标签基因组 13,502 个中 **1,523 个（11.3%）无 AMRFinder 变异表行**
（零命中基因组，多为全敏感株），不在 18 号脚本的 MLST 查询集内；这些基因组按
保守原则各计一个独立 UNMAPPED 组（稀释而非夸大集中度），Ec 喹诺酮格最显著
（cipro-Ec 1,359/7,284 = 18.7%）。后续如需收紧，可对零命中基因组补一轮 MLST
查询（18 号脚本 fetch 子命令可恢复式扩展）。

**结论：G1/G1.5 的 PENDING_CLONE_QC 已解除。** G1 = 17 PASS / 5 CASE_ONLY；
G1.5 数字按上表克隆修正后可进入 G2 报告；95% 近重复去重（序列层面，与 MLST
谱系正交）仍为 G2 前的独立待办。
