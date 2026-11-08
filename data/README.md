# Data

数据卡骨架（阶段 1）。本文件是全部数据资产的索引与溯源规范；
详细方法见 [docs/methodology.md](../docs/methodology.md) 的 Data 节。

## 2026-11-09补充：精确重复隔离与重新拟合

`exact_sequence_groups_v1.csv`覆盖13,502个有标签genome，字段为genome_id和规范化组装内容SHA；同名JSON钉住注册表、原标签及完整历史指纹SHA。来自前轮逐文件核验，不改变BioSample身份。新split构造和默认防误用见[修复报告](../docs/exact_sequence_repair_results_2026-11-09.md)。原random/family/genome_clonal仍保留历史复现，但包含已知重复时普通训练读方将拒绝；只有显式legacy重放允许读取并发出警告。修复后的四折在新结果目录，不覆盖原冻结文件。

## 2026-11-08补充：历史全基因组原样恢复

用户恢复4070连接后，在`/home/lessray/bvbrc_assemblies`找到13,502个原组装，逐文件SHA全部匹配历史manifest。原140株无公共accession样本中的87株在该目录；剩余53株（47Ec/6Kp）于2026-11-08从公开`https://www.bv-brc.org/api/genome_sequence/?eq(genome_id,<id>)&limit(100000)`恢复，contig MD5通过、53/53完整FASTA SHA与历史记录一致。原文件未修改。详见[序列恢复报告](../docs/external_sequence_recovery_results_2026-11-08.md)。

本地`results/external_sequence_recovery_20261108`保存原manifest、逐文件核验、53株来源/摘要、13,555株内容指纹及重复样本诊断；恢复序列备份`recovered53_sequences.tar.gz` SHA `e1cd7b2ed5f90c8c8c21da23e2bf6d7acc28ea783a0a2b5a8b5a1d77ce7bb66d`；新Mash2.3/k21/s1000面板`historical_13555.msh` SHA `b5399c0722f5fdc3bb34a3426d5090b2506fa1b33089b02586a03a59b2eb547b`。运行脚本`experiments/external_sequence_recovery.py`和`external_sequence_fingerprints.py`，来源下载逻辑来自4070原`04_download_assemblies.py`，实际SHA记在恢复摘要中。下载/计算win4070，本地对账m4air。

重要限定：全部140株现有序列不等于全部140株有BioSample编号；本轮13,555序列面板未覆盖其余9,311历史暴露样本。规范化内容SHA发现4对完全相同组装，不能以文件字节SHA唯一声称无内容重复；原ANI99分组均将它们归入同簇，但其中一对在random跨训练/测试，见上述报告。

同轮完整取得[Liverpool组装ZIP](https://datacat.liverpool.ac.uk/3008/7/genomes.zip)，1,256,671,748 bytes，SHA256 `2381e2f089816040b9b99a296e6cf924f4160eb20f01070afa1e8b88d2b2834a`；完整MD5与发布方`3b57f1be03a6de15941605bd424f9615`一致，762份FASTA逐成员CRC通过。原ZIP/FASTA保留4070 `/home/lessray/amr-external-20261108/`，本地上述结果目录的`sequence_reports/`保存762份AMRFinder4.2.7/DB2026-08-07.1报告及数据库/工具SHA、调用对账、全配对Mash摘要和逐株筛查。调用成功762/762、相对历史内容匹配0株、近缘候选742株；不是全历史/患者独立性通过。

同版本固定模型结果在`results/external_samecaller_20261108/pilot/`：588共同R/S、route0.602105、presence0.504594，Δ+0.097511 CI[0.043054,0.154096]；剔除近缘仅12可用R/S，route Δ+0.074074 CI[−0.150000,0.444444]。未重训、未修改标签，原模型及输入冻结SHA均核验。前轮作者注释阴性结果保持；不同可评分子集不构成版本因果比较。

## 2026-11-08补充：外部主药数据与阴性压力测试

报告：[external_search_results_2026-11-08.md](../docs/external_search_results_2026-11-08.md)；执行前限定：[protocol](../docs/external_annotation_pilot_protocol_2026-11-08.md)。原始下载均保存`results/external_search_20261108/raw/`（不覆盖旧raw），全文件SHA见`candidate_catalog/raw_sha256.json`，来源URL/下载快照由同目录source JSON记录。下载/解析m4air，固定权重嵌入重算m3max。

| 2026-11-08快照来源 | 文件/版本 | SHA256 |
|---|---|---|
| [Liverpool表型](https://datacat.liverpool.ac.uk/3008/2/meta_data_tidy.txt) | 736行；主药R191/S443/I31/NA71；CC BY 4.0 | `dd3ca8a8c0db415a1ec7269b8b31d12ca696d798b5cd6b47458b986e1b8055a9` |
| [Liverpool注释](https://datacat.liverpool.ac.uk/3008/3/annots.zip) | 762份；AMRFinder3.11.14 / DB2023-07-13.2；CC BY 4.0 | `bbfca223383eff1dfe5c9078835f9c5305fcc6d30dbaa2bbbc357cd71be17ca6` |
| [Oxford作者表型](https://raw.githubusercontent.com/samlipworth/ecoli_mic_arg/main/main_data.csv) | 2,897 UUID；2,872主药数值区间；未作折点解释 | `7e116c6f7ccfe6d5730cf59025a5d4c7411cb18701ad414820f5ec317eb4c9c4` |
| [日本Dataset 6](https://static-content.springer.com/esm/art%3A10.1038%2Fs41467-023-43516-4/MediaObjects/41467_2023_43516_MOESM9_ESM.xlsx) | 5,143个非空isolate ID，Ec3,159；原始XLSX只读 | `1e0ae22795d31efd496ccd80fb68b2a64a10bee9056d37cc45ba782006188bf8` |

解析脚本：`experiments/external_candidate_catalog.py`（XLSX read-only，bundled Python）；`experiments/external_annotation_pilot.py prepare/fit/evaluate/historical`（项目.venv；prepare/evaluate不覆盖已存在产物）。原训练数据/split/bundle不变。新模型只用旧early_warning训练集，外部标签不用于拟合；source、代码、协议、准备产物和模型manifest在运行前锁SHA。

前轮主药外部公开注释压力测试：625株共同可用R/S，route0.477217±0，presence0.510602±0，Δ−0.033385 CI[−0.097472,0.029665]；embedding0.497494±0，Δ−0.013108 CI[−0.079704,0.052845]。三seed、paired B10k genome bootstrap。**该次作者注释评估无优势证据；不是独立/部署验证通过。**该次调用版本不同，执行时完整组装/历史序列尚未验收；后续恢复、下载及同版本结果见上段，患者关系仍未验收。新数据已揭示性能，不再称未使用确认集。

## 规则

1. **`raw/` 不入库**（见 `.gitignore`）：原始文件可用脚本重新下载/抓取，
   不提交大文件。
2. **`raw/sha256sums.txt` 是唯一 force-add 例外**（与 QSAR 仓库同款：
   强制加入，不用 `!` 规则）：记录每个 raw 文件的 sha256 与行数。
   经 Release 或重新下载获得 raw 文件后，逐一对照 manifest 校验。
   `raw/.gitkeep` 同为 force-add，仅保证目录存在。
3. **`processed/` 小文件入库**（清洗后的表格、标签协调结果）；
   大数组产物（`*.npz`、`*.pt` 等）不入库，由脚本再生，但必须在数据卡
   记录再生命令与输入版本。
4. **溯源三要素**：每个数据源必须登记 **来源 URL / 下载日期 / 版本**
   （或快照日期）+ 获取脚本 + 产出机器；版本更新新增一行，不覆盖旧行。
5. **标签工程记录**：MIC → S/I/R 所用 CLSI/EUCAST 折点版本、冲突处理
   规则、基因组级 → 变异级升格管线的展开规则，随数据卡记录。
   **现行口径（2026-10-26 明示）**：v4 主标签 = **reported SIR**（来源三级
   分类 `confirmed_laboratory` 行；`mic_policy=disabled`）——脚本内置的
   占位折点表**未参与最终标签**，CLSI/EUCAST **从未签核任何版本**，数据卡与
   报告均不得引用折点版本号；未来接入 MIC→S/I/R 须先落带版本折点 JSON 再重跑
   `scripts/14_build_labels.py`。v3 的"变异级 pair 标签升格线"已废止，现行
   标签单元 = **genome × drug**（`processed/audit_v3/labels_genome_drug.csv`）。
6. 聚类/去重参数（MMseqs2 95% 去近重复、40% 建簇）与 Ambler 编号映射
   基准（以 BLDB 比对为准）同样入卡，保证切分可复现。

## 数据卡

| 文件 / 数据集 | 来源 | 下载日期 | 版本 | 获取脚本 | sha256 |
|---|---|---|---|---|---|
| `processed/bldb_mutations.csv` | BLDB <http://bldb.eu>（无批量导出/API，逐酶页抓取；见 `processed/bldb_scrape_report.md`） | 2026-10-10 | 站点页内标注 Last updated 2026-09-21 | `scripts/09_bldb_scrape.py` | `cb77ca6248e3b45a13336a675478a8f8497980240a984760a32ff9111ff74feb` |
| `processed/bvbrc_ast_stats.csv` | BV-BRC Data API（`https://www.bv-brc.org/api/genome_amr/` + `/genome/`，RQL，公开只读） | 2026-10-10 | API v1.9.3 / 快照 2026-10-10 | `scripts/03_bvbrc_pull.py` | `2ca4a2825448155ab928ce313fe15bad65a7e440b972bbe4e11e8d881b1cf613` |
| `processed/bvbrc_ast_raw.csv` | 同上（AST 明细 join `genome` core 元数据） | 2026-10-10 | API v1.9.3 / 快照 2026-10-10 | `scripts/03_bvbrc_pull.py` | `e2dc82f8af95276383ef010fad72de4cf71d8f30f511d13a32ad0fa77eb15835` |
| `processed/chromosomal_mutation_catalog.csv` | AMRFinderPlus DB（conda `amr` 本地）+ NCBI NDARO FTP `ReferenceGeneCatalog.txt` + ResFinder `pointfinder_db`（bitbucket 克隆） | 2026-10-10 | AMRFinderPlus DB 2026-08-07.1（软件 4.2.7）/ NDARO 2026-08-07.1 / pointfinder_db 4.1.1@44ce624 | `scripts/12_chromosomal_task.py` | `02e57038ab64db55f708f5df5a0b3c0c6344e3f392b768a98f2a43e8dbbf100f` |
| `processed/kpc2_directed_evolution_trajectory.csv`（原名 `kpc2_directed_evolution.csv`，2026-10-26 改名） | Dabos et al. Nat Ecol Evol 2025（doi:10.1038/s41559-025-02804-6，PMID 40739338；**年份口径已归一为 2025（2026-11-01）**：正式卷期年以出版社元数据为准 = 2025，见下 KPC lineage 注）Supplementary Information 的 Supp. Table 2（位图，见下注）+ Source Data xlsx（`media.springernature.com` 直连）+ KPC-2 CDS（NCBI KF724506 / AHH27801） | 2026-10-10 | `41559_2025_2804_MOESM1_ESM.pdf` / `41559_2025_2804_MOESM4_ESM.xlsx` | `scripts/10_kpc2_directed_evolution.py` | `4f6b9661bea404816a5040a2164f83139ae5269407dd2b79d328b2d75cd40b88` |
| `processed/kpc2_directed_evolution_trajectory.csv` | 同上；Fig. 5B 重复条目按 (pos,wt,mut) 取 min(round) 后重生成（`beneficial_first_round` 8 行变化，见下注） | 2026-10-26 | 同 2026-10-10 来源版本 | `scripts/10_kpc2_directed_evolution.py` | `2c6835bbc0ff8818ee6787abd1d84ddc2fb5e87dae500d6b47da8bc26891ff04` |
| `processed/ctxm14_dms.csv` | Judge et al. Commun Biol 2023（doi:10.1038/s42003-023-04422-z，PMID 36635385，PMC9837174）Supplementary Data 1（原始计数）+ Supplementary Data 2（fitness）；`static-content.springer.com` 直连（PMC `bin/` 下载跳转页有 JS 保护） | 2026-10-10 | `42003_2023_4422_MOESM4/5_ESM.xlsx` | `scripts/11_ctxm14_dms.py` | `640d277ea9c322c4275957a17c102794beb74a993e1ceaedd19c02cb68073154` |
| `processed/clinical_variant_panel.csv` | 四源合并：NCBI Pathogen Detection Reference Gene Catalog（FTP `Data/latest/ReferenceGeneCatalog.txt`，db 2026-08-07.1）295 个 blaKPC 等位基因 × RefSeq 蛋白 diff + `processed/bldb_mutations.csv` + Hobson 2022 AAC Table 1（doi:10.1128/aac.00447-22，PMC9487638）+ Karaiskos 2025 正文（PMC12108312，该文无变异表） | 2026-10-10 | catalog db 2026-08-07.1；Hobson/Karaiskos 为全文抓取快照（缓存 `raw/clinical/`） | `scripts/13_clinical_variant_panel.py` | `3f4c8747bf62e801d0888227952a79f72c29a8b79648d3d4abdb618fd460ed30` |
| `processed/amrfinder_variants.csv` | 本仓库 `scripts/04_download_assemblies.py` + `scripts/05_amrfinder_call.py`（NCBI AMRFinderPlus 核酸级 calling，物种特异点突变模型）；组装序列源 = BV-BRC Data API `genome_sequence/`（公开、无鉴权、逐 contig md5 校验） | 2026-10-10 | AMRFinderPlus 4.2.7 / DB 2026-08-07.1；BV-BRC API 快照 2026-10-10；22,866 基因组（Ec 12,912 / Kp 9,954） | `scripts/04_download_assemblies.py` + `scripts/05_amrfinder_call.py` | `9b41d28d7944f48959a3dfab3e8d3754629b45d31536cca8808f94427facf3ce` |

> AMRFinder calling 溯源（2026-10-10，产出机器 win4070）：22,866 个基因组
> （BV-BRC `genome_sequence/`，E. coli 12,912 / K. pneumoniae 9,954，manifest 全
> `status=ok`）全部跑完 AMRFinderPlus 核酸级 calling，聚合得 102,625 行
> （Ec 47,940 / Kp 54,685），21,078 个基因组 ≥1 行、1,788 个零命中；筛行规则 =
> gene symbol 以 `bla` 开头 **或** 点突变行。再生命令（win4070，conda env `amr`，
> 输入 `~/bvbrc_assemblies/`）：`python3 scripts/05_amrfinder_call.py run --workers 12
> --threads 1`（断点续传，已有 tsv 的基因组跳过）。行数 + sha256 以
> `raw/sha256sums.txt` 为 manifest；`raw/` 整体 gitignored。

> BLDB 原始 HTML/FASTA 缓存在 `raw/bldb_cache/`（`raw/` 整体 gitignored，属本地
> 缓存；删除该目录可由 `scripts/09_bldb_scrape.py` 断点续传重建）。站点 robots.txt
> 不存在（404），HTTPS :443 不可用，脚本走 `http://bldb.eu` 并限速 ≥1.5 s/请求。

> BV-BRC pilot 过滤条件（2026-10-10，产出机器 m3max；win4070 独立复拉 sha256
> 逐字节一致）：物种 = `taxon_lineage_ids` 含 562/573 的全部基因组（含株级
> taxid；`eq(taxon_id,…)` 为精确匹配、不含亚种）；仅实测 AST = 无
> `computational_method` 的行（排除 XGBoost 预测）；服务端 `fq=public:true`；
> 明细 388,106 行（远低于 500 万行截断线）。行数 + sha256 以
> `raw/sha256sums.txt` 为 manifest；时间字段 = genome.`collection_year` /
> `collection_date` + 记录级 `date_inserted`。
>
> **schema 漂移留档（2026-10-26）**：入库版 `processed/bvbrc_ast_raw.csv` 为
> **20 列** schema（无 `computational_method`/`source_status`）；当前
> `scripts/03_bvbrc_pull.py` 的 `RAW_FIELDS` 为 **22 列**（多
> `computational_method`/`source_status`）。重跑 03 前需决策是否再生成入库
> （22 列产物与入库文件不一致，sha256 将变）。`amr_contract.classify_source`
> 对两种 schema 都可分类（20 列版靠 `evidence`/`method` 文本判别
> predicted/unverified，与 V4 audit 口径同源）。


> 染色体点突变任务族（第二任务族，G1.5 证据）：catalog 一行 = 源×物种×突变×药物，源版本见 `source_version` 列；NDARO 原始文件缓存于 `raw/ndaro/ReferenceGeneCatalog_2026-08-07.1.txt`（sha256 已入 `raw/sha256sums.txt`）；`pointfinder_db` 为 `~/pointfinder_db` 深克隆（不入库，4.1.1@44ce624）。同批产物 `processed/chromosomal_mutation_report.md`（三源统计 + AMRFinderPlus 可检测性 7/7 PASS + 突变-表型配对量级）。复现：`conda activate amr && python scripts/12_chromosomal_task.py`。pairing 估计的旧口径含预测行，2026-10-26 起修正为 `confirmed_laboratory` 口径（`amr_contract.classify_source`，与 `03_bvbrc_pull.py` 统计一致），历史门判不受影响（G1.5 GO 判定见 `experiments/LOG.md` 2026-10-10 条目，仍为当时口径）。

> **KPC-2 定向进化集**（2026-10-10，m4air；表于 2026-10-26 改名
> `kpc2_directed_evolution_trajectory.csv`）：`kpc2_directed_evolution_trajectory.csv`
> 76 行 = 61 个有数据的 (轨迹×轮次) 格 × 每格新发氨基酸替换（无新替换的 9 格
> 记 `mutation=none`）；18 条轨迹（D1–D7/H1–H5/L1–L3/S1–S3），40 个不同
> mutation 字符串 = 摘要所称 "40 different substitutions"（前体坐标去重为
> 39：Supp. Table 1/2 对同一替换印了 S196Y 与 S197Y 两种写法）。表型列 =
> Supp. Table 2 的 CAZ MIC + Source Data Fig.3A（CTX/COX/IMI，14 株）+
> Fig.4（stability/growth/catalytic efficiency，9 线）+ Ext. Data Fig.6
> （Δkcat/Δstab，6 处）。**Supp. Table 2 在 SI PDF 中是位图（无文本层）**，
> 单元格为 Vision OCR + 人工读图转录，脚本每次运行都拿 KPC-2 CDS
> （KF724506）重校验每个格子（参考碱基、密码子效应、与印刷 aa 列一致）。
> 已知论文内部问题（按原样收录）：① D4 R2 印 `c600t`，但 A201V 在 CDS 上
> 需要 `c599t`（GCG→GTG），系排印错误；② S196Y/S197Y 双写法；
> ③ S1 第 3 轮 CAZ MIC：Supp. Table 2=2048 vs Source Data=1024（两列并存）。
> Source Data 无 Tm 表；动力学限于 Fig.4 cat. eff. 与 Ext. Data Fig.6。
> （2026-10-26）Fig. 5B 重复条目（P93L、E167G）原为后写覆盖，改为按
> (pos,wt,mut) 取 min(round) 后重生成：`beneficial_first_round` 共 8 行变化
> （P94L/P93L 六行 2→1*，E168G/E167G 两行 3→2），其余列不变。
>
> **CTX-M-14 活性位点 DMS**（2026-10-10，m4air）：`ctxm14_dms.csv`
> 1020 行 = 17 个活性位点 × 20 aa（含 WT）× 3 条件（ampicillin/cefotaxime/
> ceftazidime）；`relative_fitness` 为各重复均值，`fitness_rep1..3` 保留原值。
> fitness = 论文 Eq.1（log10，WT=0）。交叉校验（用 Supplementary Data 1 的
> 计数重算 rep1）：ampicillin 333/333、cefotaxime 334/334 精确一致
> （max |Δ|=5e-6）；**ceftazidime 块 313/331 与 Eq.1 存在 aa 级偏移**
> （max |Δ|=1.47，两重复偏移相同，论文未说明 CAZ 的归一化细节）——数值按
> Supplementary Data 2 原样收录、不改口径。10 格计数全 0 → 无 fitness（空）。
>
> **临床变异面板**（2026-10-10，m4air）：`clinical_variant_panel.csv`
> 710 行 = NCBI ReferenceGeneCatalog 514（295 个 blaKPC 等位基因逐一对
> KPC-2 参考蛋白 diff：513 个事件 + 1 个参考行）+ BLDB 106（原 50 行按
> 空格拆分为单突变）+ Hobson 2022 Table 1 的 89（65 个 CAZ-AVI 抵抗变体
> × 结构区域拆分）+ Karaiskos 2025 正文 1（D179Y；该文并无变异表）。
> 编号体系混用 → `numbering` 列区分：NCBI 行 = KPC-2 前体坐标，其余 =
> Ambler。IR 标注等位基因 185 个（db 2026-08-07.1；Karaiskos 引 NCBI
> 2025-03 为 131）；CZA 相关（`drug_context`/`phenotype_evidence` 含
> avibactam 或 inhibitor-resistant）442 行 / **200 个去重 KPC 变体名**
> （Hobson 65 ∪ NCBI 187 重叠 53 + Karaiskos 的 KPC-2/KPC-3 陈述）。
> Hobson 全文走 `www.ncbi.nlm.nih.gov/pmc/articles/PMC9487638/`（
> `pmc.ncbi.nlm.nih.gov` 对非浏览器客户端出 reCAPTCHA；journals.asm.org
> Cloudflare）；其 Table S3（逐变体参考文献）在 asm 补充材料、未取到 →
> Hobson 行 `confidence=medium`。Hobson 正文称 KPC-40=T237S-H274Y，与
> NCBI 序列（ins_EL+T243S+H274Y）冲突，按各来源如实收录（脚本打印 info）。

> **V4 数据重判（audit_v3）**（2026-10-15，m4air）：`processed/audit_v3/` 15 个
> 文件 = `scripts/14_build_labels.py --out-dir data/processed/audit_v3`（6 个
> 标签/审计表）+ `scripts/17_v4_rejudgment.py`（G1 对照、G1.5 五数字、年份
> 分布与时间边界候选、漏斗、三层 bla 携带率、organism/681 核验）+ 报告
> `v4_rejudgment_report.md`；输入 = `bvbrc_ast_raw.csv`（sha256
> `e2dc82f8…5835`）+ `amrfinder_variants.csv`（`9b41d28d…f3ce`），分类 =
> `amr_contract.classify_source` 三级（confirmed 356,908 / unverified 20,124 /
> predicted 11,074 行；预测基因组 791 全部 Kp、confirmed-only 后 0 存活）。
> G1 = 17 PASS（全 PENDING_CLONE_QC）/ 5 CASE_ONLY，与 audit_v2 逐字节一致
> （audit_v2 亦为该口径，本次为正式确认）。年份直方图
> `figures/collection_year_distribution.png`。行数 + sha256 以
> `raw/sha256sums.txt` 2026-10-15 小节为 manifest。

> **processed 资产清单（2026-10-26 补录）**：`processed/` 现行入库小文件——
> `bvbrc_ast_raw.csv` / `bvbrc_ast_stats.csv`（AST 源）、`amrfinder_variants.csv`
> （102,625 行 calling 长表）、`gene_inventory.csv`（基因组×gene presence 特征
> 记录，audit_v3 产物）、`bla_variant_labels.csv`（bla 等位变异标签 +
> `bla_variant_labels.map_stats.json`）、`allele_seqs.fa`（354 条等位序列）+
> `missing_alleles.txt`（1 条 OXY）、`study_b_d179y_exclusion.csv`（50 等位
> Ω-loop/D179Y 排除表，研究 B 输入）、`genome_clones.csv` + `mlst_coverage.json`
> （MLST 克隆组，覆盖 98.34%）、`bldb_mutations.csv` + `bldb_scrape_report.md`、
> `chromosomal_mutation_catalog.csv` + 报告、`ctxm14_dms.csv`、
> `kpc2_directed_evolution_trajectory.csv`（76 行轨迹表，2026-10-26 改名）、
> `clinical_variant_panel.csv`、
> `ctxm_allele_phenotype.csv`、`audit_v3/`（15 文件，见上）。大数组（npz/pt）
> 不入库，再生命令见各脚本 docstring。

> **frozen splits（`processed/splits/`，2026-10-26 补录）**：四切分
> `random` / `genome_clonal` / `family` / `time` 各一套
> `{split}.npz + {split}.csv + {split}.json`（contract 带 labels sha256 与
> 校验和；npz 已入库，~14MB 白名单）。语义正名：**genome_clonal = MLST
> ST-clone split**（`clone_group` = 物种前缀 ST，如 `Ec_ST131`），
> **不是 40% identity 隔离**；1,523 个 UNMAPPED 基因组按独立单例组
> （contract `unmapped_policy`）。time = `collection_year` ≤2017 | 2018–2023
> （已签署回顾性边界）。**95% 近重复去重未执行（waiver）**——MMseqs2 95%
> linclust 参数仍属规范要求，本次未跑，结果按未去重口径解读。

> **KPC-2 定向进化集：手工原始输入 lineage 与编号制（2026-10-26 补录；表名/编号
> 制表述同日按实际列修正）**：
> 三个手工原始输入 = ① SI `data/raw/kpc2/41559_2025_2804_MOESM1_ESM.pdf` 的
> Supp. Table 2（**位图无文本层**，Vision OCR + 人工读图转录 18 线×4 轮 61 格，
> 每格由脚本拿 CDS 重校验）；② Source Data
> `data/raw/kpc2/41559_2025_2804_MOESM4_ESM.xlsx`
> （Fig.3A/4/5B、Ext. Data Fig.6 表型/动力学列）；③ KPC-2 CDS
> `data/raw/kpc2/KF724506_blaKPC-2_cds.fasta`（NCBI KF724506 / 蛋白 AHH27801 /
> UniProt Q9F663，293 aa 前体）。**raw 金标三件**——37 行有益金标
> `data/raw/kpc2/kpc2_directed_evolution.csv` + `data/raw/kpc2/
> kpc2_site_annotations.csv` + `data/raw/kpc2/kpc2_wt.fasta`——**仅存 win4070**，
> m4air 无法重算其 hash；`raw/sha256sums.txt` 中 stage5 旧行**保留为权威**，
> 该 manifest 末尾注记了"若 win4070 上文件更新需在该机重算后新增行追加"
> （本次未在本机重算任何 raw 金标 hash）。processed 产物 = 76 行轨迹表
> **`data/processed/kpc2_directed_evolution_trajectory.csv`**（2026-10-26 由
> 数据链批改名，避免与 raw 37 行金标撞名），每行可回溯到（轨迹×轮次）格与
> 来源列。**编号制（按表内实际列，不可混）**：`mutation` 列 = **论文 Ambler**
> （如 D179Y）、`position` = Ambler 位点、`position_precursor` = **sequential**
> （如 178）；锚点 sequential 178 ≡ Ambler 179（Ω-loop 区 +1 偏移），另记
> H272↔H274、L168↔L169、S170↔S171、P93↔P94、V239↔V240。
> 论文内部印误（D4 R2 `c600t`→应为 `c599t`、S196Y/S197Y 双写法、S1 第 3 轮
> CAZ MIC 两源冲突）按原样收录并留注。年份引用统一为 **2025（2026-11-01 归一，
> 正式卷期年以出版社元数据为准）**并带 DOI
> `10.1038/s41559-025-02804-6`；`experiments/LOG.md` 历史条目不改写。
## 来源清单（随阶段 3 更新）

CARD + RGI · NCBI AMRFinderPlus / NDARO（仅染色体点突变）·
ResFinder / PointFinder · BV-BRC（基因组级 AST）· BLDB（脚本抓取，
无批量导出 API）· ProteinGym · DMS 扩面（KPC-2 定向进化集、
CTX-M-14 活性位点 DMS）· 临床变异面板（BLDB + NCBI refgene + 文献 MIC）

背景与可行性核查见 [docs/literature_audit.md](../docs/literature_audit.md)。

> **C 线扩面零样本（2026-10-20，win4070）**：`raw/proteingym_ext/` = ProteinGym
> v1.3 substitutions zip（`https://marks.hms.harvard.edu/proteingym/ProteinGym_v1.3/DMS_ProteinGym_substitutions.zip`，
> 2026-10-20 下载，sha256 `3a837662…3b921`，与 G3a TEM-1 同版本同哈希）+
> 从中抽取的 8 个单蛋白 DMS 集（排除 BLAT_ECOLX/TEM-1）：β-内酰胺酶家族
> VIM-2 金属酶（`A4GRB6_PSEAI_Chen_2020`，ProteinGym 内唯一非 TEM 的 β-内酰胺酶）、
> AMR 酶 3 个（`KKA2_KLEPN_Melnikov_2014` 氨基糖苷磷酸转移酶、
> `AACC1_PSEAI_Dandage_2018` 庆大霉素乙酰转移酶、`DYR_ECOLI_Thompson_2019`
> DHFR/甲氧苄啶靶点）、多样酶 4 个（`MTH3_HAEAE_RockahShmuel_2015` 甲基转移酶、
> `TPMT_HUMAN_Matreyek_2018` 硫嘌呤甲基转移酶、
> `CP2C9_HUMAN_Amorosi_2021_activity` CYP2C9 活性、`RASH_HUMAN_Bandaru_2017` HRAS）。
> `scripts/zs_03_ext_zero_shot.py convert` 抽取原始 csv（`proteingym_ext/*.csv`）
> 并生成 zs_01 口径归一化副本（`proteingym_ext/normalized/`，列
> mutant/mutated_sequence/DMS_score；全部单替换、0 丢弃、WT 反向重建 +
> 残基一致性断言 8/8 通过）。逐文件来源 URL/日期/sha256 见
> `proteingym_ext/sources_append.tsv`；行数 + sha256 manifest 见
> `raw/sha256sums.txt` 2026-10-20 C-line 小节。raw 不入库规矩照守。


## 2026-11-08 外部验证候选接入（未通过独立性验收）

- 原始数据及逐文件URL/SHA：`results/external_validation_20261108/raw/`。BV-BRC公开genome元数据163,344条由m3max下载，ENA公共accession别名由m4air补全；原始响应只新增、不覆盖。历史22,866株中22,726株解析至SAM BioSample，140株无公共编号，见`identity_audit_final/historical_crosswalk.csv`。
- CCRE出版商附表：[正式mmc2.xlsx](https://ars.els-cdn.com/content/image/1-s2.0-S2666524725002496-mmc2.xlsx)，2026-11-08下载；SHA256 `3e545ba80c5803ef5740967960860c2a9b3d23504abc41c0a984d23bb30b0885`。548株全部连接ENA，55潜在患者重复、1物种登记冲突，492通过元数据初筛；其中455株有ertapenem R/S（R178/S277），37缺失。
- 附表缺主药pip/tazo逐株AST，不使用基因预测或总体率填补。I排除、Missing保留，来源PHAS解释原样使用；未重新应用药敏折点，未连接模型预测，未产生独立验证AUROC。编号无命中不等于无序列/患者重叠。
- 原始附表已接触次药标签，不能声称全程盲态。旧模型/训练/切分数据未改；legacy特征契约和序列去重仍待验收。本批不并入原训练集。完整方法、边界与数据请求见`docs/external_validation_execution_2026-11-08.md`。
