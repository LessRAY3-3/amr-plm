# Data

数据卡骨架（阶段 1）。本文件是全部数据资产的索引与溯源规范；
详细方法见 [docs/methodology.md](../docs/methodology.md) 的 Data 节。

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
6. 聚类/去重参数（MMseqs2 95% 去近重复、40% 建簇）与 Ambler 编号映射
   基准（以 BLDB 比对为准）同样入卡，保证切分可复现。

## 数据卡（占位，待阶段 3 填充）

| 文件 / 数据集 | 来源 | 下载日期 | 版本 | 获取脚本 | sha256 |
|---|---|---|---|---|---|
| `processed/bldb_mutations.csv` | BLDB <http://bldb.eu>（无批量导出/API，逐酶页抓取；见 `processed/bldb_scrape_report.md`） | 2026-10-10 | 站点页内标注 Last updated 2026-09-21 | `scripts/09_bldb_scrape.py` | `cb77ca6248e3b45a13336a675478a8f8497980240a984760a32ff9111ff74feb` |
| `processed/bvbrc_ast_stats.csv` | BV-BRC Data API（`https://www.bv-brc.org/api/genome_amr/` + `/genome/`，RQL，公开只读） | 2026-10-10 | API v1.9.3 / 快照 2026-10-10 | `scripts/03_bvbrc_pull.py` | `2ca4a2825448155ab928ce313fe15bad65a7e440b972bbe4e11e8d881b1cf613` |
| `processed/bvbrc_ast_raw.csv` | 同上（AST 明细 join `genome` core 元数据） | 2026-10-10 | API v1.9.3 / 快照 2026-10-10 | `scripts/03_bvbrc_pull.py` | `e2dc82f8af95276383ef010fad72de4cf71d8f30f511d13a32ad0fa77eb15835` |
| `processed/chromosomal_mutation_catalog.csv` | AMRFinderPlus DB（conda `amr` 本地）+ NCBI NDARO FTP `ReferenceGeneCatalog.txt` + ResFinder `pointfinder_db`（bitbucket 克隆） | 2026-10-10 | AMRFinderPlus DB 2026-08-07.1（软件 4.2.7）/ NDARO 2026-08-07.1 / pointfinder_db 4.1.1@44ce624 | `scripts/12_chromosomal_task.py` | `02e57038ab64db55f708f5df5a0b3c0c6344e3f392b768a98f2a43e8dbbf100f` |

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


> 染色体点突变任务族（第二任务族，G1.5 证据）：catalog 一行 = 源×物种×突变×药物，源版本见 `source_version` 列；NDARO 原始文件缓存于 `raw/ndaro/ReferenceGeneCatalog_2026-08-07.1.txt`（sha256 已入 `raw/sha256sums.txt`）；`pointfinder_db` 为 `~/pointfinder_db` 深克隆（不入库，4.1.1@44ce624）。同批产物 `processed/chromosomal_mutation_report.md`（三源统计 + AMRFinderPlus 可检测性 7/7 PASS + 突变-表型配对量级）。复现：`conda activate amr && python scripts/12_chromosomal_task.py`。
## 来源清单（随阶段 3 更新）

CARD + RGI · NCBI AMRFinderPlus / NDARO（仅染色体点突变）·
ResFinder / PointFinder · BV-BRC（基因组级 AST）· BLDB（脚本抓取，
无批量导出 API）· ProteinGym · DMS 扩面（KPC-2 定向进化集、
CTX-M-14 活性位点 DMS）· 临床变异面板（BLDB + NCBI refgene + 文献 MIC）

背景与可行性核查见 [literature_audit.md](literature_audit.md)。
