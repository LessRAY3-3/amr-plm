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
| _待阶段 3 填充_ | | | | | |

## 来源清单（随阶段 3 更新）

CARD + RGI · NCBI AMRFinderPlus / NDARO（仅染色体点突变）·
ResFinder / PointFinder · BV-BRC（基因组级 AST）· BLDB（脚本抓取，
无批量导出 API）· ProteinGym · DMS 扩面（KPC-2 定向进化集、
CTX-M-14 活性位点 DMS）· 临床变异面板（BLDB + NCBI refgene + 文献 MIC）

背景与可行性核查见 [literature_audit.md](literature_audit.md)。
