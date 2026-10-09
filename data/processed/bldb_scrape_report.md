# BLDB scrape report

- 抓取日期：2026-10-10（脚本 `scripts/09_bldb_scrape.py`）
- 站点：http://bldb.eu；家族：TEM, CTX-M, KPC
- 产出：`data/processed/bldb_mutations.csv`（50 行）；原始 HTML/FASTA 缓存于 `data/raw/bldb_cache/`（gitignored，断点续传重建）
- 请求：0 次实际 HTTP，800 次缓存命中

## 站点结构实况（决定了 CSV 能有哪些列）

- robots.txt：robots.txt unavailable (http://bldb.eu/robots.txt -> HTTP 404) - no crawler directives found
- HTTPS：服务器 :443 TLS 握手被重置（curl / openssl / requests 均失败），全部请求走 `http://bldb.eu`。
- 页面流：`Enzymes.php`（系统发生树，家族 → Ambler class 锚点）→ `BLDB.php?prot=A`（按 `<a name="TEM">` 分节的酶表，13 列）→ 每酶 `M-BLDB.php?prot=…`（突变表）+ `seq_prot/*.fasta`。
- M-BLDB 表列名（实际）：`Ambler class | Protein name | Mutations | PubMed ID | DOI | PDB structures | Hydrolytic profile`。
- **不存在的列（CSV 对应列一律留空，未编造）**：substrate/inhibitor、MIC、抗性变化（R/S/增减）定性、独立的 Ambler 编号列——表中 `Ambler class` 是 A/B/C/D 类别而非编号；突变位点数字只存在于 `mutation` 原文中，页面未显式声明编号方案。
- `Hydrolytic profile` 列是酶级动力学（F-BLDB，按底物 kcat/Km）入口，不是突变级表型；本脚本只抓突变级数据，F-BLDB 未抓。
- 酶级信息（`enzyme_phenotype` / `enzyme_functional_info`）取自类页表的 `Phenotype`（2b/2be/2br 等标记）与 `Functional information` 列。

## 各家族统计

| family | Ambler class | 酶数 | FASTA 链接 | FASTA 成功 | 无序列链接 | 有突变行的酶 | CSV 行 | 解析成功 | 解析失败 |
|---|---|---|---|---|---|---|---|---|---|
| TEM | A | 289 | 252 | 252 | 37 | 1 | 29 | 289 | 0 |
| CTX-M | A | 289 | 271 | 271 | 18 | 2 | 7 | 289 | 0 |
| KPC | A | 301 | 270 | 270 | 31 | 1 | 14 | 301 | 0 |

- “解析成功” = 该酶被引用的资源（FASTA、突变页）抓取与解析均无失败；本身无任何链接的酶无事可做，计入成功。
- 交叉核对：共抓取 58 行突变数据（5 个突变页），归属三家族 50 行，非目标家族蛋白跳过 8 行（站点 2026-10-10 自报全库 168 个突变条目，其余属于非目标家族，本脚本不抓）。

## 失败清单（酶名 — 原因）

无（所有被引用的资源均抓取/解析成功）。

## 备注

- mutant page M-BLDB.php?prot=TEM-1: 29 rows
- mutant page M-BLDB.php?prot=CTX-M-9: 3 rows
- mutant page M-BLDB.php?prot=CTX-M-14,CTX-M-18,KLUY-1,Toho-3,UOE-2: 4 rows
- mutant page M-BLDB.php?prot=CTX-M-44,Toho-1: 8 rows
- mutant page M-BLDB.php?prot=KPC-2,KPC-1: 14 rows
- 8 mutant rows for proteins outside the requested families were skipped: Toho-1

## 断点续传

已缓存文件直接跳过；重跑同一命令即续传。删除 `data/raw/bldb_cache/` 可强制全量重抓。
