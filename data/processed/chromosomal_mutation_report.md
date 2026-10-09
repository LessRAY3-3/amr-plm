# 染色体点突变任务族（第二任务族）G1.5 证据报告

- 生成脚本：`scripts/12_chromosomal_task.py`
- AMRFinderPlus 软件：4.2.7；DB 版本：2026-08-07.1
- NDARO ReferenceGeneCatalog：2026-08-07.1，sha256 `fa41ade01712841e639c91163243bace1c34755b927e69e0c8678540268a7fd4`
- pointfinder_db：4.1.1+44ce624（`/Users/leisirui/pointfinder_db`）
- AST 输入：`data/processed/bvbrc_ast_raw.csv`（388,106 行，22,866 基因组）

## 1. Catalog 行数（分源 / 分物种）

| source | version | taxon | rows | distinct mutations | distinct drugs |
|---|---|---|---|---|---|
| amrfinderplus_db | 2026-08-07.1 | Escherichia coli | 430 | 305 | 47 |
| amrfinderplus_db | 2026-08-07.1 | Klebsiella pneumoniae | 150 | 125 | 15 |
| ndaro | 2026-08-07.1 | Escherichia coli | 446 | 313 | 47 |
| ndaro | 2026-08-07.1 | Klebsiella pneumoniae | 164 | 132 | 17 |
| pointfinder_db | 4.1.1+44ce624 | Escherichia coli | 266 | 110 | 32 |
| pointfinder_db | 4.1.1+44ce624 | Klebsiella pneumoniae | 111 | 106 | 7 |

合计 **1567 行**，去重后 **578 个 (taxon, mutation) 组合**。

## 2. 跨源突变重叠（distinct mutation descriptor 交集）

| source A | source B | Escherichia coli | Klebsiella pneumoniae |
|---|---|---|---|
| amrfinderplus_db | amrfinderplus_db | 305 | 125 |
| amrfinderplus_db | ndaro | 304 | 124 |
| amrfinderplus_db | pointfinder_db | 75 | 10 |
| ndaro | ndaro | 313 | 132 |
| ndaro | pointfinder_db | 75 | 10 |
| pointfinder_db | pointfinder_db | 110 | 106 |

## 3. 分药 Top（catalog 行数）

| taxon | drug | catalog rows | distinct mutations |
|---|---|---|---|
| Escherichia coli | quinolone | 161 | 81 |
| Klebsiella pneumoniae | colistin | 119 | 60 |
| Escherichia coli | colistin | 71 | 36 |
| Escherichia coli | tetracycline | 59 | 31 |
| Escherichia coli | nalidixic acid | 58 | 50 |
| Klebsiella pneumoniae | tigecycline | 58 | 39 |
| Escherichia coli | rifampin | 54 | 28 |
| Klebsiella pneumoniae | carbapenem | 54 | 37 |
| Escherichia coli | ampicillin | 53 | 33 |
| Escherichia coli | ciprofloxacin | 50 | 47 |
| Escherichia coli | chloramphenicol | 44 | 23 |
| Escherichia coli | nitrofurantoin | 44 | 23 |
| Klebsiella pneumoniae | cephalosporins | 42 | 42 |
| Klebsiella pneumoniae | quinolone | 39 | 20 |
| Escherichia coli | cephalosporin | 30 | 15 |

## 4. AMRFinderPlus 可检测性验证（G1.5 关键）

`amrfinder -l` 支持的 organism：`Acinetobacter_baumannii, Bordetella_pertussis, Burkholderia_cepacia, Burkholderia_mallei, Burkholderia_pseudomallei, Campylobacter, Citrobacter_freundii, Clostridioides_difficile, Corynebacterium_diphtheriae, Enterobacter_asburiae, Enterobacter_cloacae, Enterococcus_faecalis, Enterococcus_faecium, Escherichia, Haemophilus_influenzae, Helicobacter_pylori, Klebsiella_oxytoca, Klebsiella_pneumoniae, Neisseria_gonorrhoeae, Neisseria_meningitidis, Pseudomonas_aeruginosa, Salmonella, Serratia_marcescens, Staphylococcus_aureus, Staphylococcus_epidermidis, Staphylococcus_pseudintermedius, Streptococcus_agalactiae, Streptococcus_pneumoniae, Streptococcus_pyogenes, Vibrio_cholerae, Vibrio_parahaemolyticus, Vibrio_vulnificus`

| test | expect | observed | result |
|---|---|---|---|
| protein_mut_plus_O | gyrA_S83L reported (POINTP) | gyrA_S83L/POINTP | PASS |
| protein_mut_no_O | 0 rows without -O | 0 rows | PASS |
| protein_wt_plus_O | 0 rows for wild type | 0 rows | PASS |
| protein_offcatalog_plus_O | 0 rows for S83C (not in DB) | 0 rows | PASS |
| kp_protein_mut_plus_O | ompK36_A21V reported (POINTP) | ompK36_A21V | PASS |
| dna_16S_plus_O | 16S_A523C reported (POINTN) | 16S_A523C | PASS |
| cds_mut_plus_O | gyrA_S83L reported (POINTX, -n input) | gyrA_S83L/POINTX | PASS |

结论要点：

- 可检测性测试 7/7 PASS
- `-O Escherichia` / `-O Klebsiella_pneumoniae` 的 point mutation 调用（带突变蛋白输入 → POINTP；省略 `-O` / 野生型 / 库外突变 → 不报）。
- 基因组（仅核苷酸输入）路径同样可用：库内 16S 突变报 POINTN；gyrA CDS 内 S83L 报 POINTX——即 `amrfinder -n contigs.fna -O <org>` 的生产路径能产出蛋白层面的点突变标签。
- 覆盖边界：**只报库内突变**（NCBI：absence of a POINT result ≠ 无突变）；蛋白突变要求与参考蛋白（WP accession）比对命中；frameshift/无义破坏以 INTERNAL_STOP/PARTIAL 等形式出现，不逐条枚举（NDARO POINT_DISRUPT 行无法逐条对应到 AMRFinder 输出）。

## 5. 突变–表型配对量级估算

口径：catalog 药名归一后与 `bvbrc_ast_raw.csv` 实测药名匹配；Tier A = 药名精确匹配，Tier B = Tier A + 药物类（QUINOLONE/CARBAPENEM/CEPHALOSPORIN/BETA-LACTAM 等）展开到该物种实测药。上界 = Σ_drug 基因组数 × 该药匹配到的突变数（假设全部基因组全携带）；期望值 = 上界 × 携带率 p（p=0.05/0.2/0.5 三档）。

| taxon | genomes | AST drugs | matched (mut,drug) A | matched B | upper A pairs | upper B pairs | expected p=0.05/0.2/0.5 |
|---|---|---|---|---|---|---|---|
| Escherichia coli | 12,912 | 99 | 424 | 1457 | 1,719,821 | 3,790,298 | 189,515 / 758,060 / 1,895,149 |
| Klebsiella pneumoniae | 9,954 | 91 | 147 | 1652 | 416,207 | 3,244,831 | 162,242 / 648,966 / 1,622,416 |

分药配对上界（Tier B，每物种 Top 15）：

**Escherichia coli**

| drug | genomes w/ AST | mutations exact (A) | mutations incl. class (B) | upper B pairs |
|---|---|---|---|---|
| gentamicin | 11,448 | 0 | 3 | 34,344 |
| ciprofloxacin | 11,143 | 47 | 87 | 969,441 |
| ceftazidime | 10,468 | 11 | 26 | 272,168 |
| cefotaxime | 9,943 | 11 | 26 | 258,518 |
| meropenem | 9,614 | 0 | 13 | 124,982 |
| piperacillin/tazobactam | 9,501 | 3 | 3 | 28,503 |
| ampicillin | 7,590 | 33 | 33 | 250,470 |
| tigecycline | 7,463 | 6 | 6 | 44,778 |
| cefuroxime | 7,377 | 0 | 15 | 110,655 |
| cefepime | 6,170 | 0 | 15 | 92,550 |
| amoxicillin/clavulanic/acid | 5,028 | 14 | 14 | 70,392 |
| imipenem | 4,901 | 0 | 13 | 63,713 |
| tobramycin | 4,477 | 2 | 2 | 8,954 |
| ceftriaxone | 4,090 | 0 | 15 | 61,350 |
| aztreonam | 4,044 | 3 | 3 | 12,132 |

**Klebsiella pneumoniae**

| drug | genomes w/ AST | mutations exact (A) | mutations incl. class (B) | upper B pairs |
|---|---|---|---|---|
| meropenem | 8,640 | 0 | 37 | 319,680 |
| ciprofloxacin | 7,323 | 11 | 34 | 248,982 |
| ceftazidime | 6,050 | 0 | 43 | 260,150 |
| cefepime | 5,544 | 0 | 43 | 238,392 |
| imipenem | 5,290 | 0 | 37 | 195,730 |
| aztreonam | 5,144 | 1 | 1 | 5,144 |
| cefoxitin | 4,803 | 0 | 43 | 206,529 |
| levofloxacin | 4,613 | 0 | 32 | 147,616 |
| ceftriaxone | 4,212 | 0 | 43 | 181,116 |
| cefotaxime | 3,781 | 0 | 43 | 162,583 |
| cefuroxime | 3,767 | 0 | 43 | 161,981 |
| tetracycline | 3,630 | 1 | 1 | 3,630 |
| ertapenem | 3,526 | 0 | 37 | 130,462 |
| tigecycline | 3,261 | 39 | 39 | 127,179 |
| cefazolin | 3,228 | 0 | 43 | 138,804 |

## 6. G1.5 结论

- 可检测性测试：7/7 PASS
- 配对上界（Tier B, 全携带假设）：7,035,129；p=0.2 期望：1,407,026
- **建议：进（GO）**（判据：可检测性测试全 PASS 且 p=0.2 期望配对 ≥ 10,000）
