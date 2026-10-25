# 染色体点突变任务族（第二任务族）G1.5 证据报告

- 生成脚本：`scripts/12_chromosomal_task.py`
- AMRFinderPlus 软件：4.2.7；DB 版本：2026-08-07.1
- NDARO ReferenceGeneCatalog：2026-08-07.1，sha256 `fa41ade01712841e639c91163243bace1c34755b927e69e0c8678540268a7fd4`
- pointfinder_db：4.1.1+44ce624（`/Users/leisirui/pointfinder_db`）
- AST 输入：`data/processed/bvbrc_ast_raw.csv`（356,908 行，21,149 基因组）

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

口径：catalog 药名归一后与 `bvbrc_ast_raw.csv` 实测药名匹配，仅计 `classify_source()==confirmed_laboratory` 的 AST 行（与 `scripts/03_bvbrc_pull.py` 统计口径一致，2026-10-26 起；旧口径含 predicted/unverified 行）；Tier A = 药名精确匹配，Tier B = Tier A + 药物类（QUINOLONE/CARBAPENEM/CEPHALOSPORIN/BETA-LACTAM 等）展开到该物种实测药。上界 = Σ_drug 基因组数 × 该药匹配到的突变数（假设全部基因组全携带）；期望值 = 上界 × 携带率 p（p=0.05/0.2/0.5 三档）。

| taxon | genomes | AST drugs | matched (mut,drug) A | matched B | upper A pairs | upper B pairs | expected p=0.05/0.2/0.5 |
|---|---|---|---|---|---|---|---|
| Escherichia coli | 12,686 | 98 | 424 | 1457 | 1,689,368 | 3,722,273 | 186,114 / 744,455 / 1,861,136 |
| Klebsiella pneumoniae | 8,463 | 84 | 145 | 1564 | 365,921 | 2,582,365 | 129,118 / 516,473 / 1,291,182 |

分药配对上界（Tier B，每物种 Top 15）：

**Escherichia coli**

| drug | genomes w/ AST | mutations exact (A) | mutations incl. class (B) | upper B pairs |
|---|---|---|---|---|
| gentamicin | 11,224 | 0 | 3 | 33,672 |
| ciprofloxacin | 10,953 | 47 | 87 | 952,911 |
| ceftazidime | 10,420 | 11 | 26 | 270,920 |
| cefotaxime | 9,899 | 11 | 26 | 257,374 |
| piperacillin/tazobactam | 9,491 | 3 | 3 | 28,473 |
| meropenem | 9,433 | 0 | 13 | 122,629 |
| ampicillin | 7,431 | 33 | 33 | 245,223 |
| cefuroxime | 7,373 | 0 | 15 | 110,595 |
| tigecycline | 7,353 | 6 | 6 | 44,118 |
| cefepime | 6,027 | 0 | 15 | 90,405 |
| amoxicillin/clavulanic/acid | 4,954 | 14 | 14 | 69,356 |
| imipenem | 4,783 | 0 | 13 | 62,179 |
| tobramycin | 4,364 | 2 | 2 | 8,728 |
| ceftriaxone | 3,930 | 0 | 15 | 58,950 |
| aztreonam | 3,906 | 3 | 3 | 11,718 |

**Klebsiella pneumoniae**

| drug | genomes w/ AST | mutations exact (A) | mutations incl. class (B) | upper B pairs |
|---|---|---|---|---|
| meropenem | 7,192 | 0 | 37 | 266,104 |
| ciprofloxacin | 5,922 | 11 | 34 | 201,348 |
| ceftazidime | 5,419 | 0 | 43 | 233,017 |
| cefepime | 4,172 | 0 | 43 | 179,396 |
| imipenem | 3,917 | 0 | 37 | 144,929 |
| aztreonam | 3,832 | 1 | 1 | 3,832 |
| ceftriaxone | 3,633 | 0 | 43 | 156,219 |
| cefoxitin | 3,449 | 0 | 43 | 148,307 |
| levofloxacin | 3,274 | 0 | 32 | 104,768 |
| cefuroxime | 3,257 | 0 | 43 | 140,051 |
| cefotaxime | 3,199 | 0 | 43 | 137,557 |
| colistin | 2,770 | 60 | 60 | 166,200 |
| tigecycline | 2,748 | 39 | 39 | 107,172 |
| cefazolin | 2,666 | 0 | 43 | 114,638 |
| tetracycline | 2,337 | 1 | 1 | 2,337 |

## 6. G1.5 结论

- 可检测性测试：7/7 PASS
- 配对上界（Tier B, 全携带假设）：6,304,638；p=0.2 期望：1,260,928
- **建议：进（GO）**（判据：可检测性测试全 PASS 且 p=0.2 期望配对 ≥ 10,000）
