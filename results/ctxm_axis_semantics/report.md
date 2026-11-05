# CTX-M A 轴反向：presence_margin 在该家族里到底承载了什么（2026-11-05，m4air 本地）

> **定位（descriptive，纯分析）**：本报告只读 `results/prereg_confirm/` 已落盘的三份 per-genome 面与对照表，**不训练任何新模型、不改任何预注册判据、不重写任何已确认判定**。所有区间是 cell 分层 bootstrap 的描述性百分位区间（B=2000，seed=42），不作检验证据。已确认的 CTX-M A 轴 SIGNAL（β=+0.8599，CI [+0.2138,+1.5077]）**原样成立**；本报告只回答「这个正号由什么承载」。

## 0. 口径、锚点与数据面

- 数据面：`shv_ctxm_newaxis_per_genome.csv`（SHV/CTX-M）与 `tem_newaxis_per_genome.csv`（TEM），`model==logreg`、`half==1`；A 轴定义沿用 `|score_presence - 0.5|`，逐行核对通过。
- CTX-M 群归属：AMRFinder `allele_name` 的 `CTX-M-<n>` 解析 → B4b.2c 冻结的四原型归属（`shv_ctxm_newaxis_provenance.json`）；库存中 8649 条编号调用、131 条裸家族调用（`blaCTX-M`，不参与归群）。

| check | expected | actual | pass | note |
|---|---|---|---|---|
| ctxm_rows | 644 | 644 | PASS | stored half1 logreg face |
| ctxm_genomes | 199 | 199 | PASS | stored half1 logreg face |
| ctxm_cells | 7 | 7 | PASS | stored half1 logreg face |
| ctxm_margin_recompute | max|diff| <= 1e-12 | 0.000e+00 | PASS | presence_margin == |score_presence - 0.5| |
| ctxm_h1_beta_reproduce | 0.8599282315083795 | 0.8599282315 | PASS | cell-demeaned OLS on the stored face (B4b.2b/2c H1) |
| ctxm_h1_n_reproduce | 644 | 644 | PASS | stored H1 n_rows |
| shv_rows | 1067 | 1067 | PASS | stored half1 logreg face |
| shv_genomes | 470 | 470 | PASS | stored half1 logreg face |
| shv_cells | 9 | 9 | PASS | stored half1 logreg face |
| shv_margin_recompute | max|diff| <= 1e-12 | 0.000e+00 | PASS | presence_margin == |score_presence - 0.5| |
| shv_h1_beta_reproduce | -0.1413675428490138 | -0.1413675428 | PASS | cell-demeaned OLS on the stored face (B4b.2b/2c H1) |
| shv_h1_n_reproduce | 1067 | 1067 | PASS | stored H1 n_rows |
| tem_rows | 5198 | 5198 | PASS | stored half1 logreg face |
| tem_genomes | 1321 | 1321 | PASS | stored half1 logreg face |
| tem_cells | 9 | 9 | PASS | stored half1 logreg face |
| tem_margin_recompute | max|diff| <= 1e-12 | 0.000e+00 | PASS | presence_margin == |score_presence - 0.5| |
| tem_h1_beta_reproduce | -0.7963841122568786 | -0.7963841123 | PASS | cell-demeaned OLS on the stored face (B4b.2b/2c H1) |
| tem_h1_n_reproduce | 5198 | 5198 | PASS | stored H1 n_rows |
| ctxm_group_encoding_reproduce | 0 | 0 | PASS | allele_name-derived group == stored lineage_class for every genome |
| ctxm_group_parse_alignment | 0 | 0 | PASS | allele_name token matches gene_symbol token |

## 1. 两族的 `presence_margin` 分布并不在同一 regime

| family | rows | genomes | cells | presence 中位 | >0.5 占比 | margin 中位 | margin IQR | 低方差 cell 行占比 | 耐药率 | mean rescue |
|---|---|---|---|---|---|---|---|---|---|---|
| CTX-M | 644 | 199 | 7 | 0.083 | 18.9% | 0.446 | 0.063 | 0.0% | 62.1% | -0.019 |
| SHV | 1067 | 470 | 9 | 0.592 | 52.4% | 0.143 | 0.230 | 0.5% | 23.6% | -0.205 |
| TEM | 5198 | 1321 | 9 | 0.354 | 42.6% | 0.462 | 0.203 | 33.7% | 18.6% | -0.082 |

- **有符号 presence 分数的家族差异是结构性的**：CTX-M 只有 18.9% 的行落在 0.5 以上，TEM 42.6%、SHV 52.4%。`presence_margin` 是**无符号折叠**：在 0.5 以下，margin 变大 = presence 更接近 0；在 0.5 以上，margin 变大 = presence 更接近 1。两半混合了相反方向的机制。
- **近退化方差 cell**（cell 内 margin sd < 0.01）：TEM 有 4 个 cell、占 33.7% 的行；CTX-M 有 0 个、占 0.0%。这些 cell 的 cell 内 margin 几乎没有可读剂量，却仍能对原始尺度 OLS 贡献杠杆——所以下面同时报冻结尺度 β 与 cell 内 z 尺度 β。

## 2. A 轴方向：原始尺度 vs cell 内 z 尺度 vs 群固定效应

| family | 模型 | n | β | 95% 区间 | Spearman ρ |
|---|---|---|---|---|---|
| CTX-M | raw_cell_demeaned | 644 | +0.8599 | [+0.1930,+1.4840] | +0.164 |
| CTX-M | z_within_cell | 644 | +0.0601 | [-0.0140,+0.1309] | NA |
| CTX-M | group_fe_raw | 644 | -0.0070 | [-0.6128,+0.5994] | NA |
| CTX-M | group_fe_z | 644 | -0.0170 | [-0.0855,+0.0485] | NA |
| SHV | raw_cell_demeaned | 1067 | -0.1414 | [-0.4597,+0.1564] | -0.052 |
| SHV | z_within_cell | 1062 | -0.0471 | [-0.0981,+0.0043] | NA |
| SHV | group_fe_raw | 1067 | -0.1732 | [-0.4758,+0.1266] | NA |
| SHV | group_fe_z | 1062 | -0.0494 | [-0.1028,+0.0037] | NA |
| TEM | raw_cell_demeaned | 5198 | -0.7964 | [-0.9713,-0.6303] | -0.250 |
| TEM | z_within_cell | 5194 | -0.3615 | [-0.3898,-0.3350] | NA |
| TEM | group_fe_raw | 5198 | -0.8050 | [-0.9742,-0.6411] | NA |
| TEM | group_fe_z | 5194 | -0.3599 | [-0.3878,-0.3334] | NA |

- **TEM 的负向在所有尺度上都成立**：原始 β=-0.7964 [-0.9713,-0.6303]，z β=-0.3615 [-0.3898,-0.3350]，群固定效应原始 β=-0.8050 [-0.9742,-0.6411]。
- **CTX-M 的正向只在冻结尺度上出现**：原始 β=+0.8599 [+0.1930,+1.4840]，但 cell 内 z β=+0.0601 [-0.0140,+0.1309]；在 cell 去均值之上再加群固定效应，原始 β=-0.0070 [-0.6128,+0.5994]、z β=-0.0170 [-0.0855,+0.0485]。
- **SHV 在冻结尺度是 null**（β=-0.1414 [-0.4597,+0.1564]），z 尺度 -0.0471 [-0.0981,+0.0043]，不再解读为方向发现。

### 2.1 按 0.5 的哪一侧分层

| family | side | n | 原始 β | 95% 区间 | z β | 95% 区间 |
|---|---|---|---|---|---|---|
| CTX-M | below_half | 522 | +1.540 | [+0.891,+2.170] | +0.223 | [+0.134,+0.312] |
| CTX-M | above_half | 122 | -21.372 | [-26.217,-17.938] | -0.634 | [-0.777,-0.532] |
| SHV | below_half | 508 | +0.081 | [-0.304,+0.464] | -0.015 | [-0.110,+0.081] |
| SHV | above_half | 559 | -0.702 | [-1.146,-0.240] | -0.076 | [-0.123,-0.029] |
| TEM | below_half | 2984 | -3.243 | [-3.437,-3.064] | -0.733 | [-0.773,-0.698] |
| TEM | above_half | 2214 | +3.002 | [+2.822,+3.183] | +0.152 | [+0.091,+0.213] |

两侧的符号并不按家族稳定排列（CTX-M/SHV 的下半侧为正、上半侧为负；TEM 相反），说明「折叠后的 margin」与救援贡献的关系取决于该家族在该cell 里把哪一类基因组放在哪一侧，而不是一个家族级的固定语义。

## 3. 关键检验：CTX-M 群内效应是否仍然为正

| 群 | n_rows | n_genomes | mean margin | mean presence | 耐药率 | mean rescue | 原始 β | 95% 区间 | z β | 95% 区间 | small-n |
|---|---|---|---|---|---|---|---|---|---|---|---|
| CTX-M-1 | 385 | 125 | +0.418 | +0.242 | 68.1% | -0.156 | -0.322 | [-0.935,+0.251] | +0.119 | [+0.032,+0.199] | 否 |
| CTX-M-2 | 3 | 1 | +0.457 | +0.356 | 100.0% | -0.459 | NA | [NA,NA] | NA | [NA,NA] | 是 |
| CTX-M-9 | 230 | 66 | +0.443 | +0.234 | 52.6% | +0.220 | -1.924 | [-5.248,+0.849] | -0.208 | [-0.437,-0.002] | 否 |
| none | 26 | 7 | +0.434 | +0.308 | 53.8% | -0.060 | -4.064 | [-13.234,+3.641] | -0.212 | [-0.475,+0.064] | 是 |

- **群内效应塌掉**：两个可估群的点估计都是负的（CTX-M-1 -0.322；CTX-M-9 -1.924），95% 区间都跨 0；群+cell 双去均值后原始 β=-0.0070 [-0.6128,+0.5994]。（对照：未分群的冻结值 +0.8599。）
- **精确分解**（cell×群区块）：合并分子 +0.8599 的 β 中，区块间项占 151.0%，区块内项占 -51.0%；区块内 β=-0.5150。即**正号全部来自群×cell 区块之间的均值差**，区块内部方向为负。
- **单格留一**：CTX-M 的 7 个 cell 中剔除任一格后 β 符号翻转的有 1 个（Escherichia coli|cefotaxime；剔除后 β=-0.599）。原始正号不是 7 格共同支持的剂量关系。

驱动区块（按对合并分子的贡献绝对值）：

| cell | 群 | n | 耐药率 | mean margin 残差 | mean rescue 残差 | 分子贡献 | 占合并分子 |
|---|---|---|---|---|---|---|---|
| Escherichia coli | cefotaxime|CTX-M-1 | 93 | 100.0% | -0.0161 | -0.1781 | +0.9482 | +86.5% |
| Escherichia coli | piperacillin/tazobactam|CTX-M-1 | 87 | 0.0% | -0.0213 | -0.1920 | -0.7875 | -71.8% |
| Escherichia coli | ceftazidime|CTX-M-1 | 81 | 88.9% | +0.0051 | -0.0334 | +0.7011 | +63.9% |
| Escherichia coli | cefotaxime|CTX-M-9 | 45 | 93.3% | +0.0309 | +0.3510 | +0.6934 | +63.2% |

## 4. 对照物：TEM 与 SHV 的子群

| family | 子群 | n_rows | n_genomes | 原始 β | 95% 区间 | z β | 95% 区间 | small-n |
|---|---|---|---|---|---|---|---|---|
| TEM | ESBL | 46 | 10 | -1.002 | [-5.620,+2.552] | -0.366 | [-0.638,-0.112] | 否 |
| TEM | IRT | 171 | 46 | -0.049 | [-0.922,+0.848] | -0.140 | [-0.264,-0.016] | 否 |
| TEM | broad_spectrum | 4882 | 1241 | -0.841 | [-1.002,-0.651] | -0.371 | [-0.398,-0.342] | 否 |
| TEM | none | 78 | 21 | -1.336 | [-2.404,-0.151] | -0.423 | [-0.603,-0.246] | 否 |
| TEM | other | 21 | 3 | +0.415 | [+0.415,+0.415] | NA | [NA,NA] | 是 |
| SHV | ESBL | 187 | 54 | +0.581 | [-0.023,+1.112] | +0.016 | [-0.163,+0.190] | 否 |
| SHV | IRT | 8 | 2 | NA | [NA,NA] | NA | [NA,NA] | 是 |
| SHV | broad_spectrum | 776 | 369 | -0.703 | [-1.213,-0.224] | -0.089 | [-0.166,-0.029] | 否 |
| SHV | none | 79 | 33 | -0.010 | [-2.668,+3.859] | +0.242 | [-0.494,+0.582] | 否 |
| SHV | other | 17 | 12 | NA | [NA,NA] | NA | [NA,NA] | 否 |

- TEM 的负号在其主导类 broad_spectrum 内仍然成立（β=-0.841 [-1.002,-0.651]），ESBL 子群只有 10 个基因组（β=-1.002，区间宽到不可读），不构成对照证据。
- SHV 唯一指向 CTX-M 方向的子群是 ESBL（n_genomes=54，β=+0.581 [-0.023,+1.112]），但区间含 0，只能记为「方向提示、未成立」，不能当作「ESBL 语义」的证据。

## 5. margin 构成分解：presence 列本身 vs 参考距离

margin 按定义只含 presence 分数（`|p-0.5|`），所以问题是：家族内「越偏离参考」是否随 margin 一起变。

| family | 轴 | n | Spearman ρ | 95% 区间 |
|---|---|---|---|---|
| CTX-M | reference_distance | 618 | -0.178 | [-0.247,-0.106] |
| CTX-M | n_mut | 618 | -0.178 | [-0.247,-0.106] |
| CTX-M | oov_fraction | 644 | -0.006 | [-0.069,+0.058] |
| SHV | reference_distance | 958 | +0.003 | [-0.067,+0.070] |
| SHV | n_mut | 988 | -0.011 | [-0.075,+0.053] |
| SHV | oov_fraction | 1052 | +0.145 | [+0.093,+0.197] |
| TEM | reference_distance | 5120 | +0.034 | [+0.004,+0.063] |
| TEM | n_mut | 5120 | +0.034 | [+0.004,+0.063] |
| TEM | oov_fraction | 5183 | +0.055 | [+0.030,+0.079] |

- **CTX-M 内 margin 与参考距离是负相关**（ρ=-0.178，区间 [-0.247,-0.106]）：margin 越大，基因组反而**越接近**参考等位，与「margin 大 = 越偏离参考的 ESBL」的假设方向相反。
- 群固定效应联合模型里，margin 的系数 +0.0121 [-0.0530,+0.0763]、参考距离的系数 -0.0928 [-0.5506,+0.3610]——两侧都跨 0，即群内既没有 margin 剂量、也没有参考距离剂量。

### 5.1 margin 五分位桶（cell 内分桶）：margin 是否标记耐药率

| family | side | bin | n | margin 区间 | presence 均值 | 耐药率 | cell 去均值 rescue | 95% 区间 |
|---|---|---|---|---|---|---|---|---|
| CTX-M | above_half | 0 | 25 | 0.400–0.445 | 0.921 | 100.0% | -0.0000 | [-0.0200,+0.0400] |
| CTX-M | above_half | 1 | 24 | 0.448–0.448 | 0.948 | 100.0% | +0.0000 | [-0.1042,+0.0833] |
| CTX-M | above_half | 2 | 25 | 0.448–0.448 | 0.948 | 100.0% | +0.0000 | [-0.1000,+0.1000] |
| CTX-M | above_half | 3 | 24 | 0.451–0.470 | 0.960 | 95.8% | +0.0000 | [-0.0925,+0.0925] |
| CTX-M | above_half | 4 | 24 | 0.470–0.480 | 0.972 | 100.0% | +0.0000 | [+0.0000,+0.0000] |
| CTX-M | below_half | 0 | 107 | 0.251–0.460 | 0.144 | 52.3% | +0.0000 | [-0.0402,+0.0509] |
| CTX-M | below_half | 1 | 104 | 0.332–0.481 | 0.097 | 56.7% | +0.0000 | [-0.0561,+0.0541] |
| CTX-M | below_half | 2 | 104 | 0.393–0.488 | 0.062 | 53.8% | +0.0000 | [-0.0505,+0.0516] |
| CTX-M | below_half | 3 | 104 | 0.423–0.488 | 0.047 | 51.9% | +0.0000 | [-0.0540,+0.0487] |
| CTX-M | below_half | 4 | 103 | 0.426–0.494 | 0.033 | 52.4% | +0.0000 | [-0.0780,+0.0785] |
| SHV | above_half | 0 | 113 | 0.092–0.092 | 0.592 | 27.4% | -0.0000 | [-0.0626,+0.0608] |
| SHV | above_half | 1 | 112 | 0.092–0.092 | 0.592 | 3.6% | -0.0000 | [-0.0679,+0.0738] |
| SHV | above_half | 2 | 111 | 0.092–0.092 | 0.592 | 0.0% | +0.0000 | [-0.0655,+0.0645] |
| SHV | above_half | 3 | 112 | 0.092–0.178 | 0.604 | 17.9% | +0.0000 | [-0.0651,+0.0664] |
| SHV | above_half | 4 | 111 | 0.092–0.217 | 0.662 | 67.6% | -0.0000 | [-0.0433,+0.0479] |
| SHV | below_half | 0 | 104 | 0.000–0.496 | 0.308 | 60.6% | +0.0000 | [-0.0363,+0.0402] |
| SHV | below_half | 1 | 101 | 0.073–0.497 | 0.194 | 32.7% | -0.0000 | [-0.0548,+0.0623] |
| SHV | below_half | 2 | 102 | 0.207–0.497 | 0.189 | 13.7% | +0.0000 | [-0.0697,+0.0618] |
| SHV | below_half | 3 | 101 | 0.207–0.497 | 0.188 | 9.9% | +0.0000 | [-0.0666,+0.0703] |
| SHV | below_half | 4 | 100 | 0.207–0.497 | 0.185 | 2.0% | +0.0000 | [-0.0741,+0.0698] |
| TEM | above_half | 0 | 512 | 0.001–0.498 | 0.811 | 35.7% | -0.0000 | [-0.0105,+0.0115] |
| TEM | above_half | 1 | 432 | 0.105–0.499 | 0.882 | 41.9% | +0.0000 | [-0.0145,+0.0133] |
| TEM | above_half | 2 | 412 | 0.150–0.499 | 0.895 | 43.4% | -0.0000 | [-0.0124,+0.0130] |
| TEM | above_half | 3 | 408 | 0.172–0.499 | 0.932 | 41.7% | -0.0000 | [-0.0125,+0.0132] |
| TEM | above_half | 4 | 448 | 0.180–0.499 | 0.939 | 40.8% | -0.0000 | [-0.0207,+0.0210] |
| TEM | below_half | 0 | 528 | 0.003–0.498 | 0.156 | 1.1% | +0.0000 | [-0.0123,+0.0120] |
| TEM | below_half | 1 | 607 | 0.097–0.499 | 0.154 | 1.8% | +0.0000 | [-0.0186,+0.0213] |
| TEM | below_half | 2 | 628 | 0.146–0.499 | 0.140 | 4.0% | -0.0000 | [-0.0107,+0.0123] |
| TEM | below_half | 3 | 631 | 0.169–0.499 | 0.131 | 1.4% | -0.0000 | [-0.0090,+0.0106] |
| TEM | below_half | 4 | 588 | 0.181–0.499 | 0.093 | 3.1% | -0.0000 | [-0.0158,+0.0168] |

### 5.2 逐格 presence AUROC 与 margin 几何

| family | cell | n | 耐药率 | presence AUROC | margin 均值 | margin sd | 格内 β | 留一后 β | 低方差 |
|---|---|---|---|---|---|---|---|---|---|
| CTX-M | Escherichia coli|ampicillin | 122 | 99.2% | +0.410 | 0.449 | 0.0177 | -21.372 | +1.540 | 否 |
| CTX-M | Escherichia coli|aztreonam | 24 | 54.2% | +0.499 | 0.459 | 0.0167 | -17.861 | +0.955 | 否 |
| CTX-M | Escherichia coli|cefotaxime | 141 | 96.5% | +0.792 | 0.431 | 0.0464 | +5.569 | -0.599 | 否 |
| CTX-M | Escherichia coli|ceftazidime | 125 | 67.2% | +0.594 | 0.419 | 0.0296 | +4.404 | +0.530 | 否 |
| CTX-M | Escherichia coli|ceftriaxone | 45 | 95.6% | +0.444 | 0.452 | 0.0247 | +17.680 | +0.499 | 否 |
| CTX-M | Escherichia coli|ertapenem | 41 | 4.9% | +0.356 | 0.478 | 0.0149 | -28.272 | +1.065 | 否 |
| CTX-M | Escherichia coli|piperacillin/tazobactam | 146 | 0.7% | +0.087 | 0.387 | 0.0736 | -0.458 | +2.971 | 否 |
| SHV | Escherichia coli|aztreonam | 6 | 16.7% | +0.567 | 0.458 | 0.0108 | -11.065 | -0.139 | 否 |
| SHV | Escherichia coli|cefotaxime | 47 | 19.1% | +0.554 | 0.343 | 0.0507 | -1.575 | -0.071 | 否 |
| SHV | Escherichia coli|ceftazidime | 45 | 24.4% | +0.595 | 0.464 | 0.0312 | -0.260 | -0.139 | 否 |
| SHV | Escherichia coli|ertapenem | 5 | 0.0% | +1.000 | 0.497 | 0.0004 | +0.000 | -0.141 | 是 |
| SHV | Escherichia coli|piperacillin/tazobactam | 43 | 11.6% | +0.429 | 0.456 | 0.0150 | -0.917 | -0.138 | 否 |
| SHV | Klebsiella pneumoniae|aztreonam | 143 | 39.9% | +0.857 | 0.122 | 0.0464 | -0.488 | -0.094 | 否 |
| SHV | Klebsiella pneumoniae|ceftazidime | 416 | 17.5% | +0.822 | 0.104 | 0.0315 | -0.861 | -0.001 | 否 |
| SHV | Klebsiella pneumoniae|ceftriaxone | 180 | 32.8% | +0.862 | 0.171 | 0.0689 | +0.552 | -0.494 | 否 |
| SHV | Klebsiella pneumoniae|piperacillin/tazobactam | 182 | 20.3% | +0.764 | 0.291 | 0.0659 | -0.140 | -0.142 | 否 |
| TEM | Escherichia coli|ampicillin | 900 | 97.8% | +0.469 | 0.498 | 0.0009 | -224.580 | -0.783 | 是 |
| TEM | Escherichia coli|aztreonam | 187 | 1.6% | +0.274 | 0.242 | 0.1200 | -2.282 | -0.379 | 否 |
| TEM | Escherichia coli|cefotaxime | 1014 | 0.9% | +0.632 | 0.343 | 0.0635 | +3.566 | -2.992 | 否 |
| TEM | Escherichia coli|ceftazidime | 1129 | 0.8% | +0.617 | 0.141 | 0.0676 | -2.793 | +0.663 | 否 |
| TEM | Escherichia coli|ceftriaxone | 94 | 3.2% | +0.563 | 0.466 | 0.0185 | +7.301 | -0.818 | 否 |
| TEM | Escherichia coli|meropenem | 850 | 0.1% | +0.658 | 0.498 | 0.0010 | -330.458 | -0.774 | 是 |
| TEM | Escherichia coli|piperacillin/tazobactam | 1020 | 5.9% | +0.438 | 0.471 | 0.0157 | -14.155 | -0.514 | 否 |
| TEM | Klebsiella pneumoniae|aztreonam | 2 | 50.0% | +0.500 | 0.099 | 0.0000 | NA | -0.796 | 是 |
| TEM | Klebsiella pneumoniae|ceftazidime | 2 | 50.0% | +0.500 | 0.353 | 0.0000 | NA | -0.796 | 是 |

- presence AUROC 的 cell 级读数（来自既有 delta 表）与 margin 的 cell 级几何并不一一对应：例如 CTX-M 的 cefotaxime 格 presence AUROC 中上，但该格正是驱动冻结尺度正号的主区块；presence AUROC 高不等于「presence 分数在格内没有可折叠的变异」。

## 6. 三选一判定（预先声明的判据，自动生成）

**判定：SEMANTIC_DRIFT_NOT_SUPPORTED**

判据说明：群内剂量关系未成立（或方向为负），且群间/分块成分或单格留一法给出可量化的替代来源。

| 判据 | 阈值 | 实测 | 满足 |
|---|---|---|---|
| 群内 CTX-M 剂量关系（group-FE z，CI_lo） | > 0 | -0.0855 | 否 |
| margin↔参考距离（ρ，CI_lo） | > 0 | -0.247 | 否 |
| 替代来源已量化（区块间占比≥50% 且区块内 β≤0，或留一翻号≥1） | 是 | 区块间 151.0%、区块内 β=-0.5150、留一翻号 1 | 是 |

### 6.1 支持判定的证据数字

1. **群内不成立**：CTX-M 群内（group FE）z β=-0.0170 [-0.0855,+0.0485]、原始 β=-0.0070 [-0.6128,+0.5994]；两个可估群的点估计均为负（-0.322 / -1.924）。
2. **假设方向反了**：CTX-M 内 margin 与参考距离 ρ=-0.178 [-0.247,-0.106]，margin 越大越接近参考，而不是越偏离。
3. **替代来源可量化**：cell×群区块间项占合并分子的 151.0%，区块内项占 -51.0%（区块内 β=-0.5150）；剔除 Escherichia coli|cefotaxime 格后 β 从 +0.8599 变为 -0.599。
4. 因此 CTX-M 的 A 轴正号**不能**读成「margin 在 ESBL 全功能家族里改指参考发散度」；它更像是群×cell 组成差异（外加减杠杆的尺度效应）的合并产物。**这不改写预注册的 SIGNAL 判定**，只是给该判定加一条描述性限定：该信号不是群内剂量关系。

## 7. 限制

- descriptive only: no new model, no new preregistered gate, no p-value used as evidence; every interval is a percentile bootstrap over cells (B=2000, seed=42)
- the confirmed CTX-M A-axis SIGNAL (beta=+0.8599, CI [+0.2138, +1.5077]) stands exactly as preregistered; this report only re-reads what carries the sign
- presence_margin is |score_presence - 0.5| by definition, so a margin slope is a fold of the signed presence slope: the two halves of the score range mix opposite mechanisms
- cells with a near-degenerate margin spread (sd < 0.01) carry almost no within-cell dose information but can still dominate a raw-scale OLS; the within-cell z slope is reported beside the frozen-scale slope for that reason
- CTX-M strata come from the frozen B4b.2c prototype assignment reached through the AMRFinder allele_name parse; the group axis there was pre-registered as descriptive, not confirmatory
- the 7 CTX-M cells / 199 half1 genomes are a small, non-independent face; cell-stratified bootstrapping does not create independence
- SHV and TEM are K. pneumoniae-heavy and E. coli-only respectively; family comparisons remain confounded by species composition
- 参考距离用 `mean_seqdist`（既有面里的参考距离列），它本身是冻结协议的产物，不是本报告新算的；`mean_n_mut` 是旧轴，二者在 CTX-M 内高度相关，不作为独立证据。
- 群固定效应只吸收群级均值，不吸收群×cell 的交互；因此 3 节的区块分解是必要的补充，而不是重复。
- 本报告不做等位功能→表型的因果推断，也不对 CTX-M 群结构作谱系确认
（该轴在预注册时已降级为 descriptive）。

## 8. 产物

| 文件 | 内容 |
|---|---|
| `per_genome_annotated.csv` | 三家族 half1 logreg 逐行标注（margin、side、群、cell 内 z、cell margin 离散度、低方差标记） |
| `lineage_group_breakdown.csv` | 家族 / 0.5 侧 / 谱系群的样本量与原始、z 两套 β |
| `axis_fits.csv` | 家族级四套拟合（原始、z、群 FE 原始、群 FE z）及分侧拟合 |
| `block_decomposition.csv` | 每家族 cell×群区块的精确 between/within 分解 |
| `block_contributions.csv` | 每个 cell×群区块对合并分子的贡献 |
| `leave_one_cell_out.csv` | 逐 cell 留一的 β 与翻号标记 |
| `margin_bins.csv` | cell 内 margin 五分位的耐药率与 cell 去均值救援 |
| `cells_annotated.csv` | 逐格 presence/embedding AUROC、margin 几何、格内 β、留一 β |
| `fig_ctxm_axis_semantics.png` | presence 分布、margin 分布、分层 β 森林图（已生成） |
| `provenance.json` | 输入/输出 sha256、锚点、参数、判定与红线 |

每个产物带 `.sha256` sidecar；本脚本只写 `results/ctxm_axis_semantics/`。

---

生成：`experiments/ctxm_axis_semantics.py`，2026-11-05T00:40:42+00:00；descriptive 定位，未做 git commit/push。
