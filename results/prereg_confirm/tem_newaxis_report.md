# B4b.2b TEM 新轴盲态预注册确认（2026-11-04，m4air 本地）

> 计划：`results/prereg_confirm/prereg_tem_newaxis.md`（假设/判据/排除/数据面已冻结；脚本 sha256 在确认前一次性回填，见计划「修订记录」）。数据面 = `family_era_matched_tem` × `status==OK` × `model==logreg` × `half==1`（`sha256(genome_id)%2==1`）。**cell-level 非独立（与 B/B2/B3/B4-2 同 OK 格）、genome-level resample（与 B4-2 同 half1 面、不同轴）**。rf/xgb 仅描述，`canonical_status=pending_canonical_win4070`。

## 0. 冻结锚点与 fail-closed 自洽

- 计划 sha256：`3a8223b52a0157d96193fafdd9b5ad67a90512dc1f66a6bf528c03a27c28be73`
- 脚本 sha256（计划内嵌、确认前校验通过）：`8d3382381f9a1a5d4ad3dd53553d0c72cd1d231d2b982c72face2c1fcd91935e`
- 计划文本含占位符 `PENDING_CODE_SHA256`：是

| check | expected | actual | pass | note |
|---|---|---|---|---|
| family_ok_rows | 24 | 24 | PASS | B4-2 headline anchor |
| family_flips | 10 | 10 | PASS | B4-2 headline anchor |
| era_ok_rows | 7 | 7 | PASS | B4-2 headline anchor |
| era_flips | 2 | 2 | PASS | B4-2 headline anchor |
| shv_ok_rows | 9 | 9 | PASS | B4-2 headline anchor |
| tem_ok_rows | 9 | 9 | PASS | B4-2 headline anchor |
| pip_tazo_presence | 0.145 | 0.145 | PASS | B4-2 headline anchor |
| pip_tazo_embedding | 0.959 | 0.959 | PASS | B4-2 headline anchor |
| tem_ok_cells_logreg | 9 | 9 | PASS | stored delta CSV |
| tem_repro_cells | 9 cells tol 1e-06 | 9/9 pass; max|diff|=5.551e-17 | PASS | mean(rescue_contrib) == stored delta_auroc per OK cell |
| tem_contrib_recompute | max|diff| <= 1e-09 | 1.110e-16 | PASS | pairwise_delta_contributions from stored scores == stored rescue_contrib |
| half_column_consistency | all rows | exact | PASS | sha256(genome_id) last byte % 2 (B4-1 formula) |
| lineage_encoding_nonempty | >0 labeled-TEM genomes | 9480 labeled; 21 half1 genomes unmapped (-> none) | PASS | unmapped genomes are class 'none', rows are never dropped (plan 4.3) |
| half1_rows | >0 | 5198 | PASS | confirmation surface (plan 3 / 4.2) |
| score_presence_nan | 0 | 0 | PASS | axis A needs the in-run presence score |

确认半（half1）logreg 行数 5198、基因组 1321 个、格 9 个；复现锚：每个 TEM OK 格的 `mean(rescue_contrib)` 与存储 `delta_auroc`一致（tol 1e-6），且由存储分数重算的 pairwise 贡献与存储 `rescue_contrib` 列一致（tol 1e-9）。

## 1. 臂级判定（冻结措辞）

- **H1 主轴 A（presence_margin，双侧）**：**SIGNAL**，β=-0.7964 CI=[-0.9708,-0.6236]，方向=negative，n=5198（B=10000, seed=42），Spearman ρ=-0.250（p=4.84e-75），形态=inconclusive
- **H2 主轴 B（谱系 one-hot，基线 broad_spectrum，双侧）**：**SIGNAL**，方向=positive，驱动类=['IRT', 'ESBL']，合格类数=3/4，`degenerate_small_n` 类=['other']（阈值 n_genomes<10）
- **H3 次轴（mean_n_mut，B4-2 原判据重述，不进门）**：PASS，β=+0.1603 CI=[+0.1177,+0.2093]，median=+0.0000、零值占比=95.3%、n=5120——轴退化事实与 B4-2 记录一致，本条仅对照
- **臂级总判定：SIGNAL**（信号轴=A_presence_margin+B_tem_lineage_onehot，退化轴=none）

## 2. H2 类效应与类样本量（plan 3.2.5 强制表）

| class | n_genomes | n_rows | coef | 95% CI | 不含0 | degenerate_small_n | 类内 mean rescue | 正贡献占比 |
|---|---|---|---|---|---|---|---|---|
| IRT | 46 | 171 | +0.3367 | [+0.2618,+0.4088] | 是 | 否 | +0.2304 | 0.649 |
| ESBL | 10 | 46 | +0.2231 | [+0.0350,+0.4055] | 是 | 否 | +0.1178 | 0.543 |
| other | 3 | 21 | +0.0569 | [-0.0978,+0.2053] | 否 | 是 | +0.0066 | 0.571 |
| none | 21 | 78 | +0.1035 | [-0.0192,+0.2278] | 否 | 否 | +0.0155 | 0.397 |

基线类 `broad_spectrum`（被 drop 的参照）：n_genomes=1241、n_rows=4882、类内 mean rescue=-0.0973；类优先级 IRT > ESBL > other > broad_spectrum（多等位基因组取最高优先级），`none` = 无有标签 TEM 等位（含无 inventory 映射）。

### 2.1 格 × 类样本量（防「一个 n=3 的类被读成主结论」）

| cell | class | n_rows | n_genomes | mean_rescue | 正贡献占比 |
|---|---|---|---|---|---|
| Escherichia coli|ampicillin | ESBL | 8 | 6 | +0.3680 | 0.750 |
| Escherichia coli|ampicillin | IRT | 19 | 11 | +0.3836 | 0.947 |
| Escherichia coli|ampicillin | broad_spectrum | 854 | 34 | -0.1115 | 0.433 |
| Escherichia coli|ampicillin | none | 16 | 10 | +0.1836 | 0.562 |
| Escherichia coli|ampicillin | other | 3 | 1 | +0.1778 | 1.000 |
| Escherichia coli|aztreonam | ESBL | 1 | 1 | +1.0000 | 1.000 |
| Escherichia coli|aztreonam | IRT | 6 | 3 | +0.5556 | 0.833 |
| Escherichia coli|aztreonam | broad_spectrum | 174 | 6 | +0.2315 | 0.707 |
| Escherichia coli|aztreonam | none | 3 | 2 | +0.5556 | 1.000 |
| Escherichia coli|aztreonam | other | 3 | 1 | +0.3333 | 1.000 |
| Escherichia coli|cefotaxime | ESBL | 9 | 7 | -0.2356 | 0.333 |
| Escherichia coli|cefotaxime | IRT | 41 | 13 | +0.2739 | 0.854 |
| Escherichia coli|cefotaxime | broad_spectrum | 949 | 19 | -0.3002 | 0.139 |
| Escherichia coli|cefotaxime | none | 12 | 6 | +0.2083 | 0.750 |
| Escherichia coli|cefotaxime | other | 3 | 1 | +0.1111 | 1.000 |
| Escherichia coli|ceftazidime | ESBL | 10 | 8 | +0.0548 | 0.700 |
| Escherichia coli|ceftazidime | IRT | 38 | 14 | +0.1494 | 0.789 |
| Escherichia coli|ceftazidime | broad_spectrum | 1061 | 21 | -0.1264 | 0.252 |
| Escherichia coli|ceftazidime | none | 17 | 7 | -0.3391 | 0.118 |
| Escherichia coli|ceftazidime | other | 3 | 1 | -0.5882 | 0.000 |
| Escherichia coli|ceftriaxone | ESBL | 2 | 1 | -0.5000 | 0.000 |
| Escherichia coli|ceftriaxone | broad_spectrum | 86 | 9 | -0.0432 | 0.221 |
| Escherichia coli|ceftriaxone | none | 3 | 2 | +0.4583 | 1.000 |
| Escherichia coli|ceftriaxone | other | 3 | 1 | +0.3750 | 1.000 |
| Escherichia coli|meropenem | ESBL | 8 | 3 | +0.6875 | 0.750 |
| Escherichia coli|meropenem | IRT | 32 | 2 | +0.4688 | 0.469 |
| Escherichia coli|meropenem | broad_spectrum | 795 | 4 | -0.1524 | 0.330 |
| Escherichia coli|meropenem | none | 12 | 2 | +0.4167 | 0.417 |
| Escherichia coli|meropenem | other | 3 | 1 | +0.0000 | 0.000 |
| Escherichia coli|piperacillin/tazobactam | ESBL | 8 | 8 | -0.1816 | 0.250 |
| Escherichia coli|piperacillin/tazobactam | IRT | 35 | 16 | -0.0897 | 0.229 |
| Escherichia coli|piperacillin/tazobactam | broad_spectrum | 959 | 55 | +0.1293 | 0.685 |
| Escherichia coli|piperacillin/tazobactam | none | 15 | 8 | -0.4339 | 0.000 |
| Escherichia coli|piperacillin/tazobactam | other | 3 | 1 | -0.3629 | 0.000 |
| Klebsiella pneumoniae|aztreonam | broad_spectrum | 2 | 1 | +0.0000 | 0.000 |
| Klebsiella pneumoniae|ceftazidime | broad_spectrum | 2 | 1 | +0.0000 | 0.000 |

## 3. H1 形态描述（五分位分箱，不进门）

| bin | pm_lo | pm_hi | n | mean rescue | CI |
|---|---|---|---|---|---|
| 0 | 0.0009 | 0.1810 | 1040 | +0.0577 | [+0.0420,+0.0732] |
| 1 | 0.1810 | 0.3787 | 1040 | -0.1315 | [-0.1441,-0.1184] |
| 2 | 0.3787 | 0.4802 | 1039 | +0.1660 | [+0.1517,+0.1802] |
| 3 | 0.4809 | 0.4988 | 1040 | +0.1791 | [+0.1618,+0.1957] |
| 4 | 0.4988 | 0.4990 | 1039 | -0.2714 | [-0.2821,-0.2599] |

形态判定（B4-1 词表）：`inconclusive`；presence_margin 轴退化检查：IQR=0.2031、非零值占比=1.000→不退化。

## 4. 次轴与次模型（描述性，不改总判定）

| model | half | n_rows | A β [CI] | A verdict | B joint verdict | B 驱动类 | seqdist β [CI] | oov β [CI] |
|---|---|---|---|---|---|---|---|---|
| rf | half1 | 5198 | +1.2207 [+1.1274,+1.3159] | SIGNAL | SIGNAL | IRT,none | +18.0285 [+3.7282,+33.9154] | +0.1327 [+0.1103,+0.1553] |
| xgb | half1 | 5198 | +0.2200 [+0.1343,+0.3035] | SIGNAL | SIGNAL | none | +6.7786 [-0.9709,+14.7035] | -0.0392 [-0.0575,-0.0211] |
| logreg | half0 | 4996 | -0.7031 [-0.8994,-0.5088] | SIGNAL | SIGNAL | IRT,none | +46.6865 [+28.5786,+67.9654] | -0.4261 [-0.4508,-0.4014] |

canonical 模型（logreg）的 mean_seqdist / mean_oov_frac：
- mean_seqdist：β=+45.8333 [+33.6633,+59.8473]，ρ=+0.098、n=5120
- mean_oov_frac：β=-0.4227 [-0.4458,-0.3995]，ρ=-0.371、n=5183

## 5. 解读（计划 §6 冻结措辞）

「TEM 臂 half1 上，替代轴对救援贡献存在非零剂量关系（轴 = 轴 A（presence_margin，方向 negative）、轴 B（谱系 one-hot，方向 positive，驱动类 ['IRT', 'ESBL']））——**cell-level 非独立、genome-level resample（与 B4-2 同面、不同轴）**；n_mut 退化问题下该信号支持『换轴后剂量-反应可检出』，**不**外推为跨实验独立复现，**不**改写 B4-2 的 n_mut 主判定。」

降权说明：类 ['other'] 的 CI 解读降权（n_genomes < 10，`degenerate_small_n`）——禁止只报显著小类。

多重比较：计划 §3.2.3 明确不做校正（与 B4b/B4-2 逐轴报告惯例一致），解读 H2 时须带此声明。

## 6. 限制

1. 格内基因组共享同一 train/test 结构，per-genome 观测非独立——推断用格内去均值 + 格内分层 bootstrap，不作独立样本检验；
2. 确认半与 B4-2 同一批 half1 基因组（同面不同轴），属 resample 确认，不是新数据面；
3. 谱系类由 AMRFinder `allele_name` 文本解析（B4b.2a 同函数），`other` 吸收所有非 IRT/ESBL/broad 解析结果；
4. `presence_margin` 只依赖 in-run presence 分数（不含测试标签），但 presence 分数本身由同一冻结协议拟合；
5. rf/xgb 本地数字 pending canonical，判定以 logreg 为准；
6. 本确认不检验 CTX-M/SHV 臂新轴、不做等位功能→表型因果、不构成跨实验独立复现。

产物 sha256 sidecar 与 provenance 见 `results/prereg_confirm/`；未做 git commit；未写 `experiments/LOG.md`。
