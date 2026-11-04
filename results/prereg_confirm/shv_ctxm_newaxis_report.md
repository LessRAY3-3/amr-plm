# B4b.2c SHV/CTX-M 新轴盲态预注册确认（2026-11-05，m4air 本地）

> 计划：`results/prereg_confirm/prereg_shv_ctxm_newaxis.md`（假设/判据/排除/数据面已冻结；脚本 sha256 在确认前一次性回填，见计划「修订记录」）。数据面 = SHV / CTX-M 两臂 × `status==OK` × `model==logreg` × `half==1`（`sha256(genome_id)%2==1`）。**cell-level 非独立（与 B/B2/B3/B4-1/B4-2 同 OK 格）、genome-level resample（与 B4-2 同 half1 面、不同轴）**。rf/xgb 未跑（`canonical=logreg`）。

## 0. 冻结锚点与 fail-closed 自洽

- 计划 sha256：`5317a4e851d8b5307bc3883725b6591ccc1df293531dac305e280c4339576e94`
- 脚本 sha256（计划内嵌、确认前校验通过）：`d7a49bdfb49175c49883bd3e2264a378a57df9b3d92acee3cbec32a00885bfdf`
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
| shv_ok_cells_logreg | 9 | 9 | PASS | stored delta CSV |
| shv_repro_cells | 9 cells tol 1e-06 | 9/9 pass; max|diff|=1.110e-16 | PASS | mean(rescue_contrib) == stored delta_auroc per OK cell |
| shv_contrib_recompute | max|diff| <= 1e-09 | 1.110e-16 | PASS | pairwise_delta_contributions from stored scores == stored rescue_contrib |
| shv_half_column_consistency | all rows | exact | PASS | sha256(genome_id) last byte % 2 (B4-1 formula) |
| shv_lineage_encoding_nonempty | >0 labeled genomes | 9273 labeled; 33 half1 genomes unmapped (-> none) | PASS | unmapped genomes are class 'none', rows are never dropped |
| shv_half1_rows | >0 | 1067 | PASS | confirmation surface (plan 3 / 4.2) |
| shv_score_presence_nan | 0 | 0 | PASS | axis A needs the in-run presence score |
| ctxm_ok_cells_logreg | 7 | 7 | PASS | stored delta CSV |
| ctxm_repro_cells | 7 cells tol 1e-06 | 7/7 pass; max|diff|=5.551e-17 | PASS | mean(rescue_contrib) == stored delta_auroc per OK cell |
| ctxm_contrib_recompute | max|diff| <= 1e-09 | 1.110e-16 | PASS | pairwise_delta_contributions from stored scores == stored rescue_contrib |
| ctxm_half_column_consistency | all rows | exact | PASS | sha256(genome_id) last byte % 2 (B4-1 formula) |
| ctxm_lineage_encoding_nonempty | >0 labeled genomes | 8323 labeled; 7 half1 genomes unmapped (-> none) | PASS | unmapped genomes are class 'none', rows are never dropped |
| ctxm_half1_rows | >0 | 644 | PASS | confirmation surface (plan 3 / 4.2) |
| ctxm_score_presence_nan | 0 | 0 | PASS | axis A needs the in-run presence score |

确认面：**SHV (era-matched)** half1 1067 行 / 470 基因组 / 9 格；**CTX-M (era-matched)** half1 644 行 / 199 基因组 / 7 格。复现锚：每臂每个 OK 格的 `mean(rescue_contrib)` 与存储 `delta_auroc` 一致（tol 1e-6），且由存储分数重算的 pairwise 贡献与存储 `rescue_contrib` 列一致（tol 1e-9）。

## 1. 臂级判定（冻结措辞）

### 1.1 SHV（普适门；`family_era_matched_shv`）

- **H1 主轴 A（presence_margin，双侧，primary_gate）**：**FAIL_NULL**，β=-0.1414 CI=[-0.4592,+0.1563]，方向=na，n=1067（B=10000, seed=42），Spearman ρ=-0.052（p=0.0927），形态=no_clear_dose_response
- **H2 主轴 B（功能类谱系 one-hot，基线 `broad_spectrum`，双侧，primary_gate）**：**SIGNAL**，方向=positive，驱动类=['none']，合格类数=3/4，`degenerate_small_n` 类=['IRT']（阈值 n_genomes<10）
- **H3 次轴（mean_n_mut，B4-2 原判据重述，不进门）**：FAIL_OPPOSITE，β=-0.0566 CI=[-0.0733,-0.0403]，median=+1.0000、零值占比=32.6%、n=988——旧轴对照，不改写 B4-2 判定
- **SHV 臂级总判定：SIGNAL**（信号轴=B_shv_lineage_onehot，退化轴=none）

### 1.2 CTX-M（支撑臂；`family_era_matched`，era-matched CTX-M 折）

- **H1′ 轴 A（presence_margin，双侧，supporting_gate）**：**SIGNAL**，β=+0.8599 CI=[+0.2138,+1.5077]，方向=positive，n=644，Spearman ρ=+0.164（p=2.88e-05），形态=inconclusive
- **H2′ 轴 B′（群结构 one-hot，基线 `CTX-M-1`）**：**SIGNAL（descriptive，预注册降级，不进 verdict）**，方向=positive，类 CI 不含 0 的类=['CTX-M-9']——CTX-M 全 ESBL、无功能分级，**不得读成谱系确认**
- **H3 次轴（mean_n_mut，不进门）**：FAIL_OPPOSITE，β=-0.0057 CI=[-0.0068,-0.0047]，median=+60.0000、零值占比=0.0%、n=618
- **CTX-M 臂级判定（仅 A 轴进门）：SIGNAL**（信号轴=A_presence_margin）——只代表 presence 侧，不代表谱系一侧

## 2. 外推等级（本计划核心输出，冻结 §3.4）

**L_PARTIAL_B** — 仅 B（功能类谱系侧）SIGNAL。

- SHV：A=FAIL_NULL（na）、B=SIGNAL（positive）
- CTX-M（支撑，不进普适门）：A=SIGNAL（positive）、B′=SIGNAL（descriptive）

### 2.1 SHV 功能类效应与类样本量（plan 3.2.5 强制表）

| class | n_genomes | n_rows | coef | 95% CI | 不含0 | degenerate_small_n | 类内 mean rescue | 正贡献占比 |
|---|---|---|---|---|---|---|---|---|
| IRT | 2 | 8 | +0.4088 | [+0.3698,+0.4464] | 是 | 是 | +0.1237 | 1.000 |
| ESBL | 54 | 187 | +0.0167 | [-0.0259,+0.0597] | 否 | 否 | -0.2049 | 0.305 |
| other | 12 | 17 | -0.1309 | [-0.3393,+0.0791] | 否 | 否 | -0.4197 | 0.353 |
| none | 33 | 79 | +0.1957 | [+0.1459,+0.2408] | 是 | 否 | -0.0420 | 0.329 |

基线类 `broad_spectrum`（被 drop 的参照）：n_genomes=369、n_rows=776、类内 mean rescue=-0.2198；类优先级 IRT > ESBL > other > broad_spectrum（多等位基因组取最高优先级），`none` = 无有标签 SHV 等位（含裸家族调用与无 inventory 映射）。
**IRT 预注册降权声明（plan 3.2）**：IRT 在面上仅 25 条调用（SHV-52 20、SHV-240 3、SHV-49 2），n_genomes < 10 时标 `degenerate_small_n`、不计入联合否证、不得作驱动类、CI 解读降权。

### 2.2 SHV 格 × 类样本量（防「一个 n=3 的类被读成主结论」）

| cell | class | n_rows | n_genomes | mean_rescue | 正贡献占比 |
|---|---|---|---|---|---|
| Escherichia coli|aztreonam | ESBL | 1 | 1 | +0.0000 | 0.000 |
| Escherichia coli|aztreonam | broad_spectrum | 4 | 1 | +0.5000 | 1.000 |
| Escherichia coli|aztreonam | none | 1 | 1 | +0.0000 | 0.000 |
| Escherichia coli|cefotaxime | ESBL | 8 | 3 | +0.2864 | 0.875 |
| Escherichia coli|cefotaxime | broad_spectrum | 36 | 4 | +0.2811 | 0.889 |
| Escherichia coli|cefotaxime | none | 3 | 3 | +0.0371 | 0.333 |
| Escherichia coli|ceftazidime | ESBL | 8 | 3 | +0.3703 | 0.875 |
| Escherichia coli|ceftazidime | broad_spectrum | 34 | 4 | +0.2920 | 0.853 |
| Escherichia coli|ceftazidime | none | 3 | 3 | +0.0831 | 0.333 |
| Escherichia coli|ertapenem | ESBL | 1 | 1 | -1.0000 | 0.000 |
| Escherichia coli|ertapenem | broad_spectrum | 3 | 1 | -1.0000 | 0.000 |
| Escherichia coli|ertapenem | none | 1 | 1 | -1.0000 | 0.000 |
| Escherichia coli|piperacillin/tazobactam | ESBL | 8 | 3 | +0.4167 | 0.875 |
| Escherichia coli|piperacillin/tazobactam | broad_spectrum | 33 | 6 | +0.1223 | 0.970 |
| Escherichia coli|piperacillin/tazobactam | none | 2 | 2 | -0.1578 | 0.500 |
| Klebsiella pneumoniae|aztreonam | ESBL | 41 | 7 | -0.3036 | 0.146 |
| Klebsiella pneumoniae|aztreonam | IRT | 2 | 1 | +0.0827 | 1.000 |
| Klebsiella pneumoniae|aztreonam | broad_spectrum | 89 | 19 | -0.3115 | 0.135 |
| Klebsiella pneumoniae|aztreonam | none | 10 | 3 | -0.0355 | 0.100 |
| Klebsiella pneumoniae|aztreonam | other | 1 | 1 | +0.0827 | 1.000 |
| Klebsiella pneumoniae|ceftazidime | ESBL | 44 | 7 | -0.3429 | 0.182 |
| Klebsiella pneumoniae|ceftazidime | IRT | 2 | 1 | +0.1258 | 1.000 |
| Klebsiella pneumoniae|ceftazidime | broad_spectrum | 329 | 24 | -0.2943 | 0.188 |
| Klebsiella pneumoniae|ceftazidime | none | 30 | 3 | -0.0540 | 0.033 |
| Klebsiella pneumoniae|ceftazidime | other | 11 | 5 | -0.4988 | 0.273 |
| Klebsiella pneumoniae|ceftriaxone | ESBL | 39 | 4 | -0.3169 | 0.179 |
| Klebsiella pneumoniae|ceftriaxone | IRT | 2 | 1 | +0.1008 | 1.000 |
| Klebsiella pneumoniae|ceftriaxone | broad_spectrum | 121 | 16 | -0.3004 | 0.405 |
| Klebsiella pneumoniae|ceftriaxone | none | 16 | 3 | -0.0325 | 0.625 |
| Klebsiella pneumoniae|ceftriaxone | other | 2 | 2 | -0.3831 | 0.500 |
| Klebsiella pneumoniae|piperacillin/tazobactam | ESBL | 37 | 9 | -0.1624 | 0.405 |
| Klebsiella pneumoniae|piperacillin/tazobactam | IRT | 2 | 1 | +0.1854 | 1.000 |
| Klebsiella pneumoniae|piperacillin/tazobactam | broad_spectrum | 127 | 18 | -0.2579 | 0.409 |
| Klebsiella pneumoniae|piperacillin/tazobactam | none | 13 | 2 | +0.0104 | 0.846 |
| Klebsiella pneumoniae|piperacillin/tazobactam | other | 3 | 3 | -0.3217 | 0.333 |

### 2.3 CTX-M 群结构效应（descriptive，预注册降级，不进判定）

| class | n_genomes | n_rows | coef | 95% CI | degenerate_small_n | 类内 mean rescue | 正贡献占比 |
|---|---|---|---|---|---|---|---|
| CTX-M-2 | 1 | 3 | -0.0629 | [-0.6780,+0.5291] | 是 | -0.4591 | 0.333 |
| CTX-M-8 | 0 | 0 | +0.0000 | [-0.0000,+0.0000] | 是 | nan | nan |
| CTX-M-9 | 66 | 230 | +0.3393 | [+0.2739,+0.4029] | 否 | +0.2202 | 0.596 |
| unassigned | 0 | 0 | +0.0000 | [+0.0000,+0.0000] | 是 | nan | nan |
| none | 7 | 26 | +0.1853 | [-0.0881,+0.4537] | 是 | -0.0602 | 0.385 |

基线类 `CTX-M-1`：n_genomes=125、n_rows=385、类内 mean rescue=-0.1558。群归属规则（plan 3.3）：四原型（CTX-M-1/2/8/9）无空位相似度≥0.50 取 argmax，否则 `unassigned`；未归群等位=['CTX-M-40', 'CTX-M-63']；多等位优先级 CTX-M-1 > CTX-M-2 > CTX-M-8 > CTX-M-9 > unassigned。

## 3. H1 形态描述（五分位分箱，不进门）

### 3.1 SHV

| bin | pm_lo | pm_hi | n | mean rescue | CI |
|---|---|---|---|---|---|
| 0 | 0.0000 | 0.0925 | 214 | +0.0199 | [-0.0250,+0.0628] |
| 1 | 0.0925 | 0.0925 | 213 | +0.0010 | [-0.0485,+0.0507] |
| 2 | 0.0925 | 0.2068 | 214 | -0.0127 | [-0.0554,+0.0265] |
| 3 | 0.2068 | 0.3225 | 213 | +0.0159 | [-0.0317,+0.0614] |
| 4 | 0.3225 | 0.4974 | 213 | -0.0242 | [-0.0619,+0.0142] |

形态判定（B4-1 词表）：`no_clear_dose_response`；presence_margin 轴退化检查：IQR=0.2300、非零值占比=1.000→不退化。

### 3.2 CTX-M

| bin | pm_lo | pm_hi | n | mean rescue | CI |
|---|---|---|---|---|---|
| 0 | 0.2514 | 0.3926 | 129 | -0.1653 | [-0.2010,-0.1266] |
| 1 | 0.3926 | 0.4264 | 129 | +0.0520 | [+0.0100,+0.0970] |
| 2 | 0.4264 | 0.4479 | 129 | +0.1885 | [+0.1416,+0.2388] |
| 3 | 0.4479 | 0.4698 | 129 | +0.0407 | [-0.0124,+0.0985] |
| 4 | 0.4699 | 0.4945 | 128 | -0.1168 | [-0.1743,-0.0606] |

形态判定：`inconclusive`；presence_margin 轴退化检查：IQR=0.0628、非零值占比=1.000→不退化。

## 4. 次轴（描述性，不改总判定）

| arm | axis | n | β | 95% CI | Spearman ρ | p |
|---|---|---|---|---|---|---|
| SHV (era-matched) | mean_seqdist | 958 | -15.3900 | [-20.3405,-10.6760] | -0.261 | 2.03e-16 |
| SHV (era-matched) | mean_oov_frac | 1052 | +0.1019 | [+0.0255,+0.1774] | +0.062 | 0.0443 |
| CTX-M (era-matched) | mean_seqdist | 618 | -1.6722 | [-1.9836,-1.3544] | -0.314 | 1.41e-15 |
| CTX-M (era-matched) | mean_oov_frac | 644 | -0.6193 | [-0.7865,-0.4578] | -0.315 | 2.78e-16 |

## 5. 解读（计划 §6 冻结措辞）

「SHV 只复现了 **功能类谱系侧**（B SIGNAL，方向 positive，驱动类 ['none']；presence_margin 为 FAIL_NULL）——谱系律**部分普适**：谱系侧跨家族，**presence 剂量侧仍仅 TEM 确认**，不外推。」

CTX-M（第三家族支撑读数，**不进普适门**）：presence 侧 A=SIGNAL（方向 positive，β=+0.8599 CI=[+0.2138,+1.5077]）；群结构 B′=SIGNAL（**descriptive，预注册降级**，类 CI 不含 0 的类 ['CTX-M-9']）——CTX-M 无功能分级，不得读成谱系确认。


降权说明：SHV 类 ['IRT'] 的 CI 解读降权（n_genomes < 10，`degenerate_small_n`）——禁止只报显著小类；**IRT 类必按预注册降权声明处理**。

多重比较：计划 §3.2.3 明确不做校正（与 B4b/B4-2/B4b.2b 逐轴报告惯例一致），解读 H2 时须带此声明。

## 6. 限制

1. 格内基因组共享同一 train/test 结构，per-genome 观测非独立——推断用格内去均值 + 格内分层 bootstrap，不作独立样本检验；
2. SHV 确认半与 B4-2 同一批 half1 基因组（同面不同轴）；CTX-M 确认半与B2/B3 cell-level 面同格——均为 resample 确认，不是新数据面；
3. SHV 谱系类由 AMRFinder `allele_name` 文本解析（B4b.2a 同函数）；CTX-M 群由四原型无空位相似度归群（descriptive，不进门）；
4. `presence_margin` 只依赖 in-run presence 分数（不含测试标签），但 presence 分数本身由同一冻结协议拟合；
5. rf/xgb 未跑；判定以 logreg 为准（无 pending 读数需补）；
6. SHV 臂物种结构（K. pneumoniae 主导）与 CTX-M 臂（全 E. coli）不同，跨家族比较须带此注记；格内去均值只吸收格级差异，不吸收物种级异质性；
7. 本确认不做等位功能→表型因果、不构成跨实验独立复现、不外推为超家族普适；CTX-M 群结构不得读成谱系确认。

产物 sha256 sidecar 与 provenance 见 `results/prereg_confirm/`；未做 git commit；未写 `experiments/LOG.md`（由主任务另行写入）。
