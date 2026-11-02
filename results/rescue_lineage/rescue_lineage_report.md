# 救援谱系目录：held-out 家族的等位承载（B4b.2a，2026-11-02，m4air 本地）

> 性质：**边界证据 / 描述性解剖**——对既有 B4-1 per-genome `rescue_contrib`（logreg × status OK × 三个 era-matched 臂）做等位级归因排名。不改任何既有数字；不构成新的确认性检验。rf/xgb 不进入本目录（canonical 聚合以 logreg 为准，`pending_canonical_win4070` 照旧）。

## 0. fail-closed 输入自洽

| check | expected | actual | pass |
|---|---|---|---|
| family_ok_rows | 24 | 24 | PASS |
| family_flips | 10 | 10 | PASS |
| era_ok_rows | 7 | 7 | PASS |
| era_flips | 2 | 2 | PASS |
| shv_ok_rows | 9 | 9 | PASS |
| tem_ok_rows | 9 | 9 | PASS |
| pip_tazo_presence | 0.145 | 0.145 | PASS |
| pip_tazo_embedding | 0.959 | 0.959 | PASS |

归因守恒（attributed 合计 == stored rescue_contrib 合计，tol 1e-6）：

| arm | stored_sum | attributed_sum | match |
|---|---|---|---|
| family_era_matched | -54.889978 | -54.889978 | PASS |
| family_era_matched_shv | -433.751039 | -433.751039 | PASS |
| family_era_matched_tem | -872.345700 | -872.345700 | PASS |

## 1. 口径

- 行：`arm × allele`（三个 era-matched 留出臂；test OK 格内基因组）。
- **rescue 贡献归因**：基因组 `rescue_contrib` 在其携带的**有标签** bla 等位间**均分**（多等位基因组 ~0.3%）；无标签 bla 的基因组进 `(no_labeled_bla)` 桶，保证臂级守恒。
- **排名键** `sum_rc_positive` = 归因值 > 0 的合计（「承载救援」= 正贡献质量）；`share_positive` = 臂内正质量占比。负贡献不进排名键、但计入 `sum_rc_total`。
- **n_mut** = `bla_variant_labels.n_variants`（对家族 WT：CTX-M-9 / SHV-1 / TEM-1）。
- **functional_class** = 解析 AMRFinder `allele_name`（IRT / ESBL / broad_spectrum / AmpC* / carbapenemase / other）；来源为 NCBI AMRFinder 注释文本，不另引文献改写。
- **year_min/year_max** = 携带该等位的 OK 测试基因组的 `collection_year` 范围（labels_genome_drug）。
- 半分：`half0/half1` 仅作稳定性附注（`sum_rc_positive_half0`），排名用全 OK 面（描述性解剖，非盲态确认）。

## 2. 臂级正救援质量与 Top 承载等位

### CTX-M（`family_era_matched`）

- 正救援质量合计 **296.226**；正贡献等位数 **9**。

| rank | allele | class | n_mut | n_genomes | sum_rc+ | share | years |
|---|---|---|---|---|---|---|---|
| 1 | CTX-M-27 | ESBL | 2 | 90 | 128.129 | 0.433 | 2009–2017 |
| 2 | CTX-M-15 | ESBL | 60 | 169 | 86.941 | 0.293 | 2003–2017 |
| 3 | (no_labeled_bla) | none |  | 48 | 34.808 | 0.118 | 2006–2017 |
| 4 | CTX-M-14 | ESBL | 1 | 48 | 31.767 | 0.107 | 2004–2017 |
| 5 | CTX-M-55 | ESBL | 61 | 21 | 9.282 | 0.031 | 2015–2017 |
| 6 | CTX-M-1 | ESBL | 62 | 33 | 3.676 | 0.012 | 2006–2016 |
| 7 | CTX-M-8 | ESBL | 44 | 1 | 1.000 | 0.003 | 2017–2017 |
| 8 | CTX-M-19 | ESBL | 2 | 1 | 0.500 | 0.002 | 2013–2013 |

### SHV（`family_era_matched_shv`）

- 正救援质量合计 **140.666**；正贡献等位数 **24**。

| rank | allele | class | n_mut | n_genomes | sum_rc+ | share | years |
|---|---|---|---|---|---|---|---|
| 1 | SHV-1 | broad_spectrum | 0 | 254 | 57.615 | 0.410 | 2001–2018 |
| 2 | SHV-12 | ESBL | 3 | 89 | 26.665 | 0.190 | 2008–2016 |
| 3 | (no_labeled_bla) | none |  | 156 | 21.543 | 0.153 | 2000–2018 |
| 4 | SHV-187 | broad_spectrum | 1 | 34 | 7.595 | 0.054 | 2001–2018 |
| 5 | SHV-28 | broad_spectrum | 1 | 19 | 5.870 | 0.042 | 2001–2018 |
| 6 | SHV-33 | broad_spectrum | 1 | 16 | 4.303 | 0.031 | 2005–2018 |
| 7 | SHV-26 | broad_spectrum | 1 | 20 | 4.279 | 0.030 | 2001–2018 |
| 8 | SHV-11 | broad_spectrum | 1 | 183 | 2.129 | 0.015 | 2001–2018 |

### TEM（`family_era_matched_tem`）

- 正救援质量合计 **1244.416**；正贡献等位数 **21**。

| rank | allele | class | n_mut | n_genomes | sum_rc+ | share | years |
|---|---|---|---|---|---|---|---|
| 1 | TEM-1 | broad_spectrum | 0 | 2217 | 979.392 | 0.787 | 2000–2019 |
| 2 | (no_labeled_bla) | none |  | 302 | 168.701 | 0.136 | 2001–2020 |
| 3 | TEM-30 | IRT | 1 | 25 | 33.480 | 0.027 | 2007–2017 |
| 4 | TEM-33 | IRT | 1 | 10 | 16.444 | 0.013 | 2008–2016 |
| 5 | TEM-40 | IRT | 1 | 14 | 10.033 | 0.008 | 2003–2017 |
| 6 | TEM-12 | ESBL | 1 | 6 | 8.299 | 0.007 | 2005–2015 |
| 7 | TEM-176 | other | 1 | 4 | 4.631 | 0.004 | 2010–2011 |
| 8 | TEM-39 | IRT | 3 | 5 | 4.232 | 0.003 | 2015–2015 |

## 3. 跨臂共性（承载谱系）

| arm | top1 | class | n_mut | share | top2 | class | n_mut | share |
|---|---|---|---|---|---|---|---|---|
| CTX-M | CTX-M-27 | ESBL | 2 | 0.43 | CTX-M-15 | ESBL | 60 | 0.29 |
| SHV | SHV-1 | broad_spectrum | 0 | 0.41 | SHV-12 | ESBL | 3 | 0.19 |
| TEM | TEM-1 | broad_spectrum | 0 | 0.79 | (no_labeled_bla) | none | NA | 0.14 |

## 4. 生物学解读（描述性，与文献用词一致）

先分清两个统计量（避免把丰度读成功能）：

- **质量** `sum_rc_positive` / `share_positive`：臂内正救援的等位份额——受 test 携带基因组数强烈影响；
- **强度**（两口径）：`mean_rc_all` = 该等位全部携带基因组的平均归因贡献；正贡献子集均值 = 仅 `attributed_rc>0` 基因组的平均（见下文各臂注）。

救援落在**功能改变类谱系**的读法（克制表述）：

1. **CTX-M 臂**：正救援质量集中在 **ESBL 类 CTX-M**（AMRFinder 注释均为 extended-spectrum class A）。其中 **CTX-M-27（n_mut=2，质量份额 0.43，mean_rc_all +0.34）** 与 **CTX-M-14（n_mut=1，份额 0.11；正贡献子集均值约 +0.65，全体均值为负）** 对家族 WT（CTX-M-9）只有 1–2 个替换，属 group 9 内的低新颖度 ESBL 谱系，与 B4b 观察「n_mut≈2 的 ESBL 谱系承载救援」一致；**CTX-M-15**（group 1，对 CTX-M-9 的 n_mut≈60，份额 0.29）也占可观份额——该 n_mut 是**跨 group 的序列分歧度**，不宜与 group 9 内的 1–2 个功能位点替换直接同轴比较；且 CTX-M-15 的 `mean_rc_all` 为负（负贡献基因组拖低全体均值），高份额来自大量正贡献基因组的加总。
2. **SHV 臂**：质量榜首是 **SHV-1（broad-spectrum，n_mut=0，份额 0.41，mean_rc_all ≈ +0.05）**——高份额主要反映 test 中携带量大；**SHV-12（ESBL，n_mut=3，份额 0.19）** 紧随其后，其**正贡献子集均值约 +0.28 > SHV-1 的 +0.19**（但 SHV-12 全体 `mean_rc_all` 为负——大量零/负贡献基因组），与 SHV-2/5/12 等经典 ESBL 谱系的文献分类一致。另有少量 IRT（如 SHV-52，inhibitor-resistant 注释）。
3. **TEM 臂**：质量由 **TEM-1（broad-spectrum，n_mut=0，份额 0.79）** 主导（携带基因组最多；`mean_rc_all` ≈ −0.10）；**IRT 谱系（TEM-30/33/40 等，n_mut=1）** 的 `mean_rc_all` 为正（如 TEM-30 ≈ +0.33、TEM-33 ≈ +0.49）且**正贡献子集均值（≈ +0.59）明显高于 TEM-1 的 ≈ +0.31**；**ESBL（TEM-12 等）** 同向。即在 TEM 上，功能改变类等位在单基因组尺度更吃救援，尽管绝对质量仍被 TEM-1 丰度主导。TEM 的 n_mut 轴在 OK 面上近退化（约 94% 为 0），这正是 B4b.2b 预注册改用 presence-margin / 谱系轴的动机。

**跨臂规律（三家族承载谱系的共性）**：

- **质量 ≠ 强度**：绝对正质量常落在**高频 WT 型等位**（TEM-1、SHV-1），因 test 携带量压倒性大；**功能改变类**（ESBL / IRT，以及 CTX-M 的低 n_mut group-9 ESBL）在**正贡献子集的平均贡献**上系统性更高（TEM 的 IRT 还在全体均值上为正，见 §4.3）。
- **中等新颖度 + 功能改变**：CTX-M-14/27（n_mut 1–2，ESBL）、SHV-12（n_mut 3，ESBL）、TEM-30/33/40（n_mut 1，IRT）共同指向——承载正救援的谱系更多落在**相对家族 WT 只差少数位点、但已改变底物/抑制剂谱**的等位上，而不是差 60+ 位点的远缘等位（CTX-M-15 有份额但强度口径分化），也不是「零差 WT 本身更需要救援」——WT 的质量份额由丰度解释。
- **出现年份**：三臂承载等位的携带基因组年份多落在 **2000s–2010s** 临床分离窗内，与 era-matched 切分窗口一致；不作独立时间外推结论。

措辞约束：以上为**既有 OK 格上的等位解剖**，与「presence one-hot 对 novel-family 等位失明 → 嵌入排序补位」的机制叙述相容；**不**声称等位功能本身导致表型耐药翻转，也**不**把描述性排名升级为因果或预注册检验。

## 5. 限制

1. 非预注册、多重比较未校正；排名是描述性的。
2. 多等位基因组均分归因；`(no_labeled_bla)` 含无标签/家族级裸调用。
3. functional_class 来自 AMRFinder 文本解析，个别等位的实验室表型可能更细（IRT vs ESBL 边界）——以注释原文为准，不改写。
4. n_mut 对 CTX-M 跨 group 不可比（见 §4.1）。
5. 只用 logreg × OK；rf/xgb pending canonical。

产物 sha256 sidecar 与 provenance 见本目录；未做 git commit。
