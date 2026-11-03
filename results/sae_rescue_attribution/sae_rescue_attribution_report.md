# H4 机制归因：冻结嵌入救援格里的 SAE latent 承载分析

**问题（H4）**：冻结嵌入把家族外推的塌方格救回（E. coli pip/tazo AUROC 0.145 → 0.959），
救援集中在 ESBL/IRT 近 WT 谱系。那么**嵌入里哪些 SAE latent 承载了这个救援**？

**结论（一句话）**：救援**不由少数可辨识的 SAE latent 承载**——物种内配对对比在家族折与
CTX-M/TEM 臂全部为 null，SHV 臂的大面积显著是 E. coli vs K. pneumoniae 的**物种组成假象**；
分类器权重 × 字典只能**部分**重构判别方差（9 个救援格中 4 格中心化 R² = 0.78–0.94，
**头号锚格 family pip/tazo 反而失败**），且承载质量高度弥散（top-10 latent 仅占正贡献质量
2.5%–18.7%）。唯一站得住的方向性呼应来自**谱系侧**：CTX-M 臂承载 latent 的 top 激活等位里
出现 CTX-M-27（catalog 强度 rank1，n_mut=2）与 CTX-M-14（rank4，n_mut=1）这类
**近 WT 功能改变等位**，而流行的远 WT 等位 CTX-M-15（rank2，n_mut=60）**不点亮**——
与谱系律"救援强度高在功能改变近 WT 等位"一致，但这只是等位名单层面的呼应，
不是定位到单个特征，且去重后**无近 WT 富集**（0.587 vs 全库 0.676）。

**定位声明**：本分析是**描述性、事后、非预注册**的机制探查，与既有 `results/sae_pooledbh/`
（pooled BH 四档标注）衔接而**不翻案**：四档 SAE 的 gate 全部 NOT MET 这一既有结论不变，
本报告只在"救援由谁承载"这一新问题下如实记录**阴性为主的**结果。

生成：`experiments/sae_rescue_attribution.py`（sha256 前 12 位 `174c75647dfb`），
m4air 分析、LAST 空间四档在 m3max CPU 训练；python 3.12.14 / numpy 2.5.3 /
pandas 3.0.6 / scipy 1.18.1 / sklearn 1.9.1（sklearn 与 CI 钉版一致，是 G3 能到
bit 级复现的原因）。git 操作按红线未执行（provenance `git_commit` 记 `none`）。

---

## 0. 前置门（fail-closed，59/59 通过）

`gates.csv` 共 59 条检查，`pass` 列全部为 True：

| 门 | 条数 | 内容 | 关键数字 |
|---|---|---|---|
| G1_sha | 6 | 输入 npz / CSV sha256 与既有记录一致 | dedup342 npz `768fe2e1…`、L18 npz `cd96bb49…` |
| G1_emb_keys | 2 | 嵌入 key 集与标签 universe 对齐 | — |
| G1_tier | 8 | 八档字典维度/l0/l1/cos 与 meta.json 一致 | 见 §1 |
| G2 | 2 | 重池化特征复现 + L18 覆盖 | 22601 基因组按位相等，mismatch 0 |
| G3 | 33 | 逐格重训 logreg 复现 stored score | **最大绝对差 1.11e-16** |
| G4 | 8 | 既有 headline 锚点（OK 行数、翻转格数、pip/tazo 0.145/0.959） | family OK 24 / flips 10、era flips 2、pip-tazo 锚点吻合 |

`n_ok_rows = 15332`（logreg、status OK 的 per-genome 行）。G2/G3 全绿意味着后续所有
"latent 使用"对比是在**与 stored 救援结果同一套特征与同一套分类器**上做的，
不存在特征错位或模型换口径。

G3 曾因 `genome_id` 的 float 推断丢尾零（`562.140860` → `562.14086`）而 33 格全 FAIL，
差值其实是 1e-16 量级——修法是 `dtype={"genome_id": str}`。这个坑记在这里，
因为它直接决定"分数是否复现"的可信度。

## 1. 两个嵌入空间与八档字典

同一 SAE 配方（`scripts/25_sae.py`：batch 342、epochs 50、lr 3e-4）跑在两个空间：

| 档位 | 空间 | D | cos | L0 | l1 | device | npz | 记录 gate |
|---|---|---|---|---|---|---|---|---|
| dict4096 | L18 | 4096 | 0.997904 | 1006.96 | 0.02 | cuda | `cd96bb49…` | **False** |
| dict32768 | L18 | 32768 | 0.996527 | 3419.35 | 0.02 | cuda | `cd96bb49…` | **False** |
| dict1024_l1x5 | L18 | 1024 | 0.996835 | 231.10 | 0.10 | cuda | `cd96bb49…` | **False** |
| dict1024_l1x15 | L18 | 1024 | 0.996982 | 216.93 | 0.30 | cuda | `cd96bb49…` | **False** |
| sae_last_dict4096 | LAST | 4096 | 0.986417 | 645.82 | 0.02 | cpu | `768fe2e1…` | **False** |
| sae_last_dict32768 | LAST | 32768 | 0.986494 | 3830.60 | 0.02 | cpu | `768fe2e1…` | **False** |
| sae_last_dict1024_l1x5 | LAST | 1024 | 0.621258 | 14.17 | 0.10 | cpu | `768fe2e1…` | **False** |
| sae_last_dict1024_l1x15 | LAST | 1024 | 0.258316 | 0.0468 | 0.30 | cpu | `768fe2e1…` | **False** |

三点如实记录：

1. **四档 L18 全部 gate 未过**（cos ≥ 0.95 达标，但 L0 ≤ 200 的稀疏性阈值全线超标：
   4096/32768 档 L0 上千）。这是 `sae_pooledbh` 既有结论，本报告不翻案，只在其口径下继续提问。
2. **同配方不 transfer 到 last-space**（诚实发现，非预期）：last-layer 的 MSE 比 L18 小约
   两个数量级，于是同一个 l1 权重在 last-space 相对过强——l1×5 档退化成 cos 0.621、
   l1×15 档直接死字典（cos 0.258、L0 0.047）。**要扫 last-space 必须按 MSE 量级重标 l1。**
3. 两个退化档被 T3 自动跳过（日志打印 `T3 skips …: cosine 0.621 / 0.258 (degenerate dictionary)`），
   因此 T3 只有 sae_last_dict4096 / sae_last_dict32768 两档。

## 2. 救援格成员、救援量，以及一个必须先说的结构性事实

救援格 = stored paired-delta 的 `delta_ci_lo > 0`（logreg、status OK、bootstrap unit = genome_id），
共 **9 个翻转格**；非救援格 = 同臂其余 stored-OK 格。

| 臂 | 药 | n_test | R/S | presence AUROC | embedding AUROC | Δ | 95% CI |
|---|---|---|---|---|---|---|---|
| family | ampicillin | 253 | **252/1** | 0.0476 | 0.1290 | +0.0813 | [0.0440, 0.1175] |
| family | ertapenem | 75 | **2/73** | 0.2705 | 0.7534 | +0.4829 | [0.3649, 0.5972] |
| family | pip/tazo | 302 | **2/300** | 0.1450 | 0.9592 | +0.8142 | [0.6362, 0.9733] |
| CTX-M | ertapenem | 75 | 2/73 | 0.3562 | 0.7534 | +0.3973 | [0.1986, 0.5703] |
| CTX-M | pip/tazo | 302 | 2/300 | 0.0867 | 0.6308 | +0.5442 | [0.1694, 0.9033] |
| SHV | cefotaxime | 100 | 21/79 | 0.5542 | 0.8333 | +0.2791 | [0.0956, 0.4416] |
| SHV | ceftazidime | 100 | 21/79 | 0.5952 | 0.9219 | +0.3267 | [0.2177, 0.4280] |
| TEM | aztreonam | 377 | **3/374** | 0.2736 | 0.5321 | +0.2585 | [0.1216, 0.3476] |
| TEM | pip/tazo | 1980 | 124/1856 | 0.4378 | 0.5466 | +0.1088 | [0.0485, 0.1702] |

类别极不平衡是这批救援格的本征属性（3 格只有 2 个阳性、1 格只有 1 个阴性、
1 格 3 个阳性），一切后续统计都必须在这个前提下读。

**结构性事实（本次验证新增，报告级重要）**：genome 特征是该基因组所携带 bla 等位的
均值池化，因此** bla 基因内容相同 ⇒ 特征向量逐位相同**。按 `genome_features_esmc600m.npz`
逐格统计每个救援格 test 集的**不同特征向量数**：

| 臂 | 药 | n_test | 不同向量 | 阳性侧不同向量 | 阴性侧不同向量 |
|---|---|---|---|---|---|
| family | ampicillin | 253 | 13 | 13 | 1 |
| family | ertapenem | 75 | 7 | 2 | 7 |
| family | pip/tazo | 302 | **11** | 2 | 10 |
| CTX-M | ertapenem | 75 | 7 | 2 | 7 |
| CTX-M | pip/tazo | 302 | **11** | 2 | 10 |
| SHV | cefotaxime | 100 | **3** | 3 | 1 |
| SHV | ceftazidime | 100 | **3** | 3 | 2 |
| TEM | aztreonam | 377 | **10** | **1** | 10 |
| TEM | pip/tazo | 1980 | 21 | 7 | 18 |

即：所谓"302 行的 pip/tazo 救援"有效设计点只有 11 个、两个阳性点；
SHV 两格 100 行塌到 **3 个不同向量**；TEM aztreonam 的 3 个阳性行是**同一个**特征点。
这解释了后文两件"怪事"——SHV 臂的 AUROC 会与其他档位**逐位相同**（并列分数由
tie 结构决定，任何保持该聚分的单调编码给出同一 AUROC），以及行级 Mann-Whitney
为什么会出成千上万的"显著"列。**它同时是限制 §9 的头号条目。**

## 3. T1：救援格 vs 非救援格的 latent 使用对比

主检验 = 每档每臂对全部 latent 列做 Mann-Whitney（救援格行 vs 非救援格行，
`mwu_rescue_rows`），同时给两个校正口径：**within-arm BH**（该臂该档 D 列）与
**pooled BH**（跨臂跨检验池化）。效应量为 rank-biserial。

主表 `latent_cell_compare_primary.csv`（311,296 行）、汇总 `latent_test_summary.csv`（136 行）。

### 3.1 显著列数（pooled BH，q<0.05）

| 档 | family | CTX-M | SHV | TEM |
|---|---|---|---|---|
| dict4096 | 2（min q 0.0453） | **0** | 810 | **0** |
| dict32768 | 0（min q 0.0958） | **0** | 3229 | **0** |
| dict1024_l1x5 | 0（min q 0.0955） | **0** | 155 | **0** |
| dict1024_l1x15 | 0 | **0** | 145 | **0** |
| sae_last_dict4096 | 1（min q 0.0260） | **0** | 536 | **0** |
| sae_last_dict32768 | 3（min q 0.0354） | 0（min q 0.0980） | 3060 | **0** |
| sae_last_dict1024_l1x5 | 0 | 0 | 11 | 0 |
| sae_last_dict1024_l1x15 | 0 | 0 | 0 | 0 |

- **家族折只在 4096 档出 2 列**，效应量 0.0774；LAST 档出的 1/3 列效应量只有 0.0095
  （基本是并列结构的最小非零步长，不是生物学效应）。
- **CTX-M 臂（era-matched，正主）与 TEM 臂在所有 8 档全为 0**。
- **SHV 臂的 810/3229/155/145 必须判死**：把同一检验限制到 E. coli 内部（200 救援行 vs
  132 非救援行，`mwu_ecoli`），**8 档全部 0 显著、min q = 1.0**。也就是说 SHV 臂的"大面积
  显著"完全来自 **E. coli 救援行 vs K. pneumoniae 非救援行的物种组成差异**，
  不是救援本身。按 genome 去重（`mwu_genomelevel`，只有 SHV 臂满足每类 ≥10：12 vs 1835 基因组）
  后剩 52/6/4/2（L18 四档）与 0/1/0/0（LAST 四档）——量级塌方，与"3 个不同特征向量"一致。

### 3.2 两个校正口径的语义（必须写清）

家族那几列 `q_within_arm = 1.0` 而 `q_pooled < 0.05`。这在数学上合法
（池化改变了小 p 值的密度，BH 惩罚不同），但含义只到"**名义边界**"：
p≈0.0048 在 4096 列的 within-arm 校正下必然 q≈1。**因此家族折不构成承载证据**，
报告口径是"边界性、口径敏感的零散命中"。

### 3.3 命中 latent 的身份（`latent_allele_top.csv`，source=`t1_cell_class`）

| 档 | latent | top-10 激活等位（家族构成） |
|---|---|---|
| dict4096 | #818 | SCO:2, CTX-M:4, FONA/LAP/PER/SCO/BKC 各 1（CTX-M-101/174/223/98） |
| dict4096 | #1694 | **OKP:10**（OKP-A/B 包满，broad_spectrum） |
| sae_last_dict4096 | #2535 | IMP:9, VIM:1（MBL） |
| sae_last_dict32768 | #1179 | IMP:9, VIM:1 |
| sae_last_dict32768 | #2674 | IMP:6, VEB:2, GES/OXA |
| sae_last_dict32768 | #4790 | IMP:5, OXA:2, VEB:2, Z:1 |

这 6 个 latent 的 top 等位**与 ESBL/IRT 近 WT 救援谱系没有稳定对应**：
两个是 MBL（IMP/VIM/OXA/VEB）方向、一个是 OKP broad-spectrum 满席、
一个是混杂家族。家族折的"命中"因此既口径敏感又身份不可解释。

### 3.4 次级检验（`latent_cell_compare_secondary.csv`，描述性）

`mwu_positive_contrib`（rescue_contrib>0 的行 vs 其余）与 `spearman_contrib`
（latent 激活 vs 救援贡献的列内相关）在**所有臂**都出大量显著列
（SHV 臂 min q 到 1e-139 / 0.0；family 与 CTX-M 臂 1e-27~1e-44；TEM 臂也有 249–2683 列）。
这些是**连续关联**而非翻转格对比，同样吃 §2 的组成/塌缩敏感性，
只作描述性记录，**不作为承载证据**。

## 4. T1b：命中 latent 在训练集的本底 + 家族语法

`latent_train_median.csv`（317 行）把 T1 命中 latent 的激活中位数与
**该臂 train 基因组**（342 等位 dedup 空间）的中位数对齐：

| 档 | arm | latent | test 救援中位 | test 非救援中位 | train 中位 | train L0 |
|---|---|---|---|---|---|---|
| dict4096 | family | 818 | 1.23220 | **1.23220** | 1.19242 | 2.0 |
| dict4096 | family | 1694 | 2.38536 | **2.38536** | 2.57187 | 2.0 |
| sae_last_dict4096 | family | 2535 | 0.00000 | 0.00000 | 0.00900 | 0.995 |
| sae_last_dict32768 | family | 1179/2674/4790 | 0.00000 | 0.00000 | 0.00000–0.00637 | 0.709 |
| dict4096 | SHV | 94/230/237/…（311 列） | 8.534 | 8.525 | 8.339 | **50.0** |

两个含义：(a) 家族折命中 latent 的救援/非救援**中位数完全相同**——MWU 的 p≈0.005 来自
尾部/并列结构，不是位置移动；(b) SHV 命中 latent 在 train 基因组上本底就高
（该档 train L0 = 50，字典严重超标），**属常用 latent，非救援特异**。

`latent_family_grammar.csv`（476 行）检验"是否存在跨家族的功能语法"
（同一 latent 对 ESBL / IRT / broad_spectrum / 近 WT 的激活中位数关系）：

| source | arm | n latent | near>far 占比 | ESBL−broad 中位差 | ESBL−IRT 中位差 |
|---|---|---|---|---|---|
| t1_cell_class | family | 6 | 0.333 | +0.0000 | −0.0034 |
| t1_cell_class | SHV | 311 | **0.736** | −0.0097 | +0.0004 |
| t3_classifier_carrier | family | 47 | 0.574 | −0.0038 | +0.0025 |
| t3_classifier_carrier | CTX-M | 40 | 0.425 | +0.0023 | +0.0036 |
| t3_classifier_carrier | SHV | 32 | 0.156 | +0.0050 | +0.0096 |
| t3_classifier_carrier | TEM | 40 | 0.500 | −0.0012 | −0.0016 |

功能类别之间的中位差都在 **±0.01 量级**（相对激活尺度可忽略），
各臂 near>far 占比在 0.16–0.74 之间散开、无一致方向。
**结论：无跨家族功能语法。**（SHV 臂 t1 的 0.736 属物种假象，见 §3.1。）

近 WT 富集检验另算：承载 latent（t3 来源）top-10 等位去重后有 n_mut 标注的 121 个，
**n_mut ≤ 3 占比 0.587、中位 3**，而全库（`data/processed/bla_variant_labels.csv`，204 等位）
是 **0.676 / 中位 2** → **承载 latent 的 top 等位不比全库更近 WT**，反而略更远。

## 5. T2：relu latent 上的 logreg 代理（`logreg_latents_cells.csv`，54 行）

做法：对 9 个救援格，在 latent 特征（train/test 分别池化编码）上重训 logreg（seed 42/43/44），
与 stored 的 presence / embedding AUROC 对照。

| 档 | 格 | latent AUROC | stored emb | stored pres |
|---|---|---|---|---|
| sae_last_dict4096 | family ampicillin | **0.871** | 0.129 | 0.048 |
| sae_last_dict4096 | family pip/tazo | 0.6375 | 0.959 | 0.145 |
| sae_last_dict4096 | SHV cefotaxime | **0.0238** | 0.833 | 0.554 |
| sae_last_dict1024_l1x5 | SHV cefotaxime | **0.9762** | 0.833 | 0.554 |
| dict4096 / l1x5 / l1x15 | SHV cefotaxime, ceftazidime | 0.8333 / 0.9219 | **与 stored 逐位相同** | — |
| sae_last_dict1024_l1x15 | 全部 9 格 | **恒 0.500** | — | — |

要点：

1. **代理极不稳定**：同一格在相邻档位能给出 0.024 与 0.976（方向相反）；
   family ampicillin 格给出 0.871 而 stored 只有 0.129。**relu latent 上的线性探针
   不构成对"分类器如何使用嵌入"的稳定说明**，因此不能用它来支撑承载论断。
2. L18 三档在 SHV 两格上与 stored AUROC **完全相等**——不是巧合也不是"忠实代理"，
   而是 §2 的塌缩：那两格 test 集只有 3 个不同特征向量，任何保持聚分的单调编码
   给出同一 tie 结构与同一 AUROC。此点必须写成警告，防止被引用成"latent 空间复现了救援"。
3. 退化档 sae_last_dict1024_l1x15 恒 0.500 是**管道正确性信号**（死字典无信息，代理随机），
   与 §1 的 cos 0.258 自洽。
4. 每档每格 3 seed 的 AUROC std ≈ 1e-16（logreg 凸、同数据同解），
   所以 per-seed 波动**不能**用来表达不确定性；不确定性只来自格间/档间差异。
5. T2 top-|coef|（`logreg_latents_topcoef.csv`，1080 行）与 T1 命中的重叠只有 **42/1080**，
   且**全部落在 SHV 臂**（物种假象臂）。两套"重要性"彼此独立。

## 6. T3：分类器权重 × 字典的边际重构（`wd_residuals.csv` 18 行 / `wd_attribution_top.csv` 900 行）

恒等式（在 LAST 空间的两个可用档、9 个救援格上做）：分类器 margin
`w·x + b`，其中 x 用 SAE 重构 `W_dec relu(W_enc x − b_enc) + b_dec` 代入，
得逐 latent 贡献 `w·W_dec[:,j] · h_j`。恒等式实现误差 `algebra_identity_err` = 1e-8 ~ 1e-6，
代数上成立。

判别方差解释力（`median|margin|` 在 0.46–5.4，而 `std_margin` 仅 0.0015–0.021）：

| 格 | 原始 R²（vs mean margin） | **中心化 R²** | std_margin | std_relu 残差 | 判定 |
|---|---|---|---|---|---|
| family ampicillin | −4.87 / −4.40 | **0.780 / 0.820** | 0.0214 | 0.0101 / 0.0091 | 可 |
| family ertapenem | −1.47 / +0.24 | **0.895 / 0.882** | 0.0039 | 0.0013 | 可 |
| family pip/tazo（头号锚格） | −148 / −103 | **−2.13 / −3.09** | 0.0015 | **0.0027 / 0.0030** | **失败** |
| CTX-M ertapenem | −1.47 / +0.26 | **0.896 / 0.886** | 0.0037 | 0.0012 | 可 |
| CTX-M pip/tazo | −9.08 / −4.90 | **0.942 / 0.898** | 0.0068 | 0.0016 / 0.0022 | 可 |
| SHV cefotaxime | −769 / −456 | 0.162 / 0.269 | 0.0172 | 0.0157 / 0.0147 | 弱 |
| SHV ceftazidime | −245 / −161 | **−0.013 / −0.014** | 0.0170 | 0.0172 / 0.0172 | 不可 |
| TEM aztreonam | −448 / −252 | 0.066 / 0.368 | 0.0019 | 0.0019 / 0.0015 | 弱 |
| TEM pip/tazo | −421 / −310 | 0.159 / 0.539 | 0.0023 | 0.0021 / 0.0015 | 弱 |

（每格给 dict4096 / dict32768 两档；`median_cos_x_vs_sae_recon` = 0.984–0.998，仅 D≤4096 记录，
32768 档该列留空由 `track_x` 控制。）

要点：

1. 原始 R² 全为大负数是**系统偏移**（重构把 margin 整体挪了常数级），
   因此真正回答"能否捕捉判别方差"的是**中心化 R²**。
2. **4/9 格能达到 0.78–0.94**（family amp、两臂 ertapenem、era pip/tazo），
   但**头号锚格 family pip/tazo 失败**：relu 重构残差的 std（0.0027）大于 margin 的 std（0.0015），
   即"字典没能保住这个格的判别方差"——而它正是 0.145→0.959 那一格。
3. SHV/TEM 四格只能解释 0.07–0.54 的方差。
4. 承载**弥散**：top-10 latent 只占正贡献质量 **0.105–0.187**（dict4096）/
   **0.025–0.085**（dict32768），top-50 也只有 0.10–0.63。
   没有任何一格由少数 latent 扛起。
5. 与 T1/T2 的交叉：900 条承载记录里与 T1 命中重叠 **9**（全在 SHV 臂），
   与 T2 top-|coef| 重叠 **95**——三套口径给出的"重要 latent"彼此几乎不相交。

## 7. 谱系衔接：救援律的强度侧在 latent 侧得到部分呼应

谱系基准（`results/rescue_lineage/rescue_lineage_catalog.csv`，本次逐行复核）：
CTX-M-27 mean_rc_all 0.3373（rank1）、CTX-M-14 rank4、CTX-M-15 rank2 但 mean −0.1073；
SHV-1 rank1 share 0.4096、SHV-12 rank2 n_mut3；TEM-1 rank1 share 0.7870 mean −0.0993、
TEM-30 rank3（IRT，n_mut1）mean 0.3270、TEM-33 rank4 mean 0.4869。

把"承载 latent"（T3 每臂 15–24 个）的 top-10 激活等位与该臂 catalog 对照
（`lineage_latent_contrast.csv`，560 行；`allele_in_top10_of_any_hit_latent` 为点亮标记）：

| 臂 | 点亮（catalog rank ≤10） | 未点亮的头部 |
|---|---|---|
| **CTX-M** | **CTX-M-27**（rank1, n_mut2）、**CTX-M-14**（rank4, n_mut1）、CTX-M-1（rank6, n_mut62）、CTX-M-8（rank7, n_mut44）、CTX-M-2（rank9, n_mut59）、CTX-M-32（rank10, n_mut63）；dict32768 同向（27/14/8/2） | **CTX-M-15**（rank2, n_mut60）、CTX-M-55（rank5, n_mut61）、CTX-M-19（rank8, n_mut2） |
| **TEM** | **TEM-12**（rank6, n_mut1）、**TEM-39**（rank8, n_mut3） | TEM-1（rank1）、TEM-30（rank3）、TEM-33（rank4） |
| **SHV** | **0 个 catalog 载体进 top10** | SHV-1（rank1）、SHV-12（rank2） |
| L18 四档（t3 来源） | 恒 0（T3 只在分类器空间做，设计使然，非"无关系"） | — |

**如何解释"近 WT 功能改变等位为何被救"**：谱系律说救援强度集中在功能改变但离 WT 很近的
等位（CTX-M-27 n_mut2 / CTX-M-14 n_mut1；TEM 侧的 TEM-12 n_mut1、TEM-39 n_mut3）。
在嵌入侧，这些等位确实出现在**分类器实际承载信号的 latent** 的 top 激活名单里，
而同家族内流行但远 WT 的 CTX-M-15（n_mut60）**不在**——即"强度侧"在 latent 侧有**部分呼应**。

但呼应到此为止，三条反证都量化过：
① 去重后承载 latent 的 top 等位并无近 WT 富集（0.587 vs 全库 0.676，中位 3 vs 2）；
② CTX-M 臂里点亮的也包括 CTX-M-1/2/8/32 这些 n_mut 44–63 的远 WT 等位
（点亮集合的 near-WT 占比 0.33–0.50，与臂本底 0.273 同级）；
③ SHV 臂在 t3 来源下完全空，TEM-1/30/33 这些谱系律自己的头部反目不点亮。
所以这是**方向一致的名单级呼应，不是机制定位**：不能说"救援由表达近 WT 变体的
某些 latent 承载"。

## 8. 与既有 SAE 结论的关系

- `results/sae_pooledbh/<dict>/`（四档 L18 的 pooled BH 标注）与 `results/sae/`（权重、meta）
  被原样复用，其"四档 gate 全部 NOT MET"的记录**未被本分析推翻或改写**；
  本分析只是在同一 gate 口径下额外问"救援由谁承载"。
- 新增的 LAST 空间四档是**独立重训**（m3max CPU，dedup342 npz `768fe2e1…`），
  产物落在 `results/sae_rescue_attribution/sae_last_dict*/`，不影响 `results/sae/`。
- 本报告不改写既有数字：救援 Δ / AUROC / 翻转格数全部来自 stored CSV
  （`results/embed_baseline/`、`results/era_matched/`、`results/multi_family_holdout/`），
  并经 G3/G4 门复现。

## 9. 限制（照直写）

1. **描述性、事后、非预注册**；没有独立验证集，主检验的"显著"是口径选择的结果。
2. **有效样本极小**：救援格普遍只有 1–3 个阳性行（family pip/tazo 2R/300S、
   family ertapenem 2R/73S、family ampicillin 252R/1S、TEM aztreonam 3R/374S、
   TEM pip/tazo 124R/1856S）；叠加 §2 的特征塌缩（有效设计点 3–21 个、
   SHV 两格仅 3 点、TEM aztreonam 阳性仅 1 点），任何行级检验的自由度都远低于名义行数。
3. **物种组成混杂**：SHV 臂全部显著性在物种内（E. coli-only）归零，是本报告最干净的阴性判据。
4. **q_within=1 而 q_pooled<0.05** 的家族命中只能算名义边界，不可当承载证据。
5. **字典不达标**：可用档 L0 = 217–3831，全部高于 200 的稀疏阈值；
   "latent 承载"这个问题的前提（可解释的稀疏特征）本身尚未满足。
6. **last-space 配方不 transfer**：同 l1 下退化（cos 0.62 / 0.26），
   需按 MSE 量级重标 l1 才能公平扫 last-space 的超参。
7. **T2 代理不可信**：同格跨档给出 0.024 与 0.976；L18 与 stored 的逐位相等是
   tie 塌缩而非忠实性。**任何"latent 上的探针复现了救援"的表述都不成立。**
8. **T3 只在 2 个 LAST 档、9 个救援格上做**；32768 档的 x-重构 cos 未记录（内存/规模决定，
   由 `track_x` 控制），T2 的 32768 档用 `--skip-t2-32768` 跳过。
9. **genome 级去重只对 SHV 臂可算**（其余臂救援类基因组 <10 不满足门槛），
   因此家族/CTX-M/TEM 臂缺少一个天然的第二口径。

## 10. 产物与复现

分析表（`results/sae_rescue_attribution/`，每张都有 `.sha256` sidecar，14 个全部校验通过）：

| 文件 | 行数 | 内容 |
|---|---|---|
| `latent_cell_compare_primary.csv` | 311296 | T1 主检验逐 latent（p、q_within_arm、q_pooled） |
| `latent_cell_compare_secondary.csv` | 9145 | T1 次级检验汇总行 |
| `latent_test_summary.csv` | 136 | 每档×臂×检验的显著列数 / min q / 类内外样本数 |
| `latent_train_median.csv` | 317 | T1b：命中 latent 的 test/train 中位数与本底 L0 |
| `logreg_latents_cells.csv` | 54 | T2：latent 代理 AUROC vs stored |
| `logreg_latents_topcoef.csv` | 1080 | T2 top-20 \|coef\| 及与 T1 命中重叠 |
| `wd_residuals.csv` | 18 | T3 重构残差、原始/中心化 R²、margin 与残差 std |
| `wd_attribution_top.csv` | 900 | T3 top-50 承载 latent 及贡献份额 |
| `latent_allele_top.csv` | 4760 | 每 latent top-10 激活等位（双来源 `hit_source`） |
| `latent_family_grammar.csv` | 476 | 命中/承载 latent 的家族-功能语法中位数 |
| `lineage_latent_contrast.csv` | 560 | 谱系 catalog × 命中/承载 latent 的点亮对照 |
| `cell_membership.csv` | 33 | 每臂每格的救援/非救援标记与行数 |
| `gates.csv` | 59 | 门检查逐条 |
| `provenance.json` | — | 输入 sha256、库版本、档位 meta、flips、gate_summary、本报告 hash |

复现：

```bash
cd amr-plm
.venv/bin/python experiments/sae_rescue_attribution.py --self-check          # SELF-CHECK OK
.venv/bin/pytest -q tests/test_sae_rescue_attribution.py                     # 1 passed（subprocess 跑 --self-check，PYTHONHASHSEED 0/424242 一致）
.venv/bin/python experiments/sae_rescue_attribution.py --skip-t2-32768       # 正式全 8 档跑，exit 0
.venv/bin/ruff check experiments tests                                        # All checks passed
```

§2 的特征塌缩统计在门管线之外即时计算（不改任何既有产物），口径为：
读 `results/embeddings/genome_features_esmc600m.npz` 的 `features`，
按对应 split npz 的 `test_idx` → `data/processed/audit_v3/labels_genome_drug.csv` 行 →
genome_id → npz 行，`np.unique(X, axis=0)` 计数并按 `sir` 分正/负。
