# knee × V≥2 交叉验证：C 线 operating knee 与 B 线救援翻盘格是不是同一批格

> **定位（descriptive）**：纯 CSV 对表，不跑模型、不重训、不改任何判据、不设 gate。把 `results/risk_coverage/` 的 7 格 knee 与 `results/rescue_cell_portrait/` 的 6 个可信翻盘格放到同一张表上，算重合与秩相关。所有比例、秩相关与 bootstrap 区间都是描述性的；6 个正例、6 个药物、18 个模型格都不支撑确定性结论。

## 0. 一句话判定

**部分扣合：drug 轴重合有限，B 的排序特征只在同向性上部分传递，两条线不是同一批格（`partial`）**。三条数字：

1. **drug 轴重合只有 2/4**：knee 的 4 个药物（ampicillin, ceftazidime, meropenem, piperacillin/tazobactam）与 B 的 5 个翻盘药物（物种内 4 个）交集只有 ceftazidime, piperacillin/tazobactam，Jaccard **0.333**（并集 6）。7 个 knee 格中 5/7 落在有翻盘药物的格上；6 个翻盘格中 3/6 落在 knee 药物下、1/6 连物种都对不上。
2. **C 内部的排序逻辑确实就是「presence 弱 + Δ 大」**：knee 分数 vs 自身 presence ρ = **-0.816** [-0.941, -0.522]，vs 自身 embedding Δ ρ = **0.934** [0.731, 1.000]。所以问题不在 knee 的排序口径，在**换到 B 的同一批特征上还剩下多少**。
3. **B 的同类特征只部分传递**：18 格上 B 的药物级 presence vs C 的 knee 分数 ρ = -0.467 [-0.806, 0.048]（方向对、区间含 0）；B 的 Δ 中位 ρ = 0.204 [-0.323, 0.690]；「该药有无翻盘」计数 ρ = 0.098。**方向一致、量级不够**。

机制上不重合的原因是可指认的（§5）：B 的 5 个同种翻盘中有 5 个是 **家族条件**的（同药还有别的家族不翻），而 C 的 cell 把家族轴折叠掉了；两边连「同一个药」的 presence 水平都对不上（最大差 0.218，ampicillin）；B 的可信翻盘还多一道 V≥2 + reportable 闸，C 的回放没有对应闸。

## 1. 单位不可直接对齐（先划界，再对表）

| 维度 | C 线（risk_coverage） | B 线（rescue_cell_portrait） |
|---|---|---|
| 单位 | (species, drug, model) | (family, species, drug) |
| 物种 | Escherichia coli | Escherichia coli, Klebsiella pneumoniae |
| 切分 | early_warning 时间外推（test 392 基因组） | family_era_matched / amg / sul_dfr 家族留出 + era 匹配 |
| 行集 | 每格 44–295 条有真值行，合计 4,146 | 每格 n_test 9–1,980（跨 5 个 space） |
| 规模 | 18 个可路由模型格（6 药 × 3 模型） | 49 个 V≥2 阈上格 → 6 个可信翻盘 |
| 家族轴 | **无**（一个 drug cell 混合全部家族） | 有（B 的核心区分维度） |
| 模型轴 | 有（logreg/rf/xgb 各一格） | 只作稳健性次读数（`credible_flip_*`） |

因此唯一可对齐的投影是 **(species, drug)**。家族轴不插补、不推断——它是 B 的信息来源，也是 C 结构性缺失的那一维。**任何「重合度」在本文里都只是 drug 轴上的重合度。**

## 2. 两份精确名单

**C：knee 7 格**（`operating_points.csv`，`role=knee`，rank 7 / 7 of 18 / 覆盖 45.7% 行 / 中位 Δ 0.270）

| knee rank | cell | 状态 | n_test | R/S | presence | embedding | Δ_emb | Δ_route | 同药有 B 翻盘 |
|---|---|---|---|---|---|---|---|---|---|
| 1 | `ampicillin|logreg` | OK | 229 | 228/1 | 0.022 | 0.136 | 0.114 | 0.561 | 否 |
| 2 | `piperacillin/tazobactam|rf` | OK | 295 | 1/294 | 0.449 | 0.922 | 0.473 | 0.473 | 是 |
| 3 | `piperacillin/tazobactam|xgb` | OK | 295 | 1/294 | 0.381 | 0.798 | 0.417 | 0.417 | 是 |
| 4 | `meropenem|rf` | DEFAULT_NO_OOF | 288 | 1/287 | 0.453 | 0.723 | 0.270 | 0.270 | 否 |
| 5 | `piperacillin/tazobactam|logreg` | OK | 295 | 1/294 | 0.415 | 0.673 | 0.259 | 0.259 | 是 |
| 6 | `ceftazidime|rf` | OK | 247 | 146/101 | 0.408 | 0.884 | 0.476 | 0.223 | 是 |
| 7 | `ceftazidime|xgb` | OK | 247 | 146/101 | 0.639 | 0.819 | 0.180 | 0.180 | 是 |

**B：6 个可信翻盘格**（`cells_annotated.csv`，`credible_flip=1`）

| 家族 | species | drug | V | n_test | R/S | presence | embedding | Δ | ΔCI | 同药在 knee |
|---|---|---|---|---|---|---|---|---|---|---|
| CTX-M | Escherichia coli | `piperacillin/tazobactam` | 11 | 302 | 2/300 | 0.087 | 0.631 | 0.544 | [0.169, 0.903] | 是 |
| SHV | Escherichia coli | `cefotaxime` | 3 | 100 | 21/79 | 0.554 | 0.833 | 0.279 | [0.096, 0.442] | 否 |
| SHV | Escherichia coli | `ceftazidime` | 3 | 100 | 21/79 | 0.595 | 0.922 | 0.327 | [0.218, 0.428] | 是 |
| TEM | Escherichia coli | `aztreonam` | 10 | 377 | 3/374 | 0.274 | 0.532 | 0.258 | [0.122, 0.348] | 否 |
| TEM | Escherichia coli | `piperacillin/tazobactam` | 21 | 1980 | 124/1856 | 0.438 | 0.547 | 0.109 | [0.048, 0.170] | 是 |
| aac(3)-IIe | Klebsiella pneumoniae | `tobramycin` | 2 | 118 | 39/79 | 0.373 | 0.506 | 0.134 | [0.020, 0.242] | 否 |

## 3. 重合：drug 轴 Jaccard 0.333

| 口径 | 交集 | 并集 | Jaccard | 读法 |
|---|---|---|---|---|
| drug 轴（species 内） | 2 | 6 | 0.333 | 一半重合，一半各自独占 |
| knee 模型格 → 有翻盘药物 | 5/7 | 7 | — | knee 有 2 格落在 B 零翻盘的药上 |
| B 翻盘 → 在 knee 药物下 | 3/6 | 6 | — | 1/6 连物种都不在 C 的范围内 |
| family × drug 精确格 | 0/6 | — | — | C 没有家族轴，精确格**不可定义** |

- **knee 独有 2 格**：`ampicillin|logreg`（presence 0.022，228R/1S，OK）；`meropenem|rf`（presence 0.453，1R/287S，DEFAULT_NO_OOF）。B 在这些药上有同种细胞但 0 可信翻盘：它们不是被 B 否证，而是**B 没有对应的可翻证据**（一条是 presence 塌方型、一条是结构缺口格）。
- **B 独有 3 格**：SHV×cefotaxime（Δ 0.279，Escherichia coli，同药 C 的 Δ_route 中位 -0.270）；TEM×aztreonam（Δ 0.258，Escherichia coli，同药 C 的 Δ_route 中位 -0.162）；aac(3)-IIe×tobramycin（Δ 0.134，Klebsiella pneumoniae，C 无同种细胞）。这些格与 knee 的差异正是 §5.1 的家族条件性——单家族翻盘在 C 的跨家族平均里被稀释，或被物种边界挡在外面。

**反事实选格（B 规则套到 C 上）**：若按「该药存在 B 可信翻盘」选格，会选中 12/18 格；与 knee 的交集 5/12（precision 41.7%、recall 71.4%、Jaccard 0.357）。即 B 规则是**过度选取**：它点名的 4 个药里，C 只在 2 个上真的吃到收益。

## 4. 排序信号：C 内部成立，跨线只部分成立

秩相关全部为 Spearman，bootstrap B=2,000（seed 42）。`n_distinct_x` 是关键：18 格行上 B 特征按药物继承，实际只有 6 个不同取值，所以同时给 6 个药物级行。

| 层 | x | y | n | 不同 x 值 | ρ | 95% 区间 | 与假设同向 |
|---|---|---|---|---|---|---|---|
| c18_model_cell | c_presence | c_delta_route | 18 | 18 | -0.816 | [-0.941, -0.522] | yes |
| c18_model_cell | c_delta_embedding | c_delta_route | 18 | 18 | 0.934 | [0.731, 1.000] | yes |
| c18_model_cell | c_presence | c_delta_embedding | 18 | 18 | -0.771 | [-0.925, -0.437] | yes |
| c18_model_cell | b_presence_med | c_delta_route | 18 | 6 | -0.467 | [-0.806, 0.048] | yes |
| c18_model_cell | b_presence_min | c_delta_route | 18 | 6 | -0.266 | [-0.662, 0.270] | yes |
| c18_model_cell | b_delta_med | c_delta_route | 18 | 6 | 0.204 | [-0.323, 0.690] | yes |
| c18_model_cell | b_delta_max | c_delta_route | 18 | 6 | 0.154 | [-0.408, 0.635] | yes |
| c18_model_cell | b_flips_n | c_delta_route | 18 | 3 | 0.098 | [-0.507, 0.616] | yes |
| c6_drug | b_presence_med | c_delta_route_med | 6 | 6 | -0.371 | [-1.000, 0.800] | yes |
| c6_drug | b_delta_min | c_delta_route_med | 6 | 6 | 0.714 | [-0.337, 1.000] | yes |
| c6_drug | b_delta_med | c_delta_route_med | 6 | 6 | 0.429 | [-0.800, 1.000] | yes |
| c6_drug | b_delta_max | c_delta_route_med | 6 | 6 | 0.314 | [-1.000, 1.000] | yes |
| c6_drug | b_flips_n | c_delta_route_med | 6 | 3 | 0.309 | [-0.905, 1.000] | yes |
| c6_drug | c_presence_med | b_presence_med | 6 | 6 | 0.600 | [-0.600, 1.000] | yes |
| c6_drug | c_pos_frac | b_pos_frac | 6 | 4 | 0.136 | [-0.949, 0.949] | yes |
| c6_drug | c_delta_embedding_med | c_delta_route_med | 6 | 6 | 0.943 | [0.515, 1.000] | yes |

读法，按可核查顺序：

1. **knee 排序 = presence 弱 + Δ 大（在 C 自己的行集上）**：ρ(presence, Δ_route) = -0.816、ρ(Δ_emb, Δ_route) = 0.934。knee 组的 presence 中位 0.415、非 knee 组 0.598；Δ_route 中位 0.270 vs -0.194。这一条是 C 线自己的构造，**不构成跨线证据**。
2. **B 的 presence 有一半的同向排序力**：18 格 ρ = -0.467 [-0.806, 0.048]，方向对（B 说 presence 越弱越好），但区间刚跨 0；6 药 ρ = -0.371 [-1.000, 0.800]，n=6 完全无判别力。
3. **B 的 Δ 传递更弱**：18 格 ρ(Δ_med) = 0.204、ρ(Δ_max) = 0.154；6 药上 ρ(Δ_min) = 0.714 [-0.337, 1.000] 是唯一的较高读数，但它是**事后挑出来的聚合方式**（」最差家族也有增益」），换 Δ_max 只有 0.314。聚合方式的敏感性本身就是「信号不牢」的证据。
4. **同名轴的水平都对不上**：6 药上 C 的 presence 中位 vs B 的 presence 中位 ρ = 0.600 [-0.600, 1.000]，而**水平差**最大到 0.218（ampicillin：C 0.221 vs B 0.439）。符号一致度 ρ(C 模型正号比例, B 家族正号比例) = 0.136。两线测的是**不同行集上的同名量**，不是同一个量的两次测量。

## 5. 为什么不重合（三条可指认的机制）

**5.1 家族轴被折叠**——同一药物在不同家族上符号相反，C 的 drug cell 把它们平均掉：

| drug | B 家族数 | B 家族 Δ（逐家族） | B Δ>0 家族占比 | B 翻盘 | C 模型 Δ_route（逐模型） | C 正号模型占比（Δ_emb） | 在 knee |
|---|---|---|---|---|---|---|---|
| `aztreonam` | 3 | CTX-M -0.135; SHV 0.433; TEM 0.258 | 66.7% | 1 | logreg -0.274; rf -0.162; xgb -0.044 | 0.0% | 否 |
| `cefotaxime` | 3 | CTX-M -0.373; SHV 0.279; TEM -0.271 | 33.3% | 1 | logreg -0.651; rf -0.194; xgb -0.270 | 0.0% | 否 |
| `ceftazidime` | 3 | CTX-M -0.243; SHV 0.327; TEM -0.115 | 33.3% | 1 | logreg -0.519; rf 0.223; xgb 0.180 | 66.7% | 是 |
| `piperacillin/tazobactam` | 3 | CTX-M 0.544; SHV 0.145; TEM 0.109 | 100.0% | 2 | logreg 0.259; rf 0.473; xgb 0.417 | 100.0% | 是 |

- B 的 5 个同种翻盘中有 5 个是**家族条件**的（同药还有别的家族不翻）；C 侧只有一个 Δ，等于把家族轴做了加权平均。被 knee 排除的翻盘药（aztreonam, cefotaxime）的模型正号占比 0.0%、0.0%——单家族翻盘在跨家族平均里被抵消，于是整格不进 knee。
- 被 knee 保留的翻盘药（ceftazidime, piperacillin/tazobactam）的模型正号占比 66.7%、100.0%；其中 piperacillin/tazobactam 是家族全正-模型全正的极端一致格，独占 knee 的 3/7 个格位。**「进不进 knee」取决于这个药上家族翻盘的比例，而不是某个家族翻没翻。**
- 家族正号占比与模型正号占比的一致性只有 ρ = 0.136 [-0.949, 0.949]：家族构成没有线性传递到模型格。

**5.2 行集不同**。C 是 time split（≤2017 → 2018–2023，392 基因组），B 是 family 留出 + era 匹配。同一个药两边的 presence 水平差到 0.218（ampicillin），测试规模也不同（aztreonam：C [44] 行 vs B 按家族 [17, 47, 377]）。所以即便「药名相同」，也不是同一批行。

**5.3 可信度闸不同**。C 的回放对每格只要求 status ∈ {OK, DEFAULT_NO_OOF}；knee 的 7 格里 5 格的少数类 ≤1 行（`ampicillin|logreg` 228R/1S、`meropenem|rf` 1R/287S、`piperacillin/tazobactam|logreg` 1R/294S、`piperacillin/tazobactam|rf` 1R/294S、`piperacillin/tazobactam|xgb` 1R/294S），其中 1 格是 `DEFAULT_NO_OOF`（meropenem|rf）。B 侧则先过 V≥2 机械闸、再走冻结的 reportable/train_fragile 规则；但 B 也不干净：6 个翻盘里 2 个少数类 ≤3 行，机制闸管的是可辨识性，不是类平衡。**两条线都不是「强力证据集」，但薄弱点不在同一个维度**——C 薄在类平衡，B 薄在家族样本量与机制闸。

## 6. 判定

脚本内置的三分法（descriptive，非预注册判据）：`linked` 需 drug 轴 Jaccard ≥ 0.60 且 B 的 presence/Δ 传递的 bootstrap 区间都排除 0 且方向正确；`not_linked` 需 Jaccard ≤ 0.20 且两条传递区间含 0、|ρ| < 0.20；其余为 `partial`。

实测：Jaccard **0.333**、presence 传递 ρ -0.467 [-0.806, 0.048]、Δ 传递 ρ 0.204 [-0.323, 0.690] → **`partial`（部分扣合）**。

支撑这一判定的四条：

- 重合不是「高」：drug 轴 2/4、Jaccard 0.333；knee 有 2/7 格、B 有 3/6 格各自独占；family 精确格 0/6 可定义。
- 排序信号**同方向但不同源**：C 侧排序逻辑就是「presence 弱 + Δ 大」（ρ -0.816 / 0.934），B 侧同类特征传过来只剩 -0.467 / 0.204，且区间含 0。
- 差异来源可指认：家族轴折叠（§5.1）+ 行集不同（§5.2），不是「噪声」。
- 反事实选格显示 B 规则会过度选取（12/18 格，precision 41.7%），说明**两线的排序信号确实不同源**：B 只回答「这个家族×药要不要开」，C 回答「这个药×模型在混合家族行集上开不开」。

## 7. 讨论章可直接引用的划界句

1. > 「部署回放的保守 knee（7 格、45.7% 覆盖、7/7 格 CI 全正）与救援画像的 6 个可信翻盘格只在药物轴上重合 2/4（Jaccard 0.333）；前者 7 格中 5 格落在有翻盘的药上，后者 6 格中 3 格落在 knee 药下、1 格连物种都不在回放范围内。两条线指向的是同一批**药**的两半，不是同一批**格**。」
2. > 「两条线的排序依据名义上是同一个（presence 弱、Δ 大），实际同源程度有限：该规则在 C 的行集上几乎完全决定排序（ρ(presence) = -0.816、ρ(Δ) = 0.934），把 B 的同名特征搬到 C 的格上只剩 ρ = -0.467（presence）与 0.204（Δ 中位），区间均含 0。原因不是任何一个信号错了，而是 C 把 B 的核心维度（家族）折叠掉了：B 的 5 个同种翻盘中有 5 个是家族条件的（同药还有别的家族不翻），单家族翻盘在跨家族平均里会被稀释。」
3. > 「因此本交叉验证的结论是**部分扣合**：证据链在『presence 弱 + Δ 大 → 值得开嵌入臂』这一层可以互相引用，但不能把 knee 的 7 格当作『已经过 B 画像验证的 7 格』，也不能把 B 的 6 个翻盘格当作『部署回放可复现的 6 格』。引用任一侧的具体格名单时必须带上单位口径（drug×model vs family×species×drug）。」

## 8. 诚实边界

1. **样本量**：6 个翻盘格、6 个药物、18 个模型格。所有 6 药秩相关 n=6，bootstrap 区间宽度接近 [−1, 1]（见 `rank_correlation.csv`），**不能当检验用**。
2. **18 格行不是 18 个独立点**：B 特征按药物继承，`n_distinct_x` = 6；18 格上的 ρ 实质是 6 个药物点按 3 模型重复加权。已在表里逐行标注。
3. **B 特征只对 E. coli 同种细胞做聚合**：K. pneumoniae 的 tobramycin 翻盘无法投影；聚合方式（min/median/max）是事后枚举的，报告里同时给出全部三种取值，并明确标注哪一种读数是事后挑出来的。
4. **C 侧 5/7 knee 格少数类 ≤1 行**：这些格的 per-cell AUROC 实质是「单行 vs 其余」的比较，方差极大；本脚本不重算 AUROC，只照抄回放。这不是本文能修的问题，是 knee 本身的薄弱点。
5. **跨机漂移照旧**：C 侧全部数字是 m4 本地代跑，rf 对 win4070 canonical 有 5.97e-3 量级漂移（`pending_canonical_win4070`）；B 侧 logreg 为 v2 表原行、rf/xgb 为 win4070 canonical。本文不掩盖、也不改写任何一侧。
6. **不设 gate**：本文不产生 PASS/FAIL，不进 G0'–G5，不修改 A4.1 的 7/10（fail-closed）/10/10（CI 口径）/ random 0 / time 0，也不修改 B 线的 6/49 = 12.2% 平台。

## 9. 复现与产物

```bash
.venv/bin/python experiments/knee_v2_crosscheck.py             # 真跑，写本目录
.venv/bin/python experiments/knee_v2_crosscheck.py --self-check
.venv/bin/python experiments/knee_v2_crosscheck.py --dry-run   # 合成数据，不读仓库产物
.venv-ci/bin/pytest -q tests/test_knee_v2_crosscheck.py
```

| 文件 | 内容 |
|---|---|
| `report.md` | 本报告 |
| `cell_overlap.csv` | 19 行：7 个 knee 模型格 + 6 个翻盘格 + 6 个 drug 轴行，两侧全字段并列 |
| `rank_correlation.csv` | 16 条秩相关（18 格层 / 6 药层），含 bootstrap 区间与方向一致性 |
| `knee_v2_crosscheck_stats.json` | 锚点、重合统计、判定、两张 CSV 的全列字典 |
| `provenance.json` | 输入/输出 sha256、运行参数（B、seed）、脚本 sha256 |

每个产物均带 `.sha256` sidecar；本脚本只写本目录（`--out` 越界即拒）。

生成：`experiments/knee_v2_crosscheck.py`，2026-11-04T22:44:29+00:00；输入 knee 表 sha256 `c898355d1984c100…`、回放表 `ab13aec5004ac9e8…`、画像表 `7731a243ba6fa0ea…`。
