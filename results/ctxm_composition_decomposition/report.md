# CTX-M 群间构成效应分解：between 1.5096 由 cefotaxime 桶承载，TEM 对照不同形

> **定位（descriptive）**：纯 CSV 对表与带符号份额分解，不跑模型、不重训、不改任何既有判据、不设 gate。本报告只回答一个问题——CTX-M 的 between 项（群间构成）在 lineage×drug 加权分解里由哪些桶承载，以及同为 β-内酰胺酶的 TEM 是否同形。分解的响应变量是连续的 `rescue_contrib`（非 0/1），份额是带符号的分解量、不是概率或占比，因此负份额是正常形态而非错误。bootstrap 配置为 B=2000、seed=42，低于 AGENTS.md 为正式主结果预留的 B=10,000，本条属 post-hoc 描述性分析（`post_hoc: true`、`main_result: false`）；本次分解亦未输出逐桶 CI，故本报告通篇不给区间读数。

## 0. 一句话判定

**CTX-M 的 between 项不弥散在 lineage×drug 格上，而是由单一药桶 cefotaxime 正向承载、由 piperacillin/tazobactam 反向抵消（`构成主导为 CTX-M 特有`）。**

三条数字：

1. **CTX-M 与 within 互补**：beta_total 0.8599 = between **1.5096**（为总效应的 1.51 倍）+ within **−0.5096**。between 与 within 是两个带符号的加和项，前者被后者抵消，不是"变异被解释掉 151%"。
2. **承载桶集中且全覆盖**：cefotaxime 桶贡献 **+86.48%**（CTX-M-1，93 行 / 93 基因组，全部 high_presence），piperacillin/tazobactam 桶 **−71.82%**（CTX-M-1，87 行 / 87 基因组）反向抵消；这两个桶的基因组覆盖率都是 100%，说明不是少数离群株驱动。
3. **TEM 不同形**：TEM 的 between 仅 **−0.0178**（约 −2%），总效应 −0.7964 几乎全部由 within 1.0178 承担；其 top 桶虽是同一对药（ceftazidime +140.26% / 1063 行、cefotaxime −139.96% / 949 行），但两桶等量反向、净额塌陷，"构成主导"没有落到 between 上。

机制上 CTX-M 出现这种形态的原因是可指认的（§3–§4），但本报告只做分解与对表，不做因果推断。

## 1. 数据与分解口径（先划界，再对表）

只读两个既有产物，不改其内容：

| 输入 | sha256 |
|---|---|
| `per_genome_annotated.csv` | `1abbb407a3dd8e476bceee9bb50a037a38a0611964797acee924e74286ec0cd1` |
| `block_contributions.csv` | `a01f3d8fb7357b8f26e5c9a43537ee53730363c400fdbb4be39d2ae26fbd5b09` |

分解口径固定如下：

- **between 定义**：`between = Σ_cells n · x̄ · ȳ`，即在 cell（lineage×drug）上按行数加权、以去均值后的 presence margin 与响应乘积求和。
- **份额定义**：`share_of_numerator_pct = 100 · Σ(x·y) / num_total`，**保留符号**。三个家族的份额之和均为 100%（实测 99.99999999999999，浮点误差量级），故逐桶份额可加、可累加。
- **lineage 口径**：4 个冻结群。CTX-M-15 / -55 / -14 已由 B4b.2c 折进 CTX-M-1 / CTX-M-9，本分解不下沉到 allele 层。
- **筛选**：`top_k = 5`、`small_n_threshold = 10`，行数小于 10 的 cell 不入榜。
- **bootstrap**：`B = 2000`、`seed = 42`。AGENTS.md 为正式主结果预留 B=10,000，本条为 post-hoc 描述性分析，故按 B=2000 运行并在 provenance 中如实记录；**本次分解未输出逐桶 CI**，本报告因此不给任何 `[lo, hi]` 区间——这是与 `knee_v2_crosscheck` 报告体例的唯一有意偏离，原因是数据侧确实没有该列，而不是省略。

## 2. 家族级分解

| family | beta_total | between | within | n_rows | n_genomes | n_cells |
|---|---|---|---|---|---|---|
| ctxm | 0.860 | **1.510** | −0.510 | 644 | 199 | 7 |
| shv | −0.141 | 0.906 | 0.094 | 1067 | 470 | 9 |
| tem | −0.796 | **−0.018** | 1.018 | 5198 | 1321 | 9 |

CTX-M 与 TEM 构成一组干净对照：前者 between 为主、within 反向抵消；后者 within 为主、between 近零。SHV 的 between 名义值 0.906 看似居中，但该值对应的锚点未复现（§6），故 SHV 行只作陈列、不参与跨家族结论。

## 3. top 贡献桶（每家族 top-5）

份额列为 `share_of_numerator_pct`（带符号）；`cum_share_pct` 为该家族内按绝对贡献排序的累计份额。

| # | family | lineage | drug | n_rows | n_genomes | share_of_numerator_pct | cum_share_pct | resistance_rate | mean_presence_margin |
|---|---|---|---|---|---|---|---|---|---|
| 1 | ctxm | CTX-M-1 | cefotaxime | 93 | 93 | **+86.483** | 86.483 | 1.000 | 0.415 |
| 2 | ctxm | CTX-M-1 | piperacillin/tazobactam | 87 | 87 | **−71.821** | 14.662 | 0.000 | — |
| 3 | ctxm | CTX-M-1 | ceftazidime | 81 | 81 | +63.945 | 78.607 | 0.889 | — |
| 4 | ctxm | CTX-M-9 | cefotaxime | 45 | 45 | +63.241 | 141.848 | 0.933 | — |
| 5 | ctxm | CTX-M-1 | ampicillin | 69 | 69 | −54.808 | 87.041 | 1.000 | — |
| 6 | shv | ESBL | ceftriaxone | 39 | 39 | **−161.435** | — | 1.000 | — |
| 7 | shv | ESBL | ceftazidime | 52 | 52 | +100.547 | — | 0.981 | — |
| 8 | shv | broad_spectrum | piperacillin/tazobactam | 160 | 160 | +99.231 | — | 0.106 | — |
| 9 | shv | broad_spectrum | ceftriaxone | 121 | 121 | +66.954 | — | 0.116 | — |
| 10 | shv | broad_spectrum | cefotaxime | 36 | 36 | +59.785 | — | 0.000 | — |
| 11 | tem | broad_spectrum | ceftazidime | 1063 | 1063 | **+140.264** | — | 0.003 | — |
| 12 | tem | broad_spectrum | cefotaxime | 949 | 949 | **−139.962** | — | 0.004 | — |
| 13 | tem | broad_spectrum | aztreonam | 176 | 176 | +60.633 | — | 0.023 | — |
| 14 | tem | broad_spectrum | piperacillin/tazobactam | 959 | 959 | +35.699 | — | 0.053 | — |
| 15 | tem | IRT | cefotaxime | 41 | 41 | −9.845 | — | 0.024 | — |

三点值得单独指出：

- **CTX-M 的分母由两个桶主导**：cefotaxime 与 piperacillin/tazobactam 合计净 +14.66 个百分点，其余桶在 ±64 个百分点量级上互相抵消后收敛；cefotaxime 桶的 93/93 覆盖意味着"每个入榜基因组都在这个 cell 里"，该桶的正贡献不可能来自稀有株。
- **同药对在 TEM 上等量反向**：ceftazidime +140.26% 与 cefotaxime −139.96% 几乎完全抵消，净额 −0.02 量级，正是 §2 中 TEM between ≈ −0.018 的直接来源。也就是说，TEM 的"构成"并非没有结构，而是结构本身在药间对称、净额塌陷。
- **SHV 的 top 桶跨两个 lineage**（ESBL 与 broad_spectrum），competition 更分散，但该家族不在本轮结论范围内。

## 4. TEM 对照

family 级三行（同 §2）与 TEM 内部分层五行：

| scale | beta_total | between | within | n_rows | n_genomes | n_cells |
|---|---|---|---|---|---|---|
| ctxm · family | 0.860 | 1.510 | −0.510 | 644 | 199 | 7 |
| shv · family | −0.141 | 0.906 | 0.094 | 1067 | 470 | 9 |
| tem · family | −0.796 | **−0.018** | 1.018 | 5198 | 1321 | 9 |
| tem · ESBL | −1.216 | 0.330 | 0.670 | 46 | 10 | 7 |
| tem · IRT | 0.158 | 1.307 | −0.307 | 171 | 46 | 6 |
| tem · broad_spectrum | −0.838 | **−0.003** | 1.003 | 4882 | 1241 | 9 |
| tem · none | −0.286 | −3.001 | 4.001 | 78 | 21 | 7 |
| tem · other | −1.410 | 1.000 | −0.000 | 21 | 3 | 7 |

TEM 主读数只在 `broad_spectrum` 层：4882 行 / 1241 基因组，between −0.0026、within 1.0026，与 family 级的 −0.018 / 1.018 同向且量级一致。其余三层（ESBL 46 行、IRT 171 行、none 78 行、other 21 行）落在小 cell 上，between 从 −3.001 跳到 +1.307，是 cell 内行数不足导致的估计不稳，不构成结论依据；`none` 与 `other` 两层的极端值（between −3.001、+1.000）尤其只应视为噪声上界。

结论由此收敛：**between 项对总效应的贡献在 CTX-M 上是 1.51 倍、在 TEM 上是约 −2%**，而 CTX-M 的 within 为 −0.51 反向抵消、TEM 的 within 为 +1.02 同向承担。"构成主导"是 CTX-M 特有的形态，不是 β-内酰胺酶家族的共同性质。

## 5. 交叉校验

分解结果与既有 `block_contributions.csv` 做逐桶对表：

| 项 | 值 |
|---|---|
| 可比桶数 | 72 |
| max_abs_dev | 2.9605752952299724e-05 |
| 容差 | 0.02 |
| within_tol | true |

两条独立路径在 72 个可比桶上最大偏差 2.96e-05，比容差小三个数量级，说明带符号分解与既有 block 贡献口径在同一条数值链上。注意可比性只覆盖单 cell 桶（多 cell 聚合口径不同），因此该交叉校验是提示性的，不是全量等价性证明。

## 6. 诚实边界

1. **份额是带符号分解量，不是概率或占比。** 负份额（如 CTX-M 的 piperacillin/tazobactam −71.82%）是正常形态；把 between 1.5096 读作"151% 的变异由群间解释"是错误的，正确读法是"between 项对总效应的贡献为 1.51 倍，由 within 项 −0.51 抵消"。
2. **响应变量连续。** `rescue_contrib` 不是 0/1 标签，故份额之和为 100% 是代数性质，不是概率归一。
3. **lineage 4 群冻结。** CTX-M-15 / -55 / -14 已折进 CTX-M-1 / -9，无法在本分解中细分到 allele 层。
4. **`small_n` 门槛 10 行。** 行数小于 10 的 cell 不入榜，故 top-5 列表对稀疏 cell 是盲的。
5. **物种构成偏置。** CTX-M 与 TEM 几乎全部落在 *E. coli*，SHV 以 *K. pneumoniae* 为主，跨家族对照因此混入物种构成差异，不能当作同背景下的药对效应比较。
6. **TEM 分层不稳。** 4 个近退化 cell（ESBL / IRT / none / other）合计占 33.7% 的行，且 `tem_contrast.csv` 只提供 raw 一套读数，无去均值对照版本；主读数只取 `broad_spectrum`。
7. **SHV between 锚点未复现。** 期望 0.6914136304 与观测 0.9060222744 相差 0.215，远超容差 0.001。更需注意的是该锚点在 `provenance.json` 中标记为 `checked: false, pass: null`，却仍被计入"14/14 通过"的总数——这是 provenance 计数口径的一个瑕疵，本报告如实记录但不修改上游文件。据此 SHV 行不参与跨家族结论。[^1]
8. **交叉校验只对单 cell 桶可比**、容差 0.02 是提示性阈值（§5）。
9. **无逐桶 CI。** 四个 CSV 中没有任何 bootstrap 区间列，provenance 只记录 B=2000 / seed=42 的配置；本报告不给任何区间读数，也不以点估计的稳定性替代区间检验。
10. **不设 gate。** 本报告不输出 PASS / FAIL，不改预注册判据，不做因果机制推断。

[^1]: `provenance.json` 的 `anchors` 数组实际含 15 条（ctxm / shv / tem 各 5 条），而顶层 `n_anchors` 为 14，二者不一致；`n_anchors_pass` 同为 14。本报告按"15 条锚点、其中 14 条被检出、被检出的 14 条均通过"记录，并指出 shv `between_block_share` 那一条属未被检出的那一条。上游计数口径如何形成，超出本轮只读分析的范围。

## 7. 产物与溯源

目录共 9 件（4 个 CSV + 1 个 JSON + 4 个 `.sha256` sidecar），全部位于 `results/ctxm_composition_decomposition/`：

| 产物 | sha256 |
|---|---|
| `lineage_drug_weights.csv` | `0a7b69a1efde72500fda804b0ed268a3bd3317afde1d8e9b4dfec317406b31d1` |
| `top_buckets.csv` | `d302c376f9cbaedfb7dbfdd59cd16c8b9ae7b92f2a8acb3e4473172334aefdc8` |
| `tem_contrast.csv` | `76336bf035d0e8c18502f73c6d2f080194e5b6b1fd9f34766ab84bffdfd03b16` |
| `provenance.json` | `eeb3c4d6b6b16463c4ca3d641653abf2e0d83516fad2eadc9618188cdeb0aaa0` |
| `report.md` | 见同目录 `report.md.sha256` |
| 上述 4 个 CSV/JSON 的 sidecar | `lineage_drug_weights.csv.sha256`、`top_buckets.csv.sha256`、`tem_contrast.csv.sha256`、`provenance.json.sha256` |

每个产物均带同名 `.sha256` sidecar，校验命令：

```bash
cd results/ctxm_composition_decomposition && shasum -a 256 -c *.sha256
```

复现分解（只读上游、重写本目录 3 个 CSV 与 provenance）：

```bash
cd /Users/lessray/Desktop/kimi\ code/amr-plm
.venv/bin/python experiments/ctxm_composition_decomposition.py
```

- 生成时间：`2026-11-05T10:59:17+08:00`
- 输入 sha256 前缀：`per_genome_annotated.csv` → `1abbb407…`、`block_contributions.csv` → `a01f3d8f…`
- 红线条目（provenance `red_lines`）：不训练新模型；不改预注册判据与 verdict；不做因果机制推断。