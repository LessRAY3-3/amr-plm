# 研究 D4b：ProSST-2048 结构条件臂能否突破 4/14 封顶

- 问题：把结构条件语言模型（ProSST-2048，需 ESMFold2 结构 token）接入 zs_09 的连续严重度分数臂，
  能否在 family 折的 14 个边缘格上把「ΔCI 下界 > 0」的补活计数推过既有封顶。
- 执行机：m4（本机，M4 Air 16GB）打分；折叠在 m3（CPU fp32，`nice -n 10`，≤4 线程）。
- 口径：split=family（frozen，labels sha `38a5a4f6ea59016c…`）；物种 Escherichia coli；
  models=logreg,xgb；seeds 42,43,44；grouped paired bootstrap B=10,000（单位 genome_id）；
  **rf 未跑 → 全部含 rf 的读数标 `pending_canonical_win4070`**。
- 质量闸：presence 16/16、embedding 16/16、D1 一致性闸（`--d1-ref results/zs_rescue/paired_delta.csv`）
  全部通过（worst abs_diff ~5.6e-17）；未改任何既有数字。

## 1. headline：不能突破，2/14

| entry | scheme | 补活 n/14 | 可评格 | mean Δ_edge | 显著为负 | mean Δ_OK(24) |
|---|---|---|---|---|---|---|
| indep_esmc-600m | indep | **3** | 10 | +0.002 | 2 | +0.090 |
| **indep_prosst2048** | indep | **2** | 10 | **-0.040** | **1** | +0.035 |
| joint_esmc-6b | joint | 2 | 10 | -0.015 | 1 | +0.076 |
| indep_ambloop | indep | 1 | 10 | -0.098 | 2 | +0.082 |
| indep_ambdist | indep | 0 | 10 | -0.132 | 3 | +0.049 |
| indep_ctxm14dms | indep | 0 | 10 | -0.130 | 3 | +0.036 |

- 14 边缘格里 **4 格是 rf**（aztreonam/cefotaxime/ceftazidime/ceftriaxone × rf），本轮未跑 rf，
  故实际可评口径是 **10 格**；ProSST 补活 `aztreonam/logreg`（+0.292）与 `ceftazidime/logreg`（+0.127）。
- **结论：连续严重度分数换到结构条件语言模型（ProSST-2048）并不能突破封顶**——补活计数 2/14，
  低于同跑的 indep_esmc-600m（3/14），与 joint_esmc-6b 持平但 OK 格均值增益更小（+0.035 vs +0.076）。
  6 个臂的补活**并集只有 3 个格**（aztreonam、ceftazidime、meropenem，全 logreg），
  且这 3 格每格都被 ≥2 个臂补活；xgb 与 ertapenem/cefotaxime/ceftriaxone 无臂可救。
- ProSST 补活的 2 格是 indep_esmc-600m 补活 3 格的**真子集**——该臂没有带来任何别的臂到不了的位置，
  即结构条件在「哪些格可救」上没有开辟新的可救集。

## 2. 为什么只需要 9 条折叠（设计判断）

zs_08 的 `indep` scheme 打分背景恒为**家族 WT 参考序列**：`scheme_ref_choice(row,"indep")` 给出
`("allele", jobs_ref_allele, "ref_pos")`，`cmd_marginal` 实际 forward 的是 `seqs[ref_id]` 而非等位序列。
ProSST 的 structure tokens 必须与被打分的序列逐残基对齐，因此 `indep_prosst2048` 臂只需覆盖
92 条等位所依赖的 **9 个 distinct ref_allele**：

CTX-M, CTX-M-1, CTX-M-15, CTX-M-200, CTX-M-32, CTX-M-40, CTX-M-9（291/290 aa）、SHV-1, TEM-1（286 aa）。

per-allele 结构只属于本臂的 `joint` 变体（打分背景换成等位自身），那需要 92 条折叠 → 见 §5 遗留。

92 条等位的实际打分规模：**159 个替换、71 次 masked forward**（按 (ref,pos) 去重）、
6 条 0 替换等位按 zs_08/zs_10 约定记 `dllr = 0.0`。分数表 ΔLLR 范围 -8.90…+7.55，86 个不同值，全有限。

## 3. 两个必须先修的缺陷（都是本轮实测发现）

### 3.1 ProSST-2048 的 LM head 未被加载，每次载入随机初始化（严重）

`AI4Protein/ProSST-2048` 的 `model.safetensors` 有 275 个张量，其中
`cls.predictions.transform.{dense,LayerNorm}.{weight,bias}` 都在，但**没有
`cls.predictions.decoder.weight`**，且 `config.json` 不含 `tie_word_embeddings`。
于是 `from_pretrained` 报 `cls.predictions.decoder.weight | MISSING | — newly initialized`，
**masked-LM 头是随机矩阵**。实测：同一序列、同一结构 token、同一位点，
两次独立加载的 logP 差 **1.39 nat**；两次 zs_12 全表跑出的等位 ΔLLR 最大差 **2.21**、平均差 **0.49**
（CPU 与 MPS 皆如此，与结构 token 缓存命中无关）。该模型代码自己写着
「The output weights are the same as the input embeddings」并把 decoder 列入
`_tied_weights_keys`，即**本应 tied 到输入 embedding**。

处置：`zs_12.tie_lm_head()` 在打分前把 `cls.predictions.decoder.weight` 就地 copy 为
`prosst.embeddings.word_embeddings.weight`（形状 25×768 相符），并 fail-closed 校验
tie 后两者逐元素相等，否则拒绝打分。tie 后两次独立加载 logP **完全一致（Δ=0.0）**，
两次全表跑出**同一 sha256 `95db239a0772aa5b…`**。

> **影响范围超出本臂**：`scripts/23_prosst_score.py` 的 `ProSSTScorer` 没有做这个 tie，
> 凡经 23 打分的 ProSST ΔLLR（含仓内既有 KPC 面板产物）都建立在随机初始化的头上、不可复现。
> 本轮**未修改 23**（红线：不动既有产物），只在新脚本内本地修复并把证据写进 provenance
> （`results/zs_rescue_prosst/prosst_allele_scores.provenance.json` 的 `lm_head` 字段）。
> 建议后续：给 23 加同样的 tie（或 `tie_word_embeddings` 声明）并复核既有 ProSST 数字。

### 3.2 pLDDT 注解列解析错（小）

PDB 原子名占 13–16 列且右对齐（CA 是 `" CA "`），原先按 `line[12]=="C" and line[13]=="A"`
匹配 → 一个 CA 都取不到 → `max()` 空序列崩溃。改为 `line[12:16].strip()=="CA"`，
并对「无 CA 行」返回空（该列纯注解，不参与任何门）。

## 4. 折叠规格与降档校准（诚实标注）

m3 无空闲 GPU（LoRA-6B 队列占用），且 CPU 必须 **fp32**（bf16 在 CPU 崩 `F.linear` dtype），
故本臂用 **ESMFold2 3 loops × 15 sampling steps，CPU fp32，1 diffusion sample**，
而仓内 canonical 结构是 **10 × 50，MPS**。

KPC-2 三套结构对照（`scripts/zs_12b_fold_sampling_calibration.py`，tie head 后打分）：

| pair | 结构 token 一致率 | mean abs ΔLLR | max abs ΔLLR |
|---|---|---|---|
| CPU 3×15 vs canonical MPS 10×50 | 155/293 = **0.5290** | 0.6796 | 4.2493 |
| CPU 10×50 vs canonical MPS 10×50 | 150/293 = **0.5119** | 0.8148 | 6.9733 |
| CPU 3×15 vs CPU 10×50 | 241/293 = **0.8225** | 0.4848 | 8.0185 |

pLDDT 均值反而几乎不动：CPU 3×15 = 0.9700、CPU 10×50 = 0.970493、canonical MPS 10×50 = 0.96948。

**读数**：结构 token 的不稳定主要来自 **CPU/fp32 移植**（一致率 0.512），
**采样降档本身代价更小**（两套 CPU 折叠互认 0.8225）；pLDDT 这类全局指标看不出这个差别。
含义：本臂的绝对数值不可与 GPU canonical 臂直接比较，只能在**同一套 CPU 3×15 结构内**横比——
本轮的补活计数正是同一口径内 6 臂横比，结论方向可用；
但 mean |ΔLLR| 0.68 nat 与本臂等位分数的量级同阶，**这是本臂最大的可信度限制**。

m3 CPU 计时（供可行性判断）：KPC-2(293aa) 3×15 = 262.9s、10×50 = **641.4s**；
9 个 ref（286–291aa）3×15 每条 220–247s，RSS 18.8–21.7 GiB。
→ 若做 `joint` 变体的 92 条 canonical 10×50 折叠，m3 单队列约 **16–17 小时**。

## 5. 遗留

1. **rf 未跑**（4/14 边缘格），全部含 rf 读数标 `pending_canonical_win4070`；
   既有 canonical 口径的 4/14 封顶本身含 rf，故本轮 2/14 与 4/14 **不是同一分母**，
   同分母可比的是本地同跑口径：ProSST 2 vs 最佳 esmc-600m 3（10 格可评）。
2. **`joint_prosst2048` 变体未做**：需 92 条等位级折叠（约 16–17 h m3 CPU canonical），
   或接受 3×15 档（约 5.7 h）但需先决定是否承认该档结构。
3. **本臂结构为降档 CPU 折叠**；GPU 空出后应以 canonical 10×50 MPS 重折 9 条 ref 复核补活计数。
4. **`scripts/23_prosst_score.py` 的 untied-head 缺陷未修**（见 §3.1），既有 ProSST 产物待复核。
5. 结构 token 与本臂的因果解释未做：未检验补活格是否真的由结构敏感位点驱动
   （需要 per-position token/ΔLLR 归因，本轮未做）。

## 6. 产物

| 文件 | sha256 前 16 |
|---|---|
| `scripts/zs_11_fold_prosst_structures.py` | `aae9eb0a5b056ac6` |
| `scripts/zs_12_prosst_allele_scores.py` | `39e5738349367b2c` |
| `scripts/zs_12b_fold_sampling_calibration.py` | `bfaa59798840bbe9` |
| `results/zs_rescue_prosst/structures/{9 refs}.pdb` + `summary.csv` | ledger `3c399c549fa1f4db` |
| `results/zs_rescue_prosst/sst_tokens/*.json`（9） | 按 pdb_sha256 失效 |
| `results/zs_rescue_prosst/scores/allele_score_indep_prosst2048.csv` | `95db239a0772aa5b` |
| `results/zs_rescue_prosst/scores/indep_prosst2048_mutations.csv` | 见 sidecar |
| `results/zs_rescue_prosst/prosst_allele_scores.provenance.json` | 含 `lm_head`/`sampling_note` |
| `results/zs_rescue_prosst/fold_sampling_calibration.{json,md}` | `921ab99511c83790` |
| `results/zs_rescue_prosst/paired_delta.csv`（624 行，480 OK） | `d5e02f8bd54a696b` |
| `results/zs_rescue_prosst/{profile_cells,profile_strata}.csv` | 见 sidecar |
| `results/zs_rescue_prosst/provenance.json` / `zs_rescue_prosst_eval.md` | 见 sidecar |

除上述新文件外未触碰任何既有产物；未做 git commit/push；未写 `experiments/LOG.md`。
