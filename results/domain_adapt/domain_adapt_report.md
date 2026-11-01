# Stage-E3 正式报告：esmc-600m family 折归纳式 AMR 域自适应（train 侧语料 DA）

日期：2026-11-01　执行机：**win4070**（RTX 4070 Laptop 8G，conda `amr`，torch 2.14.1+cu126）
脚本：`experiments/tta_family_adapt.py`（win4070 commit `8dc9d25`，与 E2 同一未跟踪文件、同一管线）
对照基准：E2 转导式 TTA 报告 `results/tta_family/tta_600m_report.md`（同日）

> **设定注记（必随引用）**：本实验为**归纳式（inductive）域自适应**——adaptation 语料仅取
> family 折**训练侧**无标签蛋白等位序列（**零测试侧序列接触**，corpus 构建处 fail-closed 断言），
> 与 E2 的转导式 TTA（消费测试侧无标签序列）语义不同：DA 不接触任何测试分布信息，
> 是"在训练分布内做 AMR 领域 MLM 续训能否把 backbone 推向未见家族"的检验。
> 两臂在同一归纳协议下比较；分类侧仍 3-seed（42/43/44）、grouped paired bootstrap
> **B=10,000**（单位 genome_id）。超参全部为设计值，未对 family 测试标签调参。

## 0. 结论（headline）

**78 序列 train 侧域自适应没有把 TTA 救活。** 主臂（LoRA-MLM **500 步**，train 侧 **78 条
唯一序列**语料，MLM loss **1.203 → 0.019**、确凿学会 MLM）24 个 OK 格中：

- **4 格显著改善**（ΔCI_lo>0）——对比 E2 TTA 的 0 格，DA 确实产生了实质性的双向表示变动；
- 但 **6 格显著恶化**（ΔCI_hi<0），mean Δ = **−0.110**、median Δ = 0.000——**整体净效应仍为负**；
- **两个最强赢格被摧毁**：pip/tazo×logreg **0.959 → 0.366（显著）**、ceftazidime×xgb
  **0.783 → 0.265（显著）**；ertapenem×logreg +0.110 不显著（CI 含 0）。
- 4 个显著正格中仅 **aztreonam×rf（test 25/22 类别均衡）** 是可信的格级正效应
  （Δ=+0.340，且 adapted-vs-presence +0.259 [+0.044,+0.456] 也显著胜过 presence 基线）；
  其余 3 格（amp×xgb 252R/1S、mero×logreg 1R/295S、ceftriaxone×logreg 83R/3S）均为
  **极端类别不平衡格**，AUROC 由极少数基因组排序决定，解读必须带此注记。
- **B 路 3 个 zs 救援格中仅 meropenem×logreg 出现叠加**（DA-vs-presence
  +0.317 [+0.264,+0.374]，但 n_test_R=1）；aztreonam×logreg（DA −0.076 n.s.）与
  ceftazidime×rf（DA +0.032 n.s.）零叠加。
- 与 E2 的机制对照：TTA（12 条测试侧序列、100 步、loss 1.039→0.527）零改善 5 恶化；
  DA（78 条训练侧序列、500 步、loss −98%）4 改善 6 恶化——**语料放大 6.5×、步数 5×、
  MLM 学习深度远超 TTA，仍不产生净救援**。E2 遗留①"语料太小"与 full 臂"容量不足"
  两种解释均不支持：把语料与训练量打开，family 外推仍然失败。

**判定：TTA/DA 假设在 esmc-600m family 折上双双不成立**（E2 = 零/负效应；
E3 = 双向漂移、均值仍负、摧毁赢格）。family 外推的瓶颈不在 MLM 领域适配。

## 1. 运行配置

正式跑 = `--model esmc-600m --corpus-side train --adapt-mode lora --adapt-steps 500
--batch-size 8 --mlm-seed 42 --device cuda --run-name formal600m_da_lora
--out-root results/domain_adapt`（全 (species,drug) × logreg/rf/xgb × seeds
42/43/44 × B=10,000）。对照臂（未适应 backbone）与 E2 完全同一内建协议：
同进程先行嵌入，无需另跑。

- **语料（as-built，非预估）**：family 折 train 侧 **78 条唯一蛋白序列**
  （4022 行等位记录 / 79 唯一 train 等位 id 去重后 78 唯一序列；任务预估"数百条"不成立，照实报），
  **TEM 24 + SHV 54**，覆盖 3852 个 train 基因组；L=286–299；
  `corpus_subsampled=false`（无二次抽样）；语料序列组合 sha256 `c005ccb5…149efa`。
  注意：family 折 train 侧即非-CTX-M 家族（纯 TEM/SHV vs 纯 CTX-M 政策），语料与测试
  家族天然不同源——这正是归纳式 DA 的设定（家族外推救援），不是泄漏。
- LoRA 可训练参数 **663,552**（与 E2 相同：36 层 out_proj × 2 × r8 × d1152）；
  lr 1e-4、mask 0.15、AdamW wd 0.01、constant LR（全为设计值）。
- **MLM loss 1.203 → 0.019**（500 步，min 0.0049 @ step 466；前 100 步均值 0.919 →
  末 50 步均值 0.038；adapt wall 124.5 s）——**远深于 E2 TTA 的 1.039→0.527**，
  "没学会 MLM"不是本臂失败模式。
- 墙钟：全程 ≈ 4 min（模型加载 1.1 s；control 嵌入 354 等位 ×2 臂各 ≈ 5 s；
  eval ≈ 1.5 min）。
- 输入契约 fail-closed 逐次重验：labels sha `38a5a4f6…ffa2e`、split npz sha
  `8dc1dee2…03ac`（`data/processed/splits/family.npz`）、FASTA sha
  `27fcb06e…2026`、variants sha `9b41d28d…c3ce`——与 E2 及 m4 逐字节一致。
- provenance：`experiment=tta_family_adapt (stage-E3 inductive domain adaptation)`，
  `corpus_side=train`，`split=family`，git_commit `8dc9d25`，provenance sha256
  **`fb1edab58310…59f76`**（与运行日志尾行一致，已复核）。

## 2. 防泄漏复核（逐项重验，全部通过）

| 检查项 | 值 | 判定 |
|---|---|---|
| `corpus.json.sir_column_read` | **false** | ✅ 适应阶段零标签读取 |
| train/test 等位 id 交集 `n_allele_ids_shared_across_sides` | **0** | ✅ |
| train/test 序列交集 `n_sequences_shared_with_opposite_side` | **0** | ✅（运行日志 `[data] … shared_test_seqs=0` 一致） |
| opposite（test 侧）唯一序列 / 等位 id | 12 / 13 | 与 E2 语料规模吻合（对照用） |
| `provenance.anti_leakage.adaptation_uses_labels` | false | ✅ |
| `provenance.anti_leakage.sir_read_scope` | eval phase only（train fit + test scoring） | ✅ |
| `build_adaptation_corpus` 签名 | 接受 genome-id 集合，不接收 labels frame | ✅ 结构级保证（同 E2） |
| presence 特征逐 cell 只 fit 一次、跨两臂复用 | 是（`control_arm_note` 记录） | 适应不可能改变 presence 侧 |

**管线交叉验证**：本跑 control 臂 AUROC 与 E2 `formal600m_lora` 24 个 OK 格
**逐一精确一致**（max |Δ| = 0.0；presence 臂亦逐格一致）——同一评测内核、同一冻结数据，
两跑对照臂可互换引用。

## 3. 主读数：AUROC(adapted) − AUROC(control)，DA-LoRA-500 主臂（family 折，E. coli 24 OK 格）

Δ 与 95% CI = genome_id 级 grouped paired bootstrap（B=10,000，seed 42）。
E2 列 = 同格 TTA（测试侧 12 序列语料、100 步）Δ，供逐格对照。

| drug | model | n_test (R/S) | ctrl | DA adapt | ΔDA [95% CI] | ΔTTA(E2) [95% CI] |
|---|---|---|---|---|---|---|
| ampicillin | logreg | 253 (252/1) | 0.129 | 0.133 | +0.004 [+0.000, +0.012] | +0.000 [+0.000, +0.000] |
| ampicillin | rf | 253 (252/1) | 0.256 | 0.256 | +0.000 [+0.000, +0.000] | −0.127 [−0.168, −0.087] |
| ampicillin | xgb | 253 (252/1) | 0.500 | 0.556 | **+0.056 [+0.036, +0.075]** | −0.308 [−0.337, −0.278] |
| aztreonam | logreg | 47 (25/22) | 0.364 | 0.287 | −0.076 [−0.224, +0.060] | +0.000 [+0.000, +0.000] |
| aztreonam | rf | 47 (25/22) | 0.405 | 0.745 | **+0.340 [+0.087, +0.590]** | −0.153 [−0.353, +0.040] |
| aztreonam | xgb | 47 (25/22) | 0.402 | 0.302 | −0.100 [−0.236, +0.023] | −0.068 [−0.224, +0.080] |
| cefotaxime | logreg | 304 (298/6) | 0.419 | 0.340 | −0.079 [−0.378, +0.168] | −0.001 [−0.005, +0.000] |
| cefotaxime | rf | 304 (298/6) | 0.627 | 0.393 | −0.234 [−0.631, +0.241] | −0.016 [−0.353, +0.308] |
| cefotaxime | xgb | 304 (298/6) | 0.628 | 0.346 | −0.282 [−0.678, +0.198] | −0.148 [−0.495, +0.038] |
| ceftazidime | logreg | 275 (169/106) | 0.353 | 0.266 | **−0.087 [−0.129, −0.049]** | +0.005 [−0.006, +0.024] |
| ceftazidime | rf | 275 (169/106) | 0.326 | 0.358 | +0.032 [−0.011, +0.076] | −0.012 [−0.067, +0.045] |
| ceftazidime | xgb | 275 (169/106) | 0.783 | 0.265 | **−0.518 [−0.622, −0.411]** | −0.544 [−0.645, −0.438] |
| ceftriaxone | logreg | 86 (83/3) | 0.528 | 0.604 | **+0.076 [+0.030, +0.131]** | −0.008 [−0.035, +0.000] |
| ceftriaxone | rf | 86 (83/3) | 0.604 | 0.633 | +0.028 [+0.000, +0.071] | −0.169 [−0.548, +0.471] |
| ceftriaxone | xgb | 86 (83/3) | 0.500 | 0.500 | +0.000 [+0.000, +0.000] | +0.000 [+0.000, +0.000] |
| ertapenem | logreg | 75 (2/73) | 0.753 | 0.863 | +0.110 [−0.123, +0.375] | +0.000 [+0.000, +0.000] |
| ertapenem | rf | 75 (2/73) | 0.719 | 0.753 | +0.034 [+0.000, +0.095] | +0.034 [+0.000, +0.095] |
| ertapenem | xgb | 75 (2/73) | 0.500 | 0.500 | +0.000 [+0.000, +0.000] | +0.000 [+0.000, +0.000] |
| meropenem | logreg | 296 (1/295) | 0.324 | 0.673 | **+0.349 [+0.251, +0.449]** | +0.000 [+0.000, +0.000] |
| meropenem | rf | 296 (1/295) | 0.653 | 0.083 | **−0.569 [−0.631, −0.507]** | −0.325 [−0.424, −0.227] |
| meropenem | xgb | 296 (1/295) | 0.500 | 0.500 | +0.000 [+0.000, +0.000] | +0.000 [+0.000, +0.000] |
| piperacillin/tazobactam | logreg | 302 (2/300) | 0.959 | 0.366 | **−0.593 [−0.649, −0.538]** | +0.000 [+0.000, +0.000] |
| piperacillin/tazobactam | rf | 302 (2/300) | 0.757 | 0.242 | **−0.515 [−0.864, −0.117]** | −0.235 [−0.512, +0.007] |
| piperacillin/tazobactam | xgb | 302 (2/300) | 0.918 | 0.303 | **−0.615 [−0.743, −0.468]** | −0.245 [−0.295, −0.198] |

（另 12 格 K. pneumoniae `SINGLE_CLASS_TEST`、24 格 `UNAVAILABLE_CLASS_COUNTS`，
NaN 双臂同时记入 `summary.csv`/`paired_delta.csv`——归因见 §6。）

**分布对照（24 OK 格）**：

| 口径 | 显著正 (ΔCI_lo>0) | 显著负 (ΔCI_hi<0) | Δ 精确为 0 | mean Δ | median Δ |
|---|---|---|---|---|---|
| **E3 DA（train 78 序列, 500 步）** | **4** | **6** | 4 | **−0.110** | 0.000 |
| E2 TTA（test 12 序列, 100 步） | 0 | 5 | 8 | −0.097 | −0.010 |

**读法**：DA 相对 TTA 打破了"8 格 Δ 精确为 0、排序完全不变"的麻木状态（TTA 下
logreg 几乎全体不动；DA 下 logreg 也动了），且产生了 4 个显著正格——但代价是
6 个显著负格与更低的 mean。**格级双向翻转 6 处**（amp×xgb −0.31→+0.06、
aztreonam×rf −0.15→+0.34、ceftazidime×logreg +0.005→−0.087、ceftazidime×rf
−0.012→+0.032、ceftriaxone×logreg −0.008→+0.076、ceftriaxone×rf −0.169→+0.028），
呈"适应噪声重排"而非"系统性向好"。

**预注册赢格**：pip/tazo×logreg Δ=**−0.593（显著摧毁）**；ceftazidime×xgb
Δ=**−0.518（显著摧毁，与 TTA 幅度相当）**；ertapenem×logreg Δ=+0.110
[−0.123,+0.375] 不显著。**DA 未保住任何赢格。**

## 4. 与 B 路 CTX-M 救援格对照（zs_rescue，zs=esmc-6b 主口径）

B 路补活 3 格（E2 报告 §4：aztreonam×logreg、ceftazidime×rf、meropenem×logreg）
在 DA 下的表现：

| drug | model | B: zs vs pres（E2） | B 补活? | DA: Δadapt−ctrl [95% CI] | DA: adapted−presence [95% CI] | DA 叠加? |
|---|---|---|---|---|---|---|
| aztreonam | logreg | +0.283 [+0.076, +0.475] | 是 | −0.076 [−0.224, +0.060] | −0.197 [−0.381, +0.000] | 否 |
| ceftazidime | rf | +0.257 [+0.165, +0.348] | 是 | +0.032 [−0.011, +0.076] | −0.210 [−0.321, −0.096] | 否 |
| meropenem | logreg | +0.585 [+0.530, +0.641] | 是 | **+0.349 [+0.251, +0.449]** | **+0.317 [+0.264, +0.374]** | **是（注：n_R=1）** |

**3 个 B 路救援格中仅 meropenem×logreg 出现 DA 叠加**（DA 嵌入显著胜过 presence，
也显著胜过 control）——但该格 test 仅 1 个 R 基因组，AUROC 完全由这一个基因组的
排序位置决定，**不得外推为"DA 与 zs 双救援成立"**。aztreonam×logreg 与
ceftazidime×rf 上 DA 无叠加（后者 DA 嵌入显著劣于 presence）。
反向注记：aztreonam×rf（B 路未补活格）是 DA 下唯一 test 均衡的显著正格——
DA 与 zs 两条路线的格级命中**互不重合**，进一步说明各自捕捉的是表示扰动而非稳定信号。

## 5. era-matched 折

本次正式跑**未包含** `family_era_matched` 切分（summary/paired_delta 全部
`split=family`，180/60 行）。`--split family_era_matched` 管线已实现且测试覆盖，
但 win4070 正式跑只发了 family 折——era-matched 折 DA 留作后续（见 §8）。

## 6. NaN 格归因（已查实，结构性、非 OOF_FAILED）

`control=nan adapted=nan` 全部 36 格与 E2 **同构**，均为评测协议在该格无法构成
二分类任务（两臂同时 nan，同一进程同一 bootstrap；不存在"一臂失败"）：

| 类别 | 格数 | 归因 |
|---|---|---|
| K. pneumoniae `SINGLE_CLASS_TEST` | 12（amp/CAZ/CTX/mero × 3 模型） | family 折 Kp test 侧 **n_test=1 且单类全 R**（如 Kp/meropenem×xgb：1R/0S）——AUROC 数学上未定义。**这就是任务所述 Kp/meropenem nan 的原因：单类，不是 OOF_FAILED。** |
| K. pneumoniae `UNAVAILABLE_CLASS_COUNTS` | 15（aztreonam/cefotaxime/ertapenem/imipenem/pip-tazo × 3） | Kp test 侧 **n_test=0**（family 政策下 Kp 几乎无留出基因组） |
| Escherichia coli `UNAVAILABLE_CLASS_COUNTS` | 9（cefpodoxime/ceftazidime-avibactam/imipenem × 3） | **train 侧单类或零类**：cefpodoxime n_train=0；ceftaz-avi n_train_R=0（test 0R/5S）；imipenem n_train_R=0（test 2R/50S）——train fit 无法进行 |

与 E2 报告"12 格 SINGLE_CLASS_TEST / 24 格 UNAVAILABLE_CLASS_COUNTS"逐格一致
（对照臂 AUROC 逐格同为 nan）。阴性照实记录，不删行、不改状态码。

## 7. 产物与校验

- `results/domain_adapt/formal600m_da_lora/`（win4070 生成，已 rsync 回 m4）：
  `summary.csv`（180 行，sha `19b34528…921dd`）、`paired_delta.csv`（60 行，
  sha `a0cbef33…79ebe`）、`provenance.json`（sha **`fb1edab58310…59f76`**）、
  `adapt_meta.json`（500 步 loss 曲线/超参/LoRA target 清单）、`corpus.fa`、
  `corpus.json`、双臂嵌入缓存 `allele_embeddings_{control,adapted}.npz`
  （354×1152 float32）、运行日志副本 `domain_adapt_formal600m_da_lora.log`；
  **每个文件均带 `.sha256` sidecar**（basename 格式，与 E2 惯例一致；
  sidecar 为本次分析补齐并已同步回 win4070）。
- provenance 内嵌的 summary/paired_delta sha256 与落盘文件**逐一复核一致**
  （`19b34528…` / `a0cbef33…`）；provenance 总 sha 与日志尾行
  `[done] … sha256=fb1edab58310` 一致。
- win4070 原始日志：`~/amr-plm/logs/domain_adapt_formal600m_da_lora.log`；
  远端冒烟 `results/domain_adapt/smoke_da_lora/` 保留，引用必须标注
  "smoke, not results"。
- 嵌入缓存 npz 与 corpus 未在 provenance 内嵌文件级 sha（与 E2 同一 provenance
  布局）；由 sidecar 覆盖校验。

## 8. 遗留 / 后续

1. **era-matched 折 DA 未跑**：`--split family_era_matched`（语料将取 era-matched
   切分 train 侧）是一行 CLI 的事，但本次正式跑范围只有 family 折；如需收口
   E3 全折，需另发 win4070 单卡串行跑（本次未启动，不虚报覆盖）。
2. **DA 与 zs 的正交叠加未测**：meropenem×logreg 的"叠加"只是各自 vs presence
   均显著的并排证据，`embedding_adapted+zs vs presence` 的直接 ΔCI 未算；
   鉴于 3 格中 1 格且 n_R=1，优先级低。
3. **6B 正式跑仍未启动**（`allow_6b=false`；红线同 E2 遗留①）。基于 600M 上
   TTA+DA 双阴性，优先级维持下调。
4. 单 mlm-seed（42）：DA 下 4 格 Δ 精确为 0、6 格显著负的分化大于 TTA 的麻木态，
   但净效应为负且赢格摧毁是数量级级别的效应，补多 seed 不改变结论，不做。
5. 本次按任务约定**未写** `experiments/LOG.md`——由主会话按 LOG 约定补记
   （headline：DA 4/24 显著正但 mean −0.110、6 显著负、双赢格摧毁、
   没救活 TTA、B 路 3 格仅 1 格 n.s. 外叠加）。
