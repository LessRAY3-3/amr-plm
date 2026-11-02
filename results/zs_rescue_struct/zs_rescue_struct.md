# 研究 D4：换信息源——结构/机制类打分 × family 救援评测（zs_rescue_struct）

> **canonical 对账（2026-11-02）**：本文件数字为 **m4 本地代跑原值**（含 rf 跨机漂移），逐字未改写；win4070 canonical 复跑读数见 `results/zs_rescue_struct_canonical/`，逐格差异见 `results/rf_canonical_v20261102/diff_*.csv`。

- 任务：D2 已证"换边际估计"在 14 边缘格封顶 4/14（`indep_esmc-600m`）；本任务换**信息源**（结构/机制先验），重跑 `scripts/zs_09_rescue_scheme_eval.py` 同款四路评测。
- 执行机：m4air 本机（provenance `machine=localhost`，python 3.12.14）；**win4070/m3 ssh 断连**，评测本地跑，**rf 标注 "pending canonical (win4070)"**。
- 切分：family（frozen，labels sha `38a5a4f6ea59016c…`）；物种 Escherichia coli；seeds 42/43/44；grouped paired bootstrap B=10,000（seed 42，单位 genome_id）；质量闸 presence/embedding vs 研究 A canonical（容差 ±1e-3）**16/16 + 16/16 全过**；D1 一致性闸（`joint_esmc-6b` vs `results/zs_rescue/paired_delta.csv`）**10 个已评测边缘格 worst abs diff 9.5e-17 ≤ 1e-6，通过**。
- 红线遵守：不 git commit/push；不改既有数字（D1/D2/canonical 产物全部只读）；fail-closed；`tests/test_ci_hygiene.py` 未动；`experiments/LOG.md` 未写。

## 1. 现成结构类分数盘点（family 折 92 等位覆盖 = 0）

needed 集 = `results/zs_rescue/needed_alleles.csv`（92 等位：SHV 55 / TEM 24 / CTX-M 13，family 折 train∪test 携带池，sha sidecar 校验通过）。

| 现成产物 | 内容 | ∩ 92 等位 |
|---|---|---|
| `results/prosst_kpc_panel/scores.csv`（ProSST-2048） | 235 个 KPC 临床面板变体（233 ok / 2 error） | **0** |
| `results/prosst_design_check/` | KPC-2 + 3 个设计变体（S181T/W164Y/D175K） | **0** |
| `results/g3b_kpc2/prosst-2048__kpc2_full_scan.csv` | KPC-2 单突变全扫（G3b 口径） | **0** |
| `results/esm3_design/recheck_*.csv` | KPC 设计线 13 个突变的 600m/6B 复核（非等位分） | **0** |
| `results/boltz2_kpc_case/` | 仅 `msa/` + 复核笔记（summary.csv 在 m3，未回填） | **0** |
| `results/structures_kpc_panel/` | 235 个 KPC PDB（唯一本地结构库） | **0** |

**结论：无任何现成结构类分数覆盖 family 折等位；结构臂必须补算。**

### ProSST 批量补算可行性（查 `scripts/23_prosst_score.py` 契约）

- **权重在 m4**：`~/.cache/huggingface/hub/models--AI4Protein--ProSST-2048` 存在（`local_files_only=True` 链路可用）；代码 `third_party/ProSST` ✓；专用环境 `.venv-prosst`（torch 2.14.1 / transformers 5.20.0）✓。
- **卡点是结构**：ProSST 每等位打分需要该等位自身的 PDB → GVP 量化 token（`23_prosst_score.py` 链）；92 等位一个 PDB 都没有，需先折叠。m4 无任何折叠后端（`esm`/`boltz`/`esmfold` 均未安装、无权重缓存）；m3 的折叠环境（design-check 记录的 "m3 · amr env"）与 win4070 均 **ssh 断连**。
- **判定（fail-closed）**：`indep_prosst2048` 臂挂起，待远端恢复后补算（m3 折叠 92 条 → `.venv-prosst` 打分 → 本表接入 zs_09）。m4 CPU 硬凑 ESMFold 92 条不在 2 小时预算内，不冒进。
- **ESM3-style**：本机无 `esm` 包、无 ESM3-sm-open 权重 → 同样挂起待远端。
- 以上两条已写入 `struct_allele_scores.provenance.json` 的 `blocked_arms`，不隐瞒。

## 2. 新特征臂（本地可做的三条，纯注释/实验先验、零训练、不见测试标签）

生成器：`scripts/zs_10_struct_allele_scores.py`（新增；fail-closed：needed sidecar/92 行/序列存在/sub 位点与残基断言/Ambler 偏移推导+钉值断言/输出覆盖 92 等位有限值；每表 sha256 sidecar + 合并 provenance）。

**Ambler 偏移（按家族 WT 保守基序推导，三基序一致才通过）**：SXXK→70-73、SDN→130-132、K[ST]G→234-236，再验 S70/S130/E166/K234 四个催化残基——TEM **+2**、SHV **+4**、CTX-M **−3**（均与钉值一致）；KPC-2 交叉验证推得 **+1**，与仓库文档 sequential D178 == Ambler D179（`scripts/14_build_labels.py`）吻合，方法自证通过。

| 条目 | 分数定义 | 非零覆盖（92） | CTX-M（13） |
|---|---|---|---|
| `indep_ambloop` | 每突变权重：距催化锚点 {70,73,130,166,234} ≤3 → 2；Ω-loop 161-179 → 1；否则 0；等位分 = 均值；无突变 → 0 | 24 | 7 |
| `indep_ambdist` | 毋突变 −min\|Ambler−锚点\|（不截断）的均值；无突变 → 0 | 85 | 10 |
| `indep_ctxm14dms` | Judge et al. Commun Biol 2023（doi:10.1038/s42003-023-04422-z）CTX-M-14 活性位点 DMS（17 Ambler 位 × 20 aa × 3 条件）经 Ambler 迁移：位点在板上且 DMS 野生型 == sub 参考残基才计（逐突变 fail-closed）；等位分 = 已覆盖突变 relative_fitness 均值；无覆盖 → 0 | 13 | 3 |

- indel 列不在 `needed.subs`（zs_06 约定：indel 列不打分），注释臂同样不猜。
- 条目名 `indep_` 前缀是 zs_09 的 scheme 分类约束（`joint|indep|gnn|cons|demb|ens`），**不表示 masked-marginal**；真实口径见 method 列与 provenance。
- 表：`results/zs_rescue_struct/scores/allele_score_indep_{ambloop,ambdist,ctxm14dms}.csv` + `.sha256`；`struct_allele_scores.provenance.json`（输入 sha、偏移推导明细、DMS 板位、blocked_arms）。

## 3. 评测执行（zs_09 同款四路，m4 本地）

- 条目 5 个：`indep_ambloop`、`indep_ambdist`、`indep_ctxm14dms`（新）+ `indep_esmc-600m`（D2 4/14 基线，原表只读复用）+ `joint_esmc-6b`（D1 基线，驱动 D1 一致性闸）。
- **模型：logreg + xgb**。rf 未跑：`results/zs_rescue/cross_machine_rf_probe.csv` 显示 m4 RF embedding AUROC 与 canonical 偏差 aztreonam 0.047 / cefotaxime 0.183 / ceftazidime 0.264 ≫ 1e-3，跑则质量闸 fail-closed 必断——按任务要求标注 **"pending canonical (win4070)"**，远端恢复后补跑。
- **本地 14 边缘格中实评 10 格**（logreg 5 + xgb 5；rf 4 格 NA）；canonical 边缘格定义与 14 计数闸未动。
- 跨机一致性抽检：`indep_esmc-600m` 本地 10 格边缘 Δ 与 D2 md 逐格吻合（max |Δ| ≤ 5e-4，即 3 位小数舍入）——logreg/xgb 在 m4 与 win4070 数值一致。
- 产物：`paired_delta.csv` / `profile_cells.csv` / `profile_strata.csv` / `provenance.json`（各带 `.sha256`）+ 自动 `zs_rescue_eval.md` + 本报告。评测 log：`logs/zs_rescue_struct_eval.log`。

## 4. 判读：能否突破 4/14？——**不能（如实）**

补活定义与 D1/D2 相同：边缘格 Δ(emb+zs vs presence) 的 95% CI 下界 > 0。下表 n_rescued 分母 = 本地实评 **10** 格（rf 4 格 pending）。

| entry | 来源 | n_rescued/10 | mean Δ_edge | n_neg_edge | mean Δ_OK(16) | n_pos_OK | n_neg_OK |
|---|---|---|---|---|---|---|---|
| indep_esmc-600m（同跑基线） | D2 最优 | **3** | +0.002 | 2 | +0.090 | 6 | 2 |
| joint_esmc-6b（D1 基线） | D1 | 2 | −0.015 | 1 | +0.076 | 5 | 2 |
| indep_ambloop | **D4 新** | **1** | −0.098 | 2 | +0.082 | 6 | 3 |
| indep_ambdist | **D4 新** | **0** | −0.132 | 3 | +0.049 | 5 | 3 |
| indep_ctxm14dms | **D4 新** | **0** | −0.130 | 3 | +0.036 | 5 | 3 |

（参考口径：D2 canonical 全 14 格 = `indep_esmc-600m` **4/14**；其第 4 格 ceftazidime/rf 本轮 NA。）

### 边缘格明细（✓ CI_lo>0；✗ CI_hi<0；· 不显著；NA = rf pending）

| drug | model | indep_ambloop | indep_ambdist | indep_ctxm14dms | indep_esmc-600m | joint_esmc-6b |
|---|---|---|---|---|---|---|
| aztreonam | logreg | **✓ +0.275** | · −0.163 | · −0.121 | ✓ +0.248 | ✓ +0.283 |
| aztreonam | rf | NA | NA | NA | NA | NA |
| aztreonam | xgb | · −0.158 | ✗ −0.331 | · −0.158 | ✗ −0.242 | · −0.158 |
| cefotaxime | logreg | · −0.059 | · −0.280 | ✗ −0.421 | ✗ −0.317 | ✗ −0.480 |
| cefotaxime | rf | NA | NA | NA | NA | NA |
| cefotaxime | xgb | · −0.084 | · −0.060 | · −0.084 | · −0.060 | · −0.072 |
| ceftazidime | logreg | ✗ −0.350 | ✗ −0.387 | ✗ −0.303 | **✓ +0.176** | · +0.029 |
| ceftazidime | rf | NA | NA | NA | NA | NA |
| ceftriaxone | logreg | · −0.323 | ✗ −0.159 | ✗ −0.199 | · −0.384 | · −0.347 |
| ceftriaxone | rf | NA | NA | NA | NA | NA |
| ceftriaxone | xgb | · +0.010 | · +0.010 | · +0.010 | · +0.010 | · +0.010 |
| ertapenem | xgb | · +0.000 | · +0.000 | · +0.000 | · +0.000 | · +0.000 |
| meropenem | logreg | ✗ −0.293 | · +0.053 | · −0.029 | **✓ +0.585** | ✓ +0.585 |
| meropenem | xgb | · +0.000 | · +0.000 | · +0.000 | · +0.000 | · +0.000 |

### 哪些格受益 / 受损

- **零个新格**：结构/机制臂没有解锁任何 `indep_esmc-600m` 救不活的格。唯一补活（`indep_ambloop` → aztreonam/logreg +0.275）是 D2 里几乎全方案都救活的"易格"。
- **受损明确**：`indep_ambloop` 把 D2 基线救活的 ceftazidime/logreg（✗ −0.350）与 meropenem/logreg（✗ −0.293）打成显著为负；`ctxm14dms`/`ambdist` 也在 ceftazidime/logreg 显著为负。三臂 mean Δ_edge 全为负（−0.10 ~ −0.13），远差于同跑 `indep_esmc-600m`（+0.002）。

### 与 D2 画像是否一致？——一致，且给出了机制解释

- D2 画像：14 边缘格 = **presence 自信错 + 近 WT**（mean_n_mut 0.72–0.97、mean_wt_identity 0.87–0.89、presence_margin 0.41–0.50，本 `profile_cells.csv` 复核相同）。
- 结构/机制臂在本折上**信号过稀**：test 家族 13 个 CTX-M 等位里 ambloop 仅 7 个非零、ctxm14dms 仅 3 个（CTX-M-189/19/191）、ambdist 10 个；多数测试基因组的 zs 四元组 ≈ 0，给不了 presence 自信错的格一个连续的等位严重度梯度。
- D2 中 pLM dllr 能救活的两格（ceftazidime/logreg、meropenem/logreg）恰是注释臂转为显著为负的两格——**"是否落在活性位点/Ω-loop 邻域"的 0/1（或平均距离）先验无法替代逐等位的连续 severity**；二值邻域标记在需要剂量效应的格上只添噪。这与 D2 "近 WT、presence 自信错 → 需要等位级连续分数" 的画像自洽。
- 实验先验臂（Judge DMS）另有一层稀疏：17 位点板只覆盖 13/92 等位、test 家族仅 3 个，且跨家族（SHV/TEM train 侧各仅 5 个等位有覆盖）迁移后判别力不足，n_rescued=0 属如实阴性。

**结论：换信息源（结构邻域注释 / 跨家族 DMS 实验先验）在本 family 折不能突破 4/14；结构类打分的下一个可行增量在 ProSST（需结构折叠，已挂起待远端），不在注释代理。**

## 5. 遗留（远端恢复后）

1. **ProSST 臂**：m3/win4070 恢复后折叠 92 等位（m3 折叠 env）→ `.venv-prosst` + `23_prosst_score.py` 同链打分（权重已在 m4 HF cache，可就地打分、只缺 PDB）→ 生成 `allele_score_indep_prosst2048.csv` 接入 zs_09 复跑。
2. **ESM3-style 臂**：远端 esm 环境 + ESM3-sm-open 权重就绪后评估。
3. **rf 全格**：win4070 上按 canonical 同机复跑本评测（`--models logreg,rf,xgb`），把 10/14 补成 14/14 口径，与 D2 4/14 直接对表。
4. ambloop 窗口（Ω-loop 161-179、halo ±3）与 DMS 条件聚合（本轮 3 条件均值、drug-agnostic）未做敏感性扫描——零训练臂先验固定，未挑口径。
5. `zs_09` 本轮增量参数（`--models/--md-name/--md-title/--task-tag`，默认值行为与 D2 逐字一致）与 `d1_consistency_gate` 的 models 子集化已加测试覆盖（`tests/test_zs10_struct_scores.py` 新增 4 条 subprocess 测试，`.venv-ci` 全绿；`test_ci_hygiene` 白名单未动）。

## 6. 产物与校验

| 文件 | sha256（前 16 位） |
|---|---|
| `results/zs_rescue_struct/paired_delta.csv` | `05f9837e0b54b826…` |
| `results/zs_rescue_struct/provenance.json` | `ae6bfac62effa281…` |
| `results/zs_rescue_struct/struct_allele_scores.provenance.json` | `6573f7819d6161d6…` |
| `scores/allele_score_indep_ambloop.csv` | `e33792cfb62034c8…` |
| `scores/allele_score_indep_ambdist.csv` | `74f19e0aca4677be…` |
| `scores/allele_score_indep_ctxm14dms.csv` | `b52b25623d29aab2…` |

全部 CSV/JSON 均带 `.sha256` sidecar（已逐一校验通过）；`zs_rescue_eval.md` 为 zs_09 自动产物（与 D2 一致不带 sidecar）。未做 git commit（按任务要求）。
