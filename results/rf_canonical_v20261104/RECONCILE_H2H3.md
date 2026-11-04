# H2/H3 rf canonical 补跑 · 对账报告（RECONCILE_H2H3）

- 批次：`rf_canonical_v20261104`（canonical 机 = win4070，Ubuntu 24.04 + conda env `amr`，
  python 3.12.15 / numpy 2.5.3 / sklearn 1.9.1 / pandas 3.0.6 / xgboost 3.4.1）
- 生成：2026-11-04（m4air），**v2（定稿）**。v1 写于 win4070 失联期间（H3 attempt3 结局仅
  记为"不可确证"），原样保留为 `RECONCILE_H2H3.v1.md`（含 sidecar）；主机恢复后读回远端
  `status/` 与完整日志，**attempt3 终态确证为 FAILED rc=1**，故本版改写 §0/§3.2/§4/§6 的
  相关判读（读数以本版为准，v1 相应句子被本版推翻的地方已在 §4 明示）。
- 机器可读读数：`reconcile_summary.json`；逐格差异：`diff_H2_*`（H3 canonical 未产出，
  八个 track 记 `canonical missing`）；显著性翻转：`verdict_flips_H2_*`（三文件全空）;
  分模型汇总：`H2_diff_by_model.csv`；臂判定读数：`H2_criterion_readout.json`；
  执行状态镜像：`status/`（残档）+ `status/win4070_final/`（远端权威终态，2026-11-04 取回）；
  改标权威清单：`ANNOTATION_MANIFEST.json`；H3 日志全量证据：`logs/rf_canonical_20261104/win4070_final/`
- 复算方式（幂等）：`bash logs/rf_canonical_20261104/tools/deliver.sh`
  → `tools/reconcile_h2h3.py`（由 deliver.sh 调用）→ `tools/annotate_h2h3.py --apply`
- 交付校验：H2 canonical 5 个数据件 + 5 个 sidecar 双机 sha256 逐一相同；远端 12 件
  status/日志证据双机 sha256 逐一相同（§7）。
- 红线执行：**未做 git commit/push**；**未写 `experiments/LOG.md`**；
  **未改任何容差/判据定义/既有数字**；m4 本地代跑读数逐字保留只插指针；
  canonical 树只改机器/状态标签；旧产物未覆盖（canonical 全部写入 `*_canonical` 新目录）。

## 0. 一句话结论

- **H2（rescue_law_generalization，era 匹配非-bla 五臂泛化 + bla 三对照臂）：win4070 canonical
  一次跑成（DONE rc=0，89 s）。90 个 paired-delta 格中仅 2 格移动且全是 rf（logreg/xgb 零漂移），
  显著性判据翻转 0；八臂 `verdicts_primary` 与 15 条 `verdicts_all` 两字典 m4 vs canonical 全等；
  headline 格（amg×K. pneumoniae×tobramycin）三模型读数逐字节相同。结论不动：唯一泛化成功的
  新臂仍是 aac(3)-IIe（replicated），sul1/dfrA14/sul2/qnrS1 四臂仍 not_replicated。**
- **H3（router_deployment replay）：blocked，canonical 未产出（fail-closed）。** win4070 上三次
  尝试**全部 FAILED rc=1，均在写文件前被闸拦下、零产物**：attempt1/2（多线程 BLAS，闸读数逐字相同）
  卡在 `artifact_match` 闸（logreg lbfgs 双 basin，max|Δ|=9.49e-4 > tol 1e-9）；attempt3
  （`OMP/OPENBLAS/MKL_NUM_THREADS=1`）**换了另一道闸**：`artifact_match` 精确通过（max|Δ|=0.0），
  但 `drift` 闸失败（logreg 0.335956 vs 参考 0.335040，max|Δ|=9.16e-4 > tol 1e-6）。
  即两种线程配置都不能同时满足"同机两相自一致"与"对上 m4/canonical B4a 参考"。
  `results/router_deployment/` 维持 `pending_canonical_win4070` 原标，改标只插 MISSING 指针。
  **rf/xgb 与阻塞无关**：三次尝试中 rf/xgb 在两道闸里都通过（闸的失败格始终只有 logreg 一格）；
  m4 已知的 Ec/ceftazidime rf 5.97e-3 跨机偏差在 4070 上 ≤1e-6 归零。卡点纯粹是 logreg
  （lbfgs 解随 BLAS 线程数在两个 basin 间切换），不在本批 rf/xgb 的数值层面。

## 1. 执行记录

### 1.1 H2：一次 DONE

| 步骤 | 起止（UTC） | 终态 | 产物 |
|---|---|---|---|
| `H2` `rescue_law_generalization_eval --models logreg,rf,xgb` → `results/rescue_law_generalization_canonical/` | 2026-11-03T22:41:44Z → 22:43:13Z（89 s） | **DONE rc=0** | 6 件 + 6 sidecar（`cross_domain_replication.csv`、`era_matching_quality_nonbla.csv`、`novelty_census_nonbla.json`、`paired_delta_nonbla.csv/.json`、`provenance_generalization.json`） |

前置同步（均有 sha 抽检实据）：远端仓库 HEAD 至 3805f0f 后 rsync `scripts/36–40` 与两个实验脚本；
H2 冻结输入（splits/、embeddings/ ~150 M、labels、inventory、cross_check、feasibility、provenance_38）
rsync 到远端同名目录，双机 byte-identical；远端 `--self-check` 通过后才点火。
库版本双机一致（numpy 2.5.3 / sklearn 1.9.1 / pandas 3.0.6 / xgboost 3.4.1；
python 3.12.14 vs 3.12.15；差异 = BLAS：m4 Accelerate vs 4070 OpenBLAS）。
臂判定（logreg 主口径，`H2.log`）与 m4 逐字一致：bla 对照 family 7 OK/2 flips/1 credible、
shv 9/2/2、tem 9/2/2 全 replicated；sul2 5/1/0、sul1 2/0/0、dfra14 3/0/0、
amg 3/2/1 → **replicated**、fq 4/1/0。

### 1.2 H3：lane C 同机锚点链树，三次尝试（详见 §4）

设计（沿用 2026-11-02 lane C 先例，不改容差/判据）：`router_deployment_replay` 的
`local_m4_B4a` 1e-6 同机复现槽喂 win4070 自己的 `early_warning_canonical/paired_delta_early_warning.csv`
（B4a canonical 表，复制进隔离链树 `~/rf_chain/router_root/amr-plm` 的 local 槽位；披露同步写入
本段、canonical provenance `same_box_local_slot_anchor` 与 §5 的 canonical 状态块），
bundle 由 win4070 在链树内重新拟合；被取代的 m4 本地 B4a 原值仍在 `results/early_warning/`，
其与 canonical 的逐格差异见 `results/rf_canonical_v20261102/`。attempt1/2 的旧链树保留为
`~/rf_chain/router_root.old.<TS>`（其中 bundle 未交付；attempt3 的链树 `router_root` 亦未交付，
其 bundle 只作闸诊断留证）。

终态（2026-11-04 从 `status/win4070_final/H3.status` 与 `H3.threads1.log` 读回）：三次尝试
全部 **FAILED rc=1**，`S_STATE="FAILED"`，最后一次 `2026-11-03T23:02:00Z → 23:06:43Z`（283 s），
fail-closed 零产物。§4 给出逐次读数。

## 2. H2 逐格对账（m4 本地代跑 vs win4070 canonical）

### 2.1 差异分层：按模型

| 模型 | 移动格数 | 移动数值数 | max\|Δ\| | 判定 |
|---|---|---|---|---|
| logreg | **0** | 0 | — | 逐字节复现（含被引用的 bla 对照行） |
| **rf** | **2** | 8 | 0.5269 | 全部 non-bla 新臂，两格均 ns→ns |
| xgb | **0** | 0 | — | 逐字节复现 |

（表源 `H2_diff_by_model.csv`；`paired_delta_nonbla.csv` 90 行与 `cross_domain_replication.csv`
288 行的 melt 视图给出同一 2 格的同一 8 个数值；`era_matching_quality_nonbla.csv` 5 行与
`novelty_census_nonbla.json` 两侧 sha256 相同（a82f4f52…、832a5e3e…）——字节一致。
availability_changes=0，rowset_issues=0。）

### 2.2 移动的两格明细（均在 `sul_dfr_era_matched_*` × E. coli × trimethoprim/sulfamethoxazole）

**格 1：`sul_dfr_era_matched_dfra14`（n_test=20，14R/6S）** —— 唯一实质移动：

| 字段 | m4 | canonical | Δ |
|---|---|---|---|
| `auroc_embedding` | 0.666667 | 0.333333 | −0.333333 |
| `delta_auroc` | +0.297619 | −0.035714 | −0.333333 |
| `delta_ci_lo` | −0.156250 | −0.245098 | −0.088848 |
| `delta_ci_hi` | +0.678571 | +0.151697 | −0.526874 |

`auroc_presence`（0.369048）不变；AUROC 0.666667→0.333333 = 恰 12/18 rank-pair 反转，
n_test=20 的 rf 在此小格对数值噪声极端敏感。**两树该格均 CI 过零（ns），无判据翻转**；
canonical 读数（Δ≈−0.04）修正了 m4 本地 rf 在此格的假正倾向——该格 logreg 本就 sig−，
rf 的 m4 值 +0.298 是孤立噪声点，canonical 把它拉回与 logreg/xgb 一致的负方向。

**格 2：`sul_dfr_era_matched_sul2`** —— 微幅数值噪声：最大移动 5.63e-4
（`delta_ci_hi` 0.290116→0.289553 等 4 个字段），两树均 ns，无判据影响。

### 2.3 臂级判据与 headline 格（`H2_criterion_readout.json`）

- `verdicts_primary`（8 臂）与 `verdicts_all`（15 条 split×model）两字典 **m4 vs canonical 全等**。
- **headline 格 `amg_era_matched_aac-3-iie | Klebsiella pneumoniae | tobramycin`**：
  三模型读数逐字节相同 —— logreg Δ=+0.133723 CI[0.020088, 0.242211]（sig+）；
  rf Δ=−0.086985 CI[−0.194654, 0.024843]；xgb Δ=+0.064103 CI[−0.048690, 0.178143]。
- logreg 负 CI 格计数：两树同为 6（fq 3 / dfra14 2 / sul1 1）。
- `verdict_flips_*` 三个文件全空：**H2 显著性类别翻转 = 0**。

## 3. H3 读数与对账

### 3.1 m4 本地代跑既有读数（canonical 未产出前的唯一版本）

- `headline_checks.csv`（m4 run）六行：`local_m4_B4a` 两行 max|Δ|≤5.6e-17（同机复现，tol 1e-6，PASS）；
  `canonical_win4070_B4a` logreg/xgb embedding max|Δ|=9.4941e-4（tol 0.002 内 PASS）；
  **`canonical_win4070_B4a_pending_canonical_win4070` rf embedding max|Δ|=5.9677e-3 → FAIL(1 格)**
  （非致命披露行）：`early_warning / Escherichia coli / ceftazidime / rf` 本跑 0.8835955513359555
  vs canonical B4a 参考 0.8776278312762783。presence 行 rf max|Δ|=2.8e-17 PASS。
- 命中率表（`hit_rates_aggregate.csv`，m4）：route vs presence 关键行 ——
  logreg all_cells route_recall 0.301/precision 0.996；rf 0.773/0.872；xgb 0.301/0.991；
  reportable_trusted 口径 route_trigger_rate logreg 0 / rf 0.775 / xgb 0.002。
- a41 canonical 判据单行（m4）：`family_rescue_total=10, fail_closed=7, sig_regression=1, default_no_oof=6`。

### 3.2 canonical 逐格对账

**未执行**：canonical 未产出（三次尝试全部 fail-closed，§4），`reconcile_summary.json` 中 H3
八个 track（router_replay_metrics、paired_delta_replay、routing_params_replay、hit_rates、
hit_rates_by_year、hit_rates_aggregate、headline_checks、a41 单行）全部记
`canonical missing`，无逐格对账与翻转检查可做。§4 的闸读数给出本批对 H3 唯一可得的
间接结论，且是模型可分的：**rf/xgb 两道闸全过（含 m4 已知 5.97e-3 rf 漂移格在 ≤1e-6 下
归零），唯一过不了的是 logreg**——H3 的 canonical 化在 rf/xgb 层面数值可达，阻塞在 logreg
的求解器路径，不在 rf/xgb 的数字。

## 4. H3 三次尝试与两道闸诊断

三次尝试**全部 FAILED rc=1、零产物**，但失败的两道闸在 attempt3 上发生了互换（这正是
threads1 诊断的价值：它证明"两相自一致"与"对上 m4 参考"在 win4070 上互相排斥）：

| 尝试 | BLAS 线程 | `drift` 闸（tol 1e-6，对 m4 B4a 参考） | `artifact_match` 闸（tol 1e-9，同机两相） | 结局 |
|---|---|---|---|---|
| attempt1 | 默认（多线程） | **failures=0**（失败清单为空） | **FAILED** max\|Δ\|=9.4941e-4 | rc=1，未写产物 |
| attempt2 | 默认（多线程） | **failures=0** | **FAILED** max\|Δ\|=9.4941e-4（与 attempt1 逐位相同） | rc=1，未写产物 |
| attempt3 | `OMP/OPENBLAS/MKL_NUM_THREADS=1` | **FAILED** max\|Δ\|=9.1550e-4（1 格） | **ok** max\|Δ\|=0.0（15 格全过） | rc=1，未写产物 |

逐字读数（`logs/rf_canonical_20261104/win4070_final/` 全量日志）：

```
# attempt1/2（H3.prev.*.log；两文件 md5 不同：f6ab92ed…（T225445Z）/ 4590cb4d…（T230200Z）；
#           仅 3 行耗时行不同：179s|176s、129.0s|126.2s、315s|310s，闸读数行逐字相同）
gates: drift failures=0 artifact_match=FAILED (max|diff|=9.49e-04)
problems: Escherichia coli/ceftazidime/logreg: artifact=0.243150684932 canonical=0.242201274922

# attempt3（H3.log = H3.threads1.log，md5 相同，日志完整、非截断）
gates: drift failures=1 artifact_match=ok (max|diff|=0.00e+00)
failures: Escherichia coli/ceftazidime/logreg: auroc_embedding_run=0.33595551335955515
          auroc_embedding_ref=0.3350400108504001   (max_abs_diff=9.1550e-4, n_compared=18)
```

三点判读（只读，不改容差/判据）：

1. **失败的永远只有 logreg 一格**（`Escherichia coli / ceftazidime`）。三次尝试里
   `drift` 18 格的失败集合与 `artifact_match` 15 格的失败集合，除 logreg 外**空**——
   rf/xgb 在两道闸里逐位复现。
2. **线程 pinning 换了 basin 而不是消除了分歧**：单线程让 `cell_rows` 相与 `fit_bundle` 相
   拟合一致（match 0.0），代价是把 logreg 从"对上 m4 参考"的 basin 挪到另一边（drift 9.16e-4）。
   多线程则相反。因此**不存在**只用线程数就能同时过两道闸的配置。
3. **v1 的一处判读被推翻**：v1 记"三次尝试的 drift 闸全部通过"（进而推论"卡点仅是 §内 1e-9
   自一致闸"）。attempt3 的完整日志证明该句只对 attempt1/2 成立；attempt3 恰恰是 drift 闸挂、
   artifact 闸过。本版以远端 `status/H3.status`（`S_STATE="FAILED"`、`S_RC="1"`）与完整日志为准。

证据链（m4 侧已取回、双机 sha256 逐一相同，§7）：`logs/rf_canonical_20261104/win4070_final/`
（`H3.log`、`H3.threads1.log`、`H3.plain_retry.log`、`H3.prev.20261103T225445Z.log`、
`H3.prev.20261103T230200Z.log`、`H2.log`、`driver.log`、`threads1.env`）与
`results/rf_canonical_v20261104/status/win4070_final/`（`H2.status`、`H3.status`、
两份历史 `H3.status.*.prev`）。m4 侧的 `logs/rf_canonical_20261104/H3.log` 与
`status/H3.status` 是失联期间的旧快照（attempt1 现场），**不覆盖、不删除**，其说明见
`status/H3.attempts_note.md`。

## 5. 改标（annotate）文件清单

由 `annotate_h2h3.py --apply` 执行，权威清单 = `ANNOTATION_MANIFEST.json`（同目录）。规则：
数值零改写，只动机器/状态标签与指针行；被改文件的 sha256 sidecar 全部重签；
链树若日后交付，本地 MISSING 指针会被自动刷新为 LANDED（工具幂等设计）。

- `results/rescue_law_generalization/rescue_law_generalization_report.md`：标题后插指针行
  （canonical 读数与逐格对账位置）；另按 canonical 终值改写了三处 rf/xgb「pending_canonical」
  状态句（`LOCAL_REPLACEMENTS`，仅标签、数值零改写；改写后该文件 `residual_labels=[]`）。
- `results/rescue_law_generalization/provenance_generalization.json`：加 keys
  （`rf_canonical_status=m4_local_stand_in_superseded_by_canonical_win4070 (2026-11-04)`、
  `canonical_dir`、`reconciliation`）；旧值逐字保留。
- `results/rescue_law_generalization_canonical/provenance_generalization.json`：加 keys
  （`rf_canonical_status=canonical_win4070…`、`supersedes_m4_local_dir`、`reconciliation`）；
  CSV/JSON 数据列中的 `pending_canonical_win4070` 残标**不改写**（脚本硬编码数据值，
  目录级 provenance 戳为准，残标已在 manifest 列示）。
- `results/router_deployment/{USAGE.md,deploy_report.md}`：插 MISSING 指针（canonical 未产出，
  指向本目录 status/ 与 `logs/rf_canonical_20261104/` 证据）；`provenance.json` 加
  `rf_canonical_status=m4_local_stand_in; win4070 canonical rerun did not produce this dir
  (2026-11-04; …)`。deploy_report 的 pending 残标保留。
- 注意：以上均为 force-tracked 文件，改标**弄脏 git 工作区**；按红线不 commit、不 push。

## 6. 遗留与后续路径

1. **H3 canonical 未产出（blocked，已定案）**：见 §4。三次尝试全 FAILED rc=1、零产物、
   未做第四次点火。`results/router_deployment/` 维持 `pending_canonical_win4070` 原标
   + MISSING 指针；引用 H3 数字须带「m4 本地代跑、rf 对 canonical B4a 含 5.97e-3 已知跨机
   漂移」注记。**不得**把 threads1 的诊断跑当成 canonical 依据。
2. **H3 唯一的下一出路（须另行批准，本批未做）**：让 `fit_bundle` 相与 `cell_rows` 相共用
   同一条 logreg 求解路径（显式固定 solver/初始化/线程数并同步两处调用），使两道闸同时可过。
   这是**改脚本=改判据执行路径**，触红线，须主 agent 明确批准；本批不擅自改。
   备选的"只交付 rf/xgb 子集"同样需要改 replay 的 fail-closed 联合闸，属同类改动，未做。
3. **H2 无遗留**：判据、headline 格、census/era 质量表与 m4 完全一致；canonical 已交付、
   对账、改标完成。本批唯一实质修正 = 格 1 的 rf 读数（m4 假正倾向 → canonical ns 负方向）。
4. **改标残标（有意保留）**：m4 本地 `results/rescue_law_generalization/` 报告中三处
   rf/xgb「pending_canonical」叙述句已按 canonical 终值改写（`LOCAL_REPLACEMENTS`，
   数值未动）；H2 canonical 与 router_deployment 的 `protocol.secondary_model_status`
   仍为脚本硬编码的 `pending_canonical_win4070`，属数据/协议字段，代码不改即不可复现地不一致，
   故保留并在 `ANNOTATION_MANIFEST.json` 列示——目录级 `rf_canonical_status` 才是权威。
   `results/router_deployment/deploy_report.md` 的 pending 残标同理保留（H3 确实没有 canonical）。

## 7. 本批交付物与校验（2026-11-04）

| 交付树 | 内容 | 件数 / 字节 | 校验 |
|---|---|---|---|
| `results/rescue_law_generalization_canonical/` | H2 canonical：`cross_domain_replication.csv`、`era_matching_quality_nonbla.csv`、`novelty_census_nonbla.json`、`paired_delta_nonbla.csv`、`paired_delta_nonbla.json`（+5 sidecar、`provenance_generalization.json`+sidecar） | 12 件 / 155 934 B（152.3 KB） | 5 数据件双机 sha256 逐一相同（`836d4011…`/`a82f4f52…`/`832a5e3e…`/`a4b2f68b…`/`c4daac9c…`） |
| `results/rf_canonical_v20261104/status/win4070_final/` | 远端权威终态：`H2.status`、`H3.status`（FAILED rc=1）、两份历史 `H3.status.*.prev`、`SHA256SUMS` | 4 件 / 884 B | 4/4 双机 sha256 相同；就地 `shasum -a 256 -c SHA256SUMS` OK |
| `logs/rf_canonical_20261104/win4070_final/` | 全量日志：`H2.log`、`H3.log`、`H3.threads1.log`、`H3.plain_retry.log`、两份 `H3.prev.*.log`、`driver.log`、`threads1.env`、`SHA256SUMS` | 8 件 / 12 556 B | 8/8 双机 sha256 相同；就地 `shasum -a 256 -c SHA256SUMS` OK |
| `results/rf_canonical_v20261104/` | 对账产物：`RECONCILE_H2H3.md`(+sidecar，本版)、`RECONCILE_H2H3.v1.md`(+sidecar)、`reconcile_summary.json`、`reconcile_console.txt`、`diff_H2_*`（3）、`verdict_flips_H2_*`（3，全空）、`H2_diff_by_model.csv`、`H2_criterion_readout.json`、`ANNOTATION_MANIFEST.json` | 15 件 | 报告与 sidecar 自洽（`shasum -a 256 -c` OK） |
| `results/router_deployment_canonical/` | **不存在**（H3 fail-closed） | 0 | `deliver.sh` 按 `S_STATE="DONE"` 闸拒收，输出 `SKIP … (H3 not DONE)` |

交付方式：`bash logs/rf_canonical_20261104/tools/deliver.sh`（幂等；镜像固定落
`win4070_final/` 子目录，不覆盖 m4 既有快照；H2 拉取带 `--delete` 同步 canonical 目录，
H3 因状态非 DONE 被闸跳过）→ `annotate_h2h3.py --apply`。大文件（npz/权重/work 目录）
一件未产出、一件未入库。
