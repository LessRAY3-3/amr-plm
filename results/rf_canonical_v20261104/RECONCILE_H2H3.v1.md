# H2/H3 rf canonical 补跑 · 对账报告（RECONCILE_H2H3）

- 批次：`rf_canonical_v20261104`（canonical 机 = win4070，Ubuntu 24.04 + conda env `amr`，
  python 3.12.15 / numpy 2.5.3 / sklearn 1.9.1 / pandas 3.0.6 / xgboost 3.4.1）
- 生成：2026-11-04（m4air），**v1**；本版覆盖 H2 全量对账与 H3 阻塞诊断。**若 win4070 恢复且
  attempt3 确证 DONE，将按 §6 交付 H3 并出 v2**（先例：20261102 批的初版/终版）。
- 机器可读读数：`reconcile_summary.json`；逐格差异：`diff_H2_*`（H3 canonical 未产出，
  八个 track 记 `canonical missing`）；显著性翻转：`verdict_flips_H2_*`（三文件全空）;
  分模型汇总：`H2_diff_by_model.csv`；臂判定读数：`H2_criterion_readout.json`；
  执行状态镜像：`status/`；改标权威清单：`ANNOTATION_MANIFEST.json`
- 复算方式（幂等）：`bash logs/rf_canonical_20261104/tools/deliver.sh`
  → `tools/reconcile_h2h3.py` → `tools/annotate_h2h3.py --apply`
- 红线执行：**未做 git commit/push**；**未写 `experiments/LOG.md`**；
  **未改任何容差/判据定义/既有数字**；m4 本地代跑读数逐字保留只插指针；
  canonical 树只改机器/状态标签；旧产物未覆盖（canonical 全部写入 `*_canonical` 新目录）。

## 0. 一句话结论

- **H2（rescue_law_generalization，era 匹配非-bla 五臂泛化 + bla 三对照臂）：win4070 canonical
  一次跑成（DONE rc=0，89 s）。90 个 paired-delta 格中仅 2 格移动且全是 rf（logreg/xgb 零漂移），
  显著性判据翻转 0；八臂 `verdicts_primary` 与 15 条 `verdicts_all` 两字典 m4 vs canonical 全等；
  headline 格（amg×K. pneumoniae×tobramycin）三模型读数逐字节相同。结论不动：唯一泛化成功的
  新臂仍是 aac(3)-IIe（replicated），sul1/dfrA14/sul2/qnrS1 四臂仍 not_replicated。**
- **H3（router_deployment replay）：blocked，canonical 未产出。** win4070 三次尝试：前两次
  确定性卡在写文件前的 `artifact_match` 同机复现闸（logreg lbfgs 双 basin，读数逐位相同），
  第三次 BLAS 线程 pinning 诊断跑的运行中被主机失联打断、结局不可确证；按红线不第四次点火。
  `results/router_deployment/` 维持 `pending_canonical_win4070` 原标，改标只插 MISSING 指针。
  关键正面副产品：三次尝试的 drift 闸**全部通过**——m4 已知的 Ec/ceftazidime rf 5.97e-3
  跨机偏差在同机可复现归零（§4），即 H3 canonical 化在数值上可达，卡点仅是脚本内部
  两相拟合的 1e-9 自一致闸。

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
其与 canonical 的逐格差异见 `results/rf_canonical_v20261102/`。attempt1 的旧链树保留为
`~/rf_chain/router_root.old.<TS>`（其中 bundle 未交付）。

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

**未执行**：canonical 未产出，`reconcile_summary.json` 中 H3 八个 track
（router_replay_metrics、paired_delta_replay、routing_params_replay、hit_rates、
hit_rates_by_year、hit_rates_aggregate、headline_checks、a41 单行）全部记
`canonical missing`，无逐格对账与翻转检查可做。§4 的 drift 闸读数给出一个有力的
间接结论：**win4070 上重放可复现自己的 B4a canonical（含 m4 已知 5.97e-3 rf 漂移格
在 ≤1e-6 下归零）**——H3 canonical 化的数值路径是通的。

## 4. H3 三次尝试与 artifact 闸诊断

共同事实：三次尝试的全部 **drift 闸通过（failures=0）**，含 rf 对 canonical B4a ≤1e-6——
即 m4 已知的 Ec/ceftazidime rf 5.97e-3 偏差是**跨机 BLAS 漂移、同机可复现**；
挂点均在写文件前的 `artifact_match` 闸（tol=1e-9，同机复现性质）：

```
Escherichia coli/ceftazidime/logreg: artifact=0.243150684932 canonical=0.242201274922
Δ=9.4941e-4（恰 14 rank-pairs；等于 m4 run 中 logreg 跨机漂移的 embedding 值——同一 lbfgs 双 basin）
```

| 尝试 | 内容 | 结局 |
|---|---|---|
| attempt1 | laneH 原生（2026-11-03T22:43:13Z 起） | FAILED fail-closed（artifact 闸，上文逐字），未写产物 |
| attempt2 | `h3retry.sh plain_retry` | FAILED，读数与 attempt1 **逐位相同** → win4070 上 `fit_bundle` 相与 `cell_rows` 相（同进程两次 logreg 拟合）basin 选择不同是**结构性、确定性**现象 |
| attempt3 | `h3retry.sh threads1`（`OMP/OPENBLAS/MKL_NUM_THREADS=1`，检验多线程 BLAS 归约假设） | **结局不可确证**：最后确证为 RUNNING（已过 cell_rows@164s、处于 artifact fit 相），随后 win4070 整机失联（TCP22 与 ICMP 均不可达、无备用路由；本会话 00:55Z—01:16:51Z 连续自动+手动探测全部不可达，失联起点介于最后一次成功远端查询与该时刻之间），状态文件无法读取。按红线不第四次点火。参照 20261102 批先例（C42 失联 ≥3.5 h 后恢复、终态 DONE），主机恢复后 attempt3 有可能是失联前已完成——务必先读 status 再定性 |

三次尝试的证据链：`win4070:~/amr-plm/logs/rf_canonical_20261104/`（attempt1 原生 `H3.log`
+ 归档 `H3.<retry>.log`、`threads1.env`）与 `~/amr-plm/results/rf_canonical_v20261104/status/`
归档；m4 侧镜像了 attempt1 的运行现场（`logs/rf_canonical_20261104/H3.log`，截至失联前）
与 laneH `driver.log`。

## 5. 改标（annotate）文件清单

由 `annotate_h2h3.py --apply` 执行，权威清单 = `ANNOTATION_MANIFEST.json`（同目录）。规则：
数值零改写，只动机器/状态标签与指针行；被改文件的 sha256 sidecar 全部重签；
链树若日后交付，本地 MISSING 指针会被自动刷新为 LANDED（工具幂等设计）。

- `results/rescue_law_generalization/rescue_law_generalization_report.md`：标题后插指针行
  （canonical 读数与逐格对账位置）；其余逐字保留。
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

1. **H3 canonical 未产出（blocked，attempt3 结局待主机恢复确证）**：见 §4。
   `results/router_deployment/` 维持 `pending_canonical_win4070` 原标 + MISSING 指针；
   引用 H3 数字须带「m4 本地代跑、rf 对 canonical B4a 含 5.97e-3 已知跨机漂移」注记。
2. **主机恢复后的第一步**：读 `win4070:~/amr-plm/results/rf_canonical_v20261104/status/H3.status`。
   - 若 **DONE**（threads1 假设成立）：`bash logs/rf_canonical_20261104/tools/deliver.sh` →
     按 canonical `deploy_report.md` 实际文本填 `annotate_h2h3.py::CANONICAL_REPLACEMENTS` →
     `annotate --apply`（自动刷新 MISSING→LANDED 指针）→ 在 threads1 产出品 provenance 补
     `win4070_run_env=OMP/OPENBLAS/MKL_NUM_THREADS=1` 披露 → 出本报告 v2（补 §3.2 逐格对账与
     5.97e-3 格归零确认）。
   - 若 **FAILED 同格同值**：threads1 假设被否，artifact 闸的 basin 分歧与 BLAS 线程数无关；
       剩余出路只有对齐 `fit_bundle`/`cell_rows` 两相的 solver 路径（改脚本，触红线，需另行批准）。
   - 若状态为**过期 RUNNING**（进程随主机断电死亡）：等同未确证，处理方式由主 agent 决定
     （建议按 FAILED 留证对待，不默认再点火）。
3. **H2 无遗留**：判据、headline 格、census/era 质量表与 m4 完全一致；canonical 已交付、
   对账、改标完成。本批唯一实质修正 = 格 1 的 rf 读数（m4 假正倾向 → canonical ns 负方向）。
