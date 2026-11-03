# rf canonical 统一补跑 · 主对账报告（RECONCILE_REPORT · 终版）

- 批次：`rf_canonical_v20261102`（canonical 机 = win4070 `lessray-JiguangX-Series-GM6AQ7C`）
- 本报告终版生成：2026-11-04（m4air）；执行/接力 agent：本会话（接力 257→264 的**最后收尾**；
  前一版终稿写于 2026-11-03T03:08Z，当时 `C42` 终态不可判定——现已确证 **DONE rc=0**，
  本版为全泳道完成后的终版；257/264 的根因论证、探针与字节核对叙述仍然准确，全文沿用）
- 机器可读读数：`reconcile_summary.json`（同目录）；逐格差异：`diff_*`；显著性翻转：`verdict_flips_*`；
  `report_md.py` 自动表：`RECONCILIATION_tables.md`
- 生成方式（幂等可复算）：`bash logs/rf_canonical_20261102/tools/deliver.sh`
  → `tools/reconcile.py` + `tools/report_md.py` + `tools/annotate.py --apply`（复算命令全集见 §8）
- 红线执行：**未做 git commit/push**；**未写 `experiments/LOG.md`**；**未改任何容差/判据定义/既有数字**；
  m4 本地代跑读数逐字保留，只插指针行；canonical 树只改机器/状态标签；CSV 的 `canonical_status`
  数据列不改写（见 §6）。

## 0. 一句话结论

十二个步骤全部终态确定：**10 路 DONE**（A4、A4.1、B4a、B4a.2、D4 走 lane A/B；
ERA、MF、HS、B4B2、C42 走 lane C 同机锚点链），原 lane B 的 `B4B`/`C4` 两笔 **FAILED 留证**、
其职责已被同机锚点隔离树 `B4B2`/`C42` 完全取代。**十棵 canonical 树已全部回传 m4 并逐格对账**
（156 件 = 78 产物 + 78 sidecar，验签零失败）；全批**显著性类别翻转共 17 格**（16 格 rf + 1 格 knn5），
其中真正触及判据语义的只有两处：**B4a.2 `early_warning_le2015 / E. coli / ceftazidime / rf`
的预警增益翻转丢失（嵌入臂 0.879→0.675，sig+→ns，§4.1 已核实为全清单唯一一处）**，
以及 **A4 判据 1 由 5/10 抬至 6/10（`E. coli / piperacillin/tazobactam / rf` 丢失→保持，§4.2）**。
**C4 canonical 补齐后结论不动**：oracle 的 protocol（logreg/rf/xgb）与 embed0 层**逐位不变**，
只有含 knn/svc 候选的 full 乐观上界在 rank 统计离散性下移动（max|Δ| 0.406，全部在 knn1/knn5 臂），
「非卖品」判定维持（§3.3）。
**A4 vs A4.1 统一口径终值**：fail-closed canonical **A4 = 6/10、A4.1 = 7/10**（CI 过零口径 9/10 vs 10/10；
剔 rf 口径 4/6 vs 5/6），**建议方法 of record = A4.1（fusion_08，zs 否决路由）**，理由见 §5。
B4b/C4 的 lane C 走向与 A4.1 的 of record 拍板仍**需主 agent 认可**（§7）。

## 1. 泳道终态与产物总表

步骤权威状态 = `results/rf_canonical_v20261102/status/*.status`（本目录有镜像，
`CANONICAL_PROGRESS.md` 为 4070 侧 2026-11-03T16:12:51Z 渲染后随 deliver 镜像回来的版本）。
lane B 两行 FAILED 是首跑留证，未清除；lane C 是补完它们的新步骤。

| 路 | 内容 | 步骤 | 终态（UTC） | canonical 目录（m4 已落地） | 对账状态 |
|---|---|---|---|---|---|
| A4 | fusion_07 三路路由 → `gated_routing_v2_canonical` | `A4` DONE rc=0（12:03:17→17:56:31，353 min） | **DONE** | 14 件 | 已对账：374 格 / 2191 数值 / 5 翻转 |
| A4.1 | fusion_08 zs 否决路由（`--a4-paired` 指 canonical A4）→ `gated_routing_v3_canonical` | `A41` DONE rc=0（17:56:31→20:35:39，159 min） | **DONE** | 14 件 | 已对账：382 格 / 2977 数值 / 3 翻转 |
| B4a | early_warning_eval → `early_warning_canonical` | `B4A` DONE rc=0（6 min） | **DONE** | 16 件 | 已对账：2 格 / 8 数值 / 0 翻转 |
| B4a.2 | early_warning_curve_eval（B4a 读数取 canonical）→ `early_warning_curve_canonical` | `B4A2` DONE rc=0（26 min） | **DONE** | 22 件 | 已对账：19 格 / 57 数值 / **1 翻转**（§4.1） |
| B4b | rescue_dose_response_eval `--mode dose` | `B4B` **FAILED rc=1**（30.6 min，同机复现闸 × m4 锚，fail-closed 未写文件）→ **lane C `B4B2` DONE rc=0**（22:35:02→22:45:26，624 s） | **DONE（经 B4B2）** | `rescue_dose_response_canonical` 18 件 | 已对账：139 格 / 459 数值 / 5 翻转（§3.1、§4.1）；走向需认可（§7 第 1 条） |
| C4 | irreducibility_eval（C4/C4.3 通道消融） | `C4` **FAILED rc=1**（47.5 min，k=0 锚检查中止，未写文件）→ **lane C `C42` DONE rc=0**（22:50:01→**23:28:43**，38 min） | **DONE（经 C42）** | `irreducibility_canonical` 20 件 | 已对账：193 格 / 338 数值 / 3 翻转（§3.3、§4.1）；结论不动 |
| D4 | zs_09 `--models logreg,rf,xgb` → `zs_rescue_struct_canonical` | `D4` DONE rc=0（60 min） | **DONE** | 10 件（含 md sidecar） | 已对账：21 格 / 50 数值 / 0 翻转 / 260 行集差（m4 缺 rf 臂） |

lane C（同机锚点链，2026-11-02T22:30Z 起；被 B4b/C4 的 same-box 闸消费）：

| 步骤 | 内容 | 终态（UTC） | canonical 目录 | 对账状态 |
|---|---|---|---|---|
| `ERA` | era_matched_eval → `era_matched_canonical` | DONE rc=0（22:30:59→22:32:17，78 s） | 14 件 | 已对账：7 格 / 28 数值 / 0 翻转（§2.6） |
| `MF` | multi_family_holdout_eval（cited 锚 = canonical ERA）→ `multi_family_holdout_canonical` | DONE rc=0（22:32:17→22:35:02，165 s） | 14 件 | 已对账：11 格 / 44 数值 / 0 翻转 |
| `HS` | head_start_eval（k=0 锚 = canonical ERA）→ `head_start_canonical` | DONE rc=0（22:45:26→22:50:01，275 s） | 14 件 | 已对账：108 格 / 173 数值 / 0 翻转 |
| `B4B2` | rescue_dose_response_eval --mode dose（隔离树 ~/rf_chain/b4broot）→ stage 到 `rescue_dose_response_canonical` | DONE rc=0（22:35:02→22:45:26，624 s） | 18 件 | 见 B4b 行 |
| `C42` | irreducibility_eval（`--stored-delta`/`--hs-curves` 取同机 canonical）→ `irreducibility_canonical` | DONE rc=0（22:50:01→23:28:43，38 min） | 20 件 | 见 C4 行 |

> **失联窗口的后日谈（对 2026-11-03 03:08Z 前版的修正）**：前版把 `C42` 记为「终态未知」，
> 依据是 22:50:01Z 起机、23:06:34Z 仍 RUNNING、随后 02:28:58Z—03:07:42Z 累计 33+ 次探测不可达。
> 机器恢复后 `status/C42.status` 权威记录为 **DONE rc=0，结束于 2026-11-02T23:28:43Z**，
> 恰在按 lane B 用时外推的名义落地时刻（≈23:37Z）之内——即 C42 在失联窗口**开始前**已经完成落盘；
> `render_progress.sh` 于 23:29:07Z 刷新过进度表（`CANONICAL_PROGRESS.md` 现镜像可证）。
> 前版担心的「过期 RUNNING」并不存在。产物 20 件 sidecar 逐件验签通过，本次按 DONE 闸门正常回传。

## 2. B4b / C4 首跑失败根因与修复（257/264 论证沿用，事实复核未变）

### 2.1 失败现场（4070 `logs/rf_canonical_20261102/{B4B,C4}.log`，全文两行/一行）

```
[gate] headlines OK (8 checks)
reproduction gate FAILED (logreg): 1 [{'arm': 'family_era_matched_tem', 'species': 'Escherichia coli',
 'drug': 'cefotaxime', 'model': 'logreg', 'mean_contrib': -0.27777777777777785,
 'stored_delta': -0.2711042664841432, 'abs_diff': 0.0066735112936346375, 'pass': False, ...}]   （B4B）

k=0 reproduction FAILED: {"n_ok_cells_compared": 21, "max_abs_diff_presence": 8.326672684688674e-17,
 "max_abs_diff_embedding": 0.0009661286656058587, "n_train_mismatches": 0,
 "tolerance": 1e-09, "ok": false} — aborting without writing                                    （C4）
```

两路都在**写文件之前**被 fail-closed 闸拦下：4070 的 `results/rescue_dose_response/` 与
`results/irreducibility/` 经 `diff -rq` 与 `~/rf_canonical_snapshots/20261102/` 的 m4 快照
**逐字节相同（0 差异，24/24 与 20/20 件）**，即失败运行确实没碰原位目录。

### 2.2 根因：同机复现闸用在了跨机锚点上

两脚本的复现闸容差都是**同机口径**（`experiments/rescue_dose_response_eval.py:67 REPRO_TOL=1e-6`；
`experiments/irreducibility_eval.py:143 REPRO_TOL=1e-9`，其 docstring 明写 “within 1e-9 **(same box**”），
而它们比对的锚点 CSV（`results/multi_family_holdout/`、`results/era_matched/`、`results/head_start/`）
**产地是 m4air**（4070 上这些文件是 rsync 的副本，mtime = 同步时刻；4070 原本没有）。

264 用只读探针（重算单个失败格，不落任何文件）把这件事量化：

| 环境 | BLAS/OMP | 该格重算 delta | 与 m4 锚点差 | 折合翻转的 rank 对 | 判定 |
|---|---|---|---|---|---|
| m4air 默认 | Accelerate + libomp | −0.27110426648414326 | 5.55e-17 | **0** | 复现锚点 ✓ |
| m4air `VECLIB_MAXIMUM_THREADS=1` | 同上 | −0.27110426648414326 | 5.55e-17 | **0** | 与线程数无关 ✓ |
| m4air `OMP_NUM_THREADS=1` | 同上 | −0.27110426648414326 | 5.55e-17 | **0** | 同上 ✓ |
| win4070 默认（24 线程） | OpenBLAS 0.3.34 + libgomp | −0.27777777777777785 | 6.67e-03 | **234** | 闸门失败（=日志值） |
| win4070 `OMP_NUM_THREADS=1` | 同上（1 线程） | −0.27144649783253480 | 3.42e-04 | **12** | 仍失败 |

三点结论：

1. **不是漏同步、不是输入缺失、不是脚本 bug**：链上 **22 个输入文件**两机 sha256 逐字节相同
   （清单归档在 `logs/rf_canonical_20261102/b4b_input_bytecheck/{local,remote}_inputs.txt`，
   `diff` 为空；生成器 `tools/inputcheck.sh`），仓库同为 `3805f0f`，五个相关脚本 `--self-check`
   在 4070 全 OK；用现版代码在 m4 复算锚点格 = 逐位复现锚点。
2. **差的是离散 rank 取向，不是末位浮点**：该格 18×1948 = 35,064 对比较，两侧 `Δ×35064`
   都是精确整数（−9506 / −9740 / −9518），差 = 恰好 234 对（1 线程时 12 对）严格不等号取向；
   来源是 `LogisticRegression(max_iter=2000)`（默认 lbfgs）在 dense 嵌入特征上的收敛路径随
   BLAS 归约顺序而变（arm64/Accelerate vs x86/OpenBLAS），presence 侧则位级一致。
3. **线程数能压缩但不能消除**：1 线程把 234 对降到 12 对（差 20×），但 3.4e-04 仍 ≫ 1e-6，
   而 C4 锚要求 1e-9 位级一致——**跨 BLAS 身份不可达**。这不是「调环境变量就能过」，
   而是**锚点产地与闸门口径不匹配**。

### 2.3 已排除的两条连带怀疑（沿用核查，本会话复核）

- B4b 受阻不污染 C4：`irreducibility_eval.py` 不读 `results/rescue_dose_response`；
- C4 只读 `results/kmer_baseline/reconstructed_allele_seqs.fa`（两机相同 `690ab33d7e6a`），
  该目录其余文件与 m4 有差异但与 C4 无关。

### 2.4 修复路线：lane C 同机锚点链（不改容差、不改代码、不改判据）

脚本自带锚点输入开关（`--stored-delta / --hs-curves / --out-dir / --cited-*`），于是把锚点链
搬到 canonical 机上：ERA → MF（cited 锚取 canonical ERA）→ B4B2（隔离树 `~/rf_chain/b4broot`，
其 `results/era_matched` 与 `results/multi_family_holdout` 放 canonical CSV）→ HS（k=0 锚取
canonical ERA）→ C42（`--stored-delta/--hs-curves` 取同机 canonical）。
边界与不变量：**同机前提被恢复**（脚本 docstring 的原意）而不是把闸调松，所有 `REPRO_TOL`
一字未动；m4 的 `era_matched / head_start / multi_family_holdout` 是**已发表 of-record 读数**，
lane C 不取代它们，canonical 副本只作同机锚点；锚点漂移本身进对账（§2.6）。

**锚链一致性核验（本会话，sha256 交叉链接）**：MF provenance 记 `cited_delta` =
`era_matched_canonical/paired_delta_era_matched.csv`（sha 前缀 `3518c2a890bc4fd7`）、
HS 记 `stored_delta` 同文件同 sha、C42 记 `stored_delta` 同文件同 sha 且 `head_start_curves` =
`head_start_canonical/curves.csv`（sha 前缀 `582e6f46049df337`）；三个 sha 与 m4 已回传文件的
实际计算值一致——**B4b/C4 消费的是同一台机上同一套锚点，链路闭合**。

### 2.5 lane C 终读数

**C42 锚检查全绿**（`results/irreducibility_canonical/provenance.json → anchor_checks`）：

- `k0_reproduction`：21 个 OK 格，presence max|Δ| 8.33e-17、**embedding max|Δ| 1.11e-16**
  （tol 1e-9）→ **同机 PASS**（对照 §2.1 用 m4 锚时 embedding 9.66e-04 FAIL）；
- `k0_k845_vs_headstart`（288 行对 canonical HS）：0 缺 0 多，max|Δ| 1.11e-16，ok=true；
- `dip_protocol_vs_headstart`（63 行）：max|Δ| 5.55e-17，ok=true；
- `allele_recon_byte_identical`：`690ab33d…` 重算逐字节一致（354 alleles）；
- `stored_headline`：8 项 canonical ERA headline 逐项 expected=actual（7/2/1/0.356/0.753/1/0.087/…）。

**B4B2 复现闸终读数**（`rescue_dose_response_canonical/reproduction_gates.csv`，tol 1e-06）：

- `heads OK (8 checks)` 全部 expected = actual；
- **logreg 硬闸 33/33 PASS**（打死首跑的正是这一组，同机锚点下成立）；
- 全部模型 **97/99 PASS**（m4 本地基线 94/99）：`rf` 31/33、`xgb` 33/33；
- 剩余 2 个 FAIL = `family_era_matched_shv / K. pneumoniae / {aztreonam 6.68e-03, ceftazidime 5.59e-03} / rf`，
  脚本按设计记 cross-machine drift、不致命；
- m4 基线里 3 个 `family / E. coli / {aztreonam, cefotaxime, ceftazidime} / rf` FAIL 格
  （0.047 / 0.183 / 0.264）在同机锚点降到 1e-17 量级转 PASS——那三格本来就是跨机锚错配，不是模型问题。

**一处脚本执行侧缺陷（已就地绕过，未改实验代码）**：lane C 首版的 B4B2 staged 判据检查
`dose_response.csv`，而现行 `--mode dose` 写的是 `per_genome_scores.csv`；搬运条件已在权威副本
`logs/rf_canonical_20261102/tools/laneC.sh` 修正（并镜像快照 `logs/rf_canonical_tools_snapshot_20261103/laneC.sh`，
sha256 `fac49547…`）。本会话收尾时已把修正版推回 4070（`logs/` 为 gitignored 工作物，非实验代码）。
`arm_summary.csv` / `dose_response.{csv,json,md}` 是旧版脚本遗留物，reconcile 的 B4b 文件表按
「canonical missing」如实标注（§3.1），不冒充差异。

## 2.6 锚点链漂移（canonical 锚 vs m4 锚，逐格；`reconcile.py` ERA/MF/HS 三轨）

| 锚 | 表 | OK 行 | 移动格 | 移动构成 | max\|Δ\| | 显著性翻转 |
|---|---|---|---|---|---|---|
| ERA | `paired_delta_era_matched.csv` | 48 | 7 | **7/7 全 rf** | 5.84e-02（含 CI 列；delta_auroc 列 max 5.20e-02） | **0** |
| ERA | `era_matching_quality.csv` | 4 | 0 | — | 0 | 0 |
| MF | `paired_delta_multi_family.csv` | 54 | 5 | 4 rf + 1 logreg | 8.14e-03 | **0** |
| MF | `cross_family_replication.csv` | 54 | 6 | 同上聚合面 | 8.14e-03 | 0 |
| HS | `curves.csv`（逐 seed AUROC） | 2112 | 53 | 39 rf + 14 logreg | 2.28e-01（`auroc` 列） | **0** |
| HS | `summary.csv` | 48 | 22 | 16 rf + 6 logreg | 1.76e-02 | 0 |
| HS | `paired_delta_vs_embed0.csv` | 168 | 33 | **33/33 全 rf** | 3.48e-02 | 0 |

三轨合计 **126 格 / 245 个数值 / 0 翻转**（`verdict_flips_{ERA,MF,HS}_*` 七个文件全空）。
MF 那唯一的 logreg 格 = `family_era_matched_tem / E. coli / cefotaxime`（−0.271104 → −0.277778），
正是 §2.1 打死 B4b 首跑的那一格——**它在 canonical 锚上自洽（同机重算 = 同机锚），B4B2 硬闸因此通过**。
所有移动格无一跨越零线：**换锚不改结论**。

## 3. 十路 canonical vs m4-local 逐格差异

（`tools/reconcile.py` 生成 `diff_*` / `verdict_flips_*` / `reconcile_summary.json`，
`tools/report_md.py` 渲染 `RECONCILIATION_tables.md`；本节引用同一数字。tol=0：任何非零位差都计移动。）

### 3.1 差异摘要

| 路 | 移动格数 | 移动数值数 | max\|Δ\|（表观） | max\|Δ\|（连续量） | 显著性翻转 | 行集异常 | 产物状态 |
|---|---|---|---|---|---|---|---|
| A4 | 374 | 2191 | inf | 0.486（rf） | 5 | 0 | 全部到齐（14 件） |
| A4.1 | 382 | 2977 | inf | 0.486（rf） | 3 | 0 | 全部到齐（14 件） |
| B4a | 2 | 8 | 7.7e-03 | 7.68e-03 | 0 | 0 | 全部到齐（16 件） |
| B4a.2 | 19 | 57 | 1.000* | 0.744（time_to_value） | **1** | 0 | 全部到齐（22 件） |
| B4b | 139 | 459 | 1.000* | 0.847（rf slope） | **5** | 0 | 到齐（18 件）；reconcile 表按设计标注 `dose_response.csv`/`arm_summary.csv` 为旧版遗留、无 canonical 对应写入（§2.5） |
| C4 | 193 | 338 | 0.500† | 0.406（knn5） | **3** | 0 | 全部到齐（20 件） |
| D4 | 21 | 50 | 2.000* | —（共有行逐位相同） | 0 | 260 | 全部到齐（10 件） |
| ERA | 7 | 28 | 0.058 | 0.052 | 0 | 0 | 全部到齐（14 件） |
| MF | 11 | 44 | 0.008 | 0.007 | 0 | 0 | 全部到齐（14 件） |
| HS | 108 | 173 | 0.228 | 0.228 | 0 | 0 | 全部到齐（14 件） |

\* `1.0/2.0` 为布尔闸列（`pass`）、整数计数列（如 B4a.2 `arm_summary.n_flips` 4→3）
与可用性标记（`NaN<->num`）的表观移动，非连续数值口径变化；
† `0.500` 为 `k_dip.csv` 的 rank 均值统计量一格一步（§3.3）。
A4/A4.1 的 `inf` 来自 `routing_thresholds.csv` 的 `sec_thr_mut` **离散阈值选择翻转**
（`0.85 ↔ inf`、`1.00 ↔ 0.85` 等，22 个 seed 级格 / 20 个 cell，全 rf，`diff_A4*` 逐格可查）。

### 3.2 差异按模型分解（谁在动；已知规律 xgb≈0 / logreg≤1e-3 / rf 可达 0.2+）

| 路 / 文件 | logreg | rf | xgb | 其他 | 说明 |
|---|---|---|---|---|---|
| A4 `paired_delta.csv` | 130 | 580 | 7 | — | rf 主导（median \|Δ\| 1.64e-04、max 4.86e-01）；logreg/xgb 末位漂移（median 4.07e-05 / 3.98e-04，max 1.49e-03 / 5.86e-04） |
| A4 `routing_thresholds.csv` | 369 | 1096 | 9 | — | 同上，含 §3.1 注的离散选择翻转 |
| A4.1 两表 | 130 / 606 | 549 / 1664 | 7 / 21 | — | 同口径 |
| B4a `paired_delta_early_warning.csv` | 4 | 4 | — | — | max 7.68e-03 |
| B4a.2 `paired_delta_curve.csv` | 15 | 24 | — | — | **1 格翻转（rf）**，即 §4.1 首行 |
| B4a.2 `arm_summary/time_to_value` | 1 / 4 | 5 / 8 | 0 / 0 | — | `arm_summary` 2015 档 rf：`n_flips` 4→3、`n_reportable_flips` 2→1、`median_delta` +0.071→−0.020；`time_to_value` max 0.744（Ec/ampicillin rf 预警时点 2015.71→2016.46） |
| B4b `reproduction_gates.csv` | 1 | 8 | 0 | — | logreg 唯一移动格 = §2.1 那格（换同机锚点）；rf 8 格中 3 格 `pass` FAIL→PASS |
| B4b `dose_fits_full/exploration.csv` | 12 / 11 | 12 / 12 | 9 / 10 | — | 三模型都动（逐基因贡献重算斜率/CI），max 0.514 / 0.847 均在 rf slope |
| B4b `dose_bins_full.csv` | 9 | 55 | 0 | — | 192 数值、**5 翻转全在 rf 描述性分箱**（§4.1） |
| **C4 `oracle_ceiling.csv`** | **0** | 1 | **0** | **knn1 45 + knn5 63** | oracle 候选含 knn/svc；**移动全在 knn 臂**（median 5.3e-02 / 3.9e-02，max 0.343 / 0.406）；rank 型 AUROC 对近并列序敏感，机制同 §2.2 |
| C4 `channel_fullscan.csv` | 0 | 15 | 0 | knn1 12 + knn5 45 + svc 6 | max 0.316（knn5）；**3 翻转**（2 rf + 1 knn5） |
| C4 `ablation_channels.csv` | 52 | 15 | 0 | — | logreg median 1.4e-03 / max 1.9e-02；rf max 0.153（Ec/ampicillin `presence_all` oracle auroc 0.203→0.050） |
| C4 `k_dip.csv` | 36 | 0 | 0 | — | 全 logreg、全为 `minority_rank_mean` **rank 统计量**（一格 ±0.5 = 一对比较取向），非浮点末位 |
| C4 `oracle_summary / ceiling_delta / cost_gap` | — | — | — | 6/3/6 格 | full 层天花板与 gap 列；见 §3.3 |
| D4 `paired_delta.csv` | 0 | —（新增 260 行） | 0 | — | **共有 520 行逐位相同**（嵌入分数表机器无关已证，`zs_10` 重算 sha 相同）；260 行集差 = m4 只跑 logreg+xgb，canonical 补齐 rf（780 行 = 600 OK） |
| D4 `profile_cells/strata` | 1 | 29 | 1 | — | rf 进入聚合后的表内移动，无翻转 |
| HS `curves.csv` | 14 | 39 | 0 | — | 只动 `auroc` 列、全 embedding 行；max 0.228（rf，`family_era_matched`/Ec/pip-tazo/k=50/seed44） |
| ERA `paired_delta_era_matched.csv` | 0 | 28 | 0 | — | max 5.20e-02（delta_auroc 列，Kp 为主） |

> 规律复核：主读数三模型里 **xgb 两格都≈0 或个位数、logreg 全部 ≤ ~1.5e-3 连续量**（B4b slope
> 除外，那里 logreg 也重算拟合、max 0.514 在 rf）、**rf 连续量 max 0.486**——与前版一致。
> **本批新例外是 C4**：oracle 候选臂 knn1/knn5 的 rank 型 AUROC 跨机移动可到 0.34–0.41，
> 以及 `k_dip` 的 rank 均值一格 ±0.5。两者都是 §2.2 的离散取向机制，不是新数值口径。

### 3.3 C4 专节：哪些结论动了、哪些没动

**没动（逐位相同）**：`embed0_logreg` 全部 7 格（0.129/0.364/0.419/0.351/0.529/0.753/0.631）；
`ceiling_protocol`（logreg/rf/xgb 协议层天花板）7 格全部与 argmax 模型**逐位不变**
（0.759 xgb / 0.828 rf / 0.930 logreg / 0.893 logreg / 0.555 rf / 0.691 rf / 0.581 rf）；
logreg 主读数消融表（`ablation_channels` logreg 52 个数值最大 1.9e-02，CI 无翻转）。

**动了（只在含 knn/svc 的 full 乐观层，`oracle_summary` 6 格 ×4 列联动）**：

| scope | full 天花板 m4 → canon | argmax 模型 m4 → canon |
|---|---|---|
| cell E. coli / ampicillin | 0.859 → **0.759** | knn5 → xgb |
| cell E. coli / ceftriaxone | 0.592 → **0.652** | knn1 → knn5 |
| cell E. coli / piperacillin/tazobactam | 0.745 → **0.723** | knn1 → svc_rbf |
| macro_all | 0.816 → 0.807 | knn1;knn5;logreg;svc_rbf → knn5;logreg;svc_rbf;xgb |
| macro_leading_logreg | 0.726 → **0.739** | knn1;svc_rbf → knn5;svc_rbf |
| macro_leading_xgb | 0.772 → 0.757 | knn1;knn5;logreg → knn5;logreg;svc_rbf;xgb |

**结论判定不受影响**：C4 的 of-record 主张是「协议模型类与 logreg 主读数的 oracle 在任何合法
标签量下仍低于 embed0 线」（leading：protocol 0.609 vs 0.638 线、logreg 0.394）——这两层逐位未动；
full 层点估计（0.726→0.739，gap −0.089→−0.101）本就自我声明为「测试上择优的次序统计量、
不构成可用预测器的证据」，其 leading 逐格 ΔCI 全部含 0（0 翻转）。
**C4 三处显著性翻转只发生在 `channel_fullscan.csv` 描述性候选枚举**（§4.1），不进任何判据。
`oracle_summary` 的逐格对照表已由 `report_md.py §4` 自动渲染进 `RECONCILIATION_tables.md`
（本会话修正了该节 merge 键只用 `scope` 造成的笛卡尔积错位，改 `scope×species×drug` 并加行数守卫）。

## 4. 判据翻转清单

### 4.1 显著性类别翻转（`verdict_flips_*`，共 **17 格**：16 格 rf + 1 格 knn5）

| 路 | 折 | 菌 / 药（/ 键扩展） | 指标 | m4 | canonical |
|---|---|---|---|---|---|
| A4 | family | E. coli / ceftazidime | Δ(embedding−presence) | ns | **sig−** |
| A4 | family | E. coli / ampicillin | Δ(route−embedding) | sig+ | ns |
| A4 | family | E. coli / piperacillin/tazobactam | Δ(route−embedding_zs) | sig− | ns |
| A4 | family | E. coli / ceftazidime | Δ(route−presence) | sig+ | **sig−** |
| A4 | family | E. coli / piperacillin/tazobactam | Δ(route−presence) | ns | **sig+** |
| A4.1 | family | E. coli / ceftazidime | Δ(embedding−presence) | ns | **sig−** |
| A4.1 | family | E. coli / ceftriaxone | Δ(route−embedding_zs) | ns | **sig+** |
| A4.1 | family | E. coli / ceftazidime | Δ(route−presence) | sig+ | ns |
| **B4a.2** | **early_warning_le2015** | **E. coli / ceftazidime（rf）** | **Δ(embedding−presence)** | **sig+** | **ns** |
| B4b `dose_bins_full.csv` | family 臂 / `mean_n_mut` bin 0 | — | 分箱 y | ns | **sig−** |
| B4b `dose_bins_full.csv` | family 臂 / `mean_n_mut` bin 2 | — | 分箱 y | ns | **sig+** |
| B4b `dose_bins_full.csv` | family 臂 / `mean_seqdist` bin 0 | — | 分箱 y | ns | **sig−** |
| B4b `dose_bins_full.csv` | family 臂 / `mean_seqdist` bin 2 | — | 分箱 y | ns | **sig+** |
| B4b `dose_bins_full.csv` | family 臂 / `mean_oov_frac` bin 0 | — | 分箱 y | sig+ | ns |
| **C4 `channel_fullscan.csv`** | family_era_matched / E. coli / **ceftriaxone** / budget=−1 / `coarse_pooled_fampost` / **rf** | Δ(−embed0) | ns | **sig+** |
| **C4 `channel_fullscan.csv`** | family_era_matched / E. coli / **ertapenem** / budget=0 / `pooled_kmer` / **knn5** | Δ(−embed0) | sig− | ns |
| **C4 `channel_fullscan.csv`** | family_era_matched / E. coli / **piperacillin/tazobactam** / budget=−1 / `pooled_kmer` / **rf** | Δ(−embed0) | ns | **sig+** |

**B4a.2 首行（交接点名的已知一处）逐值核实**（`diff_B4a_2_paired_delta_curve_csv`）：
`auroc_embedding` 0.878984 → 0.674725（−0.2043），`delta_auroc` 0.235284 → 0.031025，
CI 由 [+0.1503, +0.3177] 移到 [−0.0685, +0.1323]——**≤2015 窗口 Ec/ceftazidime rf 嵌入臂的
预警增益显著性（sig+）丢失为 ns**。该路其余 18 格只动数值不跨零；
`early_warning_le2011/2009` 同菌药同模型只是幅度变小；`arm_summary` 的 2015 档 rf 聚合行
（`n_flips` 4→3、`n_reportable_flips` 2→1、`median_delta` +0.071→−0.020）在 diff 中同表可见，
聚合计数与逐格翻转的对应关系不作因果断言（两列各为本机自洽读数）。**除本行外，翻转清单没有第二处进入
确认性判据**：A4/A4.1 五+三格中影响判据 1 的部分已在 §4.2 单列；B4b 五格是 rf 臂描述性分箱
（`mean_n_mut` 与 `mean_seqdist` 两轴同动——rf 特征重要性给这两轴同一排序；`mean_n_mut` bin2 的 y
0.0303→0.1645），不进判据；**C4 三格全在 `channel_fullscan.csv` 描述性候选枚举**（其中 ertapenem/knn5
一格是 m4 的 sig− 变 ns——方向是「变不显著」而非「新增显著」，两格 ns→sig+ 是 oracle 乐观列，
且 C4 通篇 post-hoc 非预注册），不进判据。
B4a、D4 与两路 routing_thresholds 无翻转；lane C 三条锚链（ERA / MF / HS）翻转数均为 **0**。
B4b 的确认性判定在 `results/prereg_confirm/`（本批未重跑，§7 第 5 条）。

### 4.2 判据级翻转（R 名单保持/丢失；`reconcile_summary.json` 复算）

| 路 | 口径 | 格 | m4 本地 | canonical |
|---|---|---|---|---|
| A4 | 含 rf（全模型） | E. coli / piperacillin/tazobactam / rf | 丢失 | **保持**（判据 1 由 5/10 → 6/10） |
| A4 | 剔 rf | — | 4/6 | 4/6（不变） |
| A4.1 | 含 rf / 剔 rf | — | 7/10、5/6 | 7/10、5/6（不变） |

即：**canonical 只让 A4 的判据 1 从 5/10 抬到 6/10**（rf_only 子集 1/4→2/4 补正），
A4.1 的两口径读数跨机完全稳定；判据 2（random17/time 零显著回退）四组读数全部成立。

## 5. A4 vs A4.1：统一口径终值与方法 of record

两个口径的差别**只有 3 个 `DEFAULT_NO_OOF` 回退格计不计入**（`ROUTE_FAILED` 在 canonical 里为 0）：

- **fail-closed 口径**（脚本判据定义，`ROUTE_FAILED`/`DEFAULT_NO_OOF` 按丢失计）→ 报终值用这个；
- **CI 过零口径**（只要 `route ΔCI_lo>0` 就算保持，把回退臂自己产生的增量也记给路由）→ 只作披露并列。
  `experiments/LOG.md` 里 A4 的「8/10」属后一口径，产物 md 自报的「5/10」属前一口径。

| 路 | 读数 | 含 rf：判据1（fail-closed） | 含 rf：判据1（CI 口径） | 剔 rf：判据1（fail-closed / CI） | R 格 | family 显著回退 | random17 回退 | time 回退 | 判据1 | 判据2 |
|---|---|---|---|---|---|---|---|---|---|---|
| A4 (fusion_07) | m4 本地代跑 | 5/10 | 8/10 | 4/6 · 5/6 | 10 | 1 | 0 | 0 | 及格 | 成立 |
| A4 (fusion_07) | **win4070 canonical** | **6/10** | **9/10** | 4/6 · 5/6 | 10 | 2 | 0 | 0 | 及格 | 成立 |
| A4.1 (fusion_08) | m4 本地代跑 | 7/10 | 10/10 | 5/6 · 6/6 | 10 | 1 | 0 | 0 | 及格 | 成立 |
| A4.1 (fusion_08) | **win4070 canonical** | **7/10** | **10/10** | 5/6 · 6/6 | 10 | 1 | 0 | 0 | 及格 | 成立 |

（canonical 树自报同值：`gated_routing_v2_canonical/…_summary.md` 自报 6/10、
`gated_routing_v3_canonical/…_summary.md` 自报 7/10，与复算一致。）

凭回退得保持的 3 格（两口径之差）：`E. coli / ertapenem / logreg`、`E. coli / ertapenem / rf`、
`E. coli / meropenem / rf`（详见 `reconcile_summary.json` → `*.all_models.fallback_credit_cells`；
这 3 格在 A4/A4.1 的 m4 与 canonical 四个读数里完全同一套，说明其来源是**结构性单类 train 回退**
（DEFAULT_NO_OOF），不是机器漂移）。

**建议：方法 of record = A4.1（fusion_08，zs 否决路由），终值取 win4070 canonical，按 fail-closed 报。**

理由（同一台机、同一输入、同一判据定义下的可比读数）：

1. 判据 1 严格不劣：7/10 ≥ 6/10（CI 口径 10/10 ≥ 9/10；剔 rf 口径 5/6 ≥ 4/6）；
2. 上下文更干净：family 显著回退 1 格 vs A4 的 2 格，random17/time 两边都是 0；
3. 跨机稳定性更好：A4.1 的两口径读数在 m4 与 4070 上**完全一致**（7/10、10/10），
   而 A4 的判据 1 依赖 rf 行、跨机从 5/10 动到 6/10；
4. 两路判据 1/判据 2 都过，选 A4.1 不产生「为挑数而换方法」的嫌疑——它是预注册序列上的
   后一级（zs 否决），且在更严格口径下更高。

引用纪律：终值一律带 canonical 出处与 fail-closed 口径；CI 口径 8/10、9/10、10/10 只作为
**披露的替代计数**并列写出，不再单独成文；`DEFAULT_NO_OOF` 覆盖缺口（time 3 格、
family 6 格、全表 12 格）照旧披露，不作「无回退」的正面证据。

## 6. 改标落地与产物齐整校验（本会话终态）

- `deliver.sh` 本会话实跑一次成功（镜像 status/progress/logs → 按 DONE 闸门 rsync 十树 →
  reconcile → report_md → annotate），全程未绕闸门、未手工塞数。
- `annotate.py --apply` 幂等重放（`ANNOTATION_MANIFEST.json`，written_at 2026-11-03T16:12:56Z）：
  canonical 树 = 标题后插 canonical 状态块 + 替换脚本硬编码 pending 字样 + provenance 增
  `rf_canonical_status` 等键并**按文件自身 ensure_ascii 风格回写**；
  m4 本地树 = 标题后指针行（旧值逐字保留）。provenance 里脚本原串保留于
  `canonical_machine_script_label` / `rf_xgb_canonical_status_script_label`。
- **C4 落地引起的改标增量（本轮唯四的已跟踪文件变化，未 commit）**：
  `results/irreducibility/irreducibility.md`（指针行「canonical 复跑未产出」→「canonical 读数见
  `results/irreducibility_canonical/`」）、`irreducibility.md.sha256`、`provenance.json`
  （`rf_canonical_status` → `m4_local_stand_in_superseded_by_canonical_win4070 (2026-11-02)`）、
  `provenance.json.sha256`——annotate 的 `KNOWN_LOCAL_STATUSES` 刷新分支自动完成，数字未动。
  对应地 `irreducibility_canonical/` 的 md 头部换成 canonical 状态块、provenance 插
  `supersedes_m4_local_dir`，C4 md 里「rf 行标注 pending_canonical_win4070（…SSH 恢复后可远端复核）」
  一句改为「rf 行为 win4070 canonical」表述（只改状态字样）。
- **canonical 十树残留在制品内的 pending 字样 = 0**（manifest `residual_labels` 只命中 m4 本地树——
  那是当轮 m4 执行时写下的真话，红线要求逐字保留；`docs/known_issues.md` 与 `docs/*.md`
  经 grep 复核**本无** pending canonical 字样，无需同步）。
- CSV 的 `canonical_status` **数据列**不改写（改了破坏与脚本输出的可复现一致性），以目录级
  provenance 为准；`routing_definition.json`（pre-run 冻结契约）不改不重签。
- **齐整校验（本会话，m4 侧逐件验签）**：十棵 canonical 树 **156 件 = 78 产物 + 78 sidecar，
  全部通过、无缺 sidecar**——`gated_routing_v2_canonical` 14、`gated_routing_v3_canonical` 14、
  `early_warning_canonical` 16、`early_warning_curve_canonical` 22、`zs_rescue_struct_canonical` 10
  （4070 原始树 9 件、缺 `zs_rescue_eval.md` sidecar，属 zs_09 生成器只签数据件的惯例；
  annotate 的 `mirror_sidecar` 分支按 m4 对照树补齐重签后为 10）、`era_matched_canonical` 14、
  `multi_family_holdout_canonical` 14、`head_start_canonical` 14、`rescue_dose_response_canonical` 18、
  `irreducibility_canonical` 20。
- 锚链 sha256 交叉链接核验见 §2.4 末（MF/HS/C42 消费的锚点文件与 canonical 树实算一致）。
- 脚本自报判据与 `reconcile.py` 复算一致：A4 6/10、A4.1 7/10、B4b gates 33/33 + 97/99、
  C42 `anchor_checks` 全 ok=true 且 `provenance.json` 与 CSV 对得上。
- 工作区状态：`git diff` 仅上述 4 个 irreducibility 文件；未 commit、未 push；
  `experiments/LOG.md` 未写（红线）。

## 7. 遗留 / 需主 agent 决定

1. **of-record 认可（两项，需主 agent 拍板）**：
   ① **B4b/C4 认 lane C 同机锚点链产物**：本报告与改标已按路线 ① 落地——same-box 前提被恢复
      而非放宽，logreg 硬闸 33/33、C42 锚检查全绿，锚点漂移逐格披露且零显著性翻转（§2.6），
      m4 本地值逐字留档；
      （不认的替代路线：把 of-record 留在 m4 本地值、rf 行继续标 pending——现在需要主动改回，
      请显式决定；放宽 `REPRO_TOL` 属改预注册口径，本批未做、不建议 agent 做。）
   ② **方法 of record = A4.1（§5 建议）**。
2. **`experiments/LOG.md` 未写**（红线）：需主 agent 落条目——A4 判据 1 终值 5/10(本地)→**6/10(canonical)**、
   A4.1 **7/10(canonical)**、口径差根源 = 3 个 DEFAULT_NO_OOF 回退格；方法 of record = **A4.1**（若认可）；
   B4b 同机锚点链说明（含「跨机 logreg/lbfgs 不可位级复现」这条机器结论，§2.2）；
   **C4 canonical 结论不动**（protocol/logreg 层逐位不变，full 层 knn 臂漂移已披露，§3.3）；
   B4a.2 预警翻转丢失一格（0.879→0.675，§4.1）作为敏感性注记。
3. **A4/A4.1 多 seed（45-49）跑不了**：`fusion_07/08` main() 硬门 `seeds must stay (42,43,44)`、
   `n_boot` 钉死 10000（收窄两格 CI 属改预注册口径）。**未拍板，勿跑。**
4. `time` 折 3 格覆盖缺口（DEFAULT_NO_OOF）与 family 6 格照旧遗留，不是本批能修的（结构性单类 train）。
5. **采纳 lane C 的 B4b 后的两处下游**（本会话未动、未声称已核）：
   `experiments/rescue_lineage_catalog.py:45` 把 `results/rescue_dose_response/per_genome_scores.csv`
   写成硬默认输入——若 B4b 改认 lane C 值，需先把 canonical 的 per-genome 表顶到该路径
   （或给脚本加只改输入路径的 CLI 参数）再重跑 lineage catalog；
   `--mode confirm`（写 `results/prereg_confirm/`）与 dose 走同一段 logreg 硬闸
   （`rescue_dose_response_eval.py:715-718`），若要用同机锚点重算确认性判定，
   需照 lane C 的隔离树方式再跑一次。
6. **win4070 工作物**（of-record 认可后可清）：`~/rf_canonical_snapshots/20261102/`
   （对账期别删——现对账已完成，等主 agent 认可 §7 第 1 条后删）；`~/rf_chain/`
   （lane C 隔离树，产物已 staged+回传+验签，可删）；
   `~/amr-plm/logs/rf_canonical_20261102/D4_input_bytecheck/`（验证临时输出，可删）。
7. 4070 上 `render_progress.sh` 守护随机器重启停摆，现无长跑、无需重起；
   若再派长跑，按红线 `nohup` + `status/*.status` 权威 + 60 s 渲染守护。
8. `status/B4B.status`/`C4.status` 的 FAILED 记录保留不删（失败留证；重跑原位 lane B 命令
   在 m4 锚下必然复现同一失败，勿重试）。

## 8. 复算方式

```bash
cd "/Users/lessray/Desktop/kimi code/amr-plm"
bash logs/rf_canonical_20261102/tools/deliver.sh      # 镜像状态 → 按 DONE 收菜 → 对账 → 表格 → 改标（全幂等）
# 或分步：
.venv/bin/python logs/rf_canonical_20261102/tools/reconcile.py --out-dir results/rf_canonical_v20261102
.venv/bin/python logs/rf_canonical_20261102/tools/report_md.py
.venv/bin/python logs/rf_canonical_20261102/tools/annotate.py          # dry-run
.venv/bin/python logs/rf_canonical_20261102/tools/annotate.py --apply  # 只改标签，数值不动
```

- 判据复算口径：`reconcile.py::readout` 双列（fail-closed `rescue_rate` / CI 过零
  `rescue_rate_ci_convention`），能复现 A4 的 5/10 与 8/10 双口径；
  翻转检测 = `verdict_flips`（(ci_lo,ci_hi) 跨零类别 sig+/sig-/ns）。
- 工具修正记录（本会话）：`report_md.py::c4_section` 的 merge 键 `scope` → `scope×species×drug`
  （NaN 键先填 `__NA__`）+ 行数守卫 + 节标题改中性表述。修正只影响自动表渲染，不影响任何数据。
- `tools/laneC.sh` 为 lane C 权威副本（staged 判据已修，sha256 `fac49547…`，快照同值
  `logs/rf_canonical_tools_snapshot_20261103/laneC.sh`；本会话已推回 4070 同名路径）；
  `deliver.sh` 第 0 步的 logs 镜像会覆盖 `logs/rf_canonical_20261102/laneC.sh`（4070 侧旧版），
  若需重跑 lane C 前对照，从 tools/ 或快照恢复。
- 只读探针（重算单格、不落文件）：`tools/probe_b4b_cell.py <REPO> [arm] [species] [drug] [model]`；
  输入字节核对器：`tools/inputcheck.sh <REPO>`（22 件输入逐一打 sha256 前 16 位）。

本报告自身的哈希：`RECONCILE_REPORT.md.sha256`（`<sha256>␣␣RECONCILE_REPORT.md`，basename 无路径）。
