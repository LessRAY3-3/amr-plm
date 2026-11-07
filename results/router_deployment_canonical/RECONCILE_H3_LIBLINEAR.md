# H3 canonical（部署回放）· logreg 求解器 liblinear 复跑对账（RECONCILE_H3_LIBLINEAR）

- 生成：2026-11-07T17:59:01Z（本脚本 `logs/h3_dual_20261108/tools/reconcile_h3_canonical.py`，读数一律 `float_precision="round_trip"` 读回）。
- 机器分署：origin = **m4air**（Apple M4 / Accelerate / python 3.12.14）；跨机 = **win4070**（Ubuntu 24.04 + conda env `amr` / OpenBLAS / x86_64 i7-12800HX）。两机 sklearn 1.9.1、scipy 1.18.1、numpy 2.5.3 同版。
- 容差未改：artifact 闸 1e-9、arm/drift 闸 1e-6、对旧 lbfgs canonical B4a 的披露闸 2e-3。判定口径未改：fail-closed，闸不过即零产物。
- 红线：**未 git commit/push**；`test_ci_hygiene.py` 白名单未动；旧产物（`results/router_deployment/`、`models/rescue_router_early_warning`、`results/early_warning*`、既有 `m4_origin/`/`m4_gated/`）一件未覆盖；主表与救援判定的 logreg 仍是 of-record `lbfgs`。

## 0. 结论

- **FAIL-CLOSED · canonical 未达成**。未过项：no_win4070_products(fail-closed)、win4070_artifact_match@1e-9(log)、win4070_arm_gate@1e-6(log)。
- **dual 变体跨机逐位一致：否。** 两机构造的 `(X_tr, y)` 逐位相同，但 liblinear dual 的系数两机最多差 1100/1152（embedding 臂）、122/151（presence 臂） bit（相对差 ~1e-15；primal 同一量级 867/1152）；把 m4 的同一组系数套到两机各自的 test 矩阵，稠密 embedding 臂的概率仍差 255/279 bit（`dgemv` 归约顺序），稀疏 presence 臂 0–1 bit。**这是 BLAS 层的地板**，任何 sklearn logreg 解算器（含 newton-cholesky）都绕不开，详见 §4。
- **两道闸的实测读数**：同机两相 artifact 闸 —— m4 origin 0.000e+00 PASS、m4 gated 0.000e+00 PASS、1e-6 arm 闸 PASS；跨机 —— win4070 artifact 1.095e-03 FAIL、arm FAIL（失败项逐条见 §3；logreg 自身最大 1.460e-03，其余来自 rf）。**跨机那道闸没有任何一轮通过**，因此零产物（fail-closed）。
- **同机两相也不逐字节**：m4 origin vs gated 逐字节相同 6/11 件（`.gz` 容器带写入时刻，本身不可比；`alert_list`/`hit_rates` 的分数差最大 1.110e-16），artifact 闸按 AUROC 判等所以读 0.0。原因是 rf 的 `n_jobs=-1` 概率累加顺序（§4.6），与 logreg 求解器无关。
- **本目录的 m4_dual_origin/ 与 m4_dual_gated/ 不是 canonical 产物**：它们只证明「m4 侧自家两道闸能过」，跨机那一半没过。H3 的 canonical 仍然没有。
- **撤回前一轮产品里的一句话**：`m4_origin/deploy_report.md` 与 `m4_gated/deploy_report.md`（primal liblinear 线，先前生成）写有「liblinear 单线程坐标下降、不依赖 BLAS 归约顺序，m4 与 win4070 逐位一致」。本轮两机探针（§4.2–4.3）**证否**该表述：系数与稠密臂打分两机都不逐位；那两份报告的其余读数（m4 侧闸读数 0.0、anchor 表）仍有效，但引这句时以本文件为准。
## 1. 本轮唯一的代码改动（求解器 opt-in 扩到 dual 变体）

| 文件 | 改动 | 对既有口径的影响 |
|---|---|---|
| `scripts/16_kmer_baseline.py` | `LOGREG_MAX_ITER` 增 `liblinear_dual: 5000`；`LIBLINEAR_SOLVERS` 元组；`get_model` 对 `liblinear_dual` 传 `solver="liblinear", dual=True`；`fit_input` 的 int32 重索引覆盖两个 liblinear 变体 | 默认仍 `lbfgs`/`max_iter=2000`，主表零变化 |
| `experiments/router_deployment_replay.py` | `LOGREG_SOLVERS` 增 `liblinear_dual`；provenance 增 `thread_env`（线程数是逐位复现的前提）；报告披露求解器口径与线程环境 | 默认线不变（`--logreg-solver` 未给时仍 `liblinear`） |
| `tests/test_statistical_guards.py` | dual 变体的 factory / 矩阵重索引断言（默认 lbfgs 不动、C 与 random_state 不变、rf/xgb 不受影响） | 纯新增断言 |

不变式（本线沿用）：`C=1.0`、`random_state=seed`、`max_iter` lbfgs 2000 / liblinear 5000、`tol` 仍 sklearn 默认 1e-4；`36_rescue_router_predict.py` 的 `bundle_meta.json` 记 `logreg_solver`，`RouterBundle` 载入时求解器与本进程不一致即 fail-closed 拒绝混口径。

## 2. m4air（origin 机）：首跑自产锚点 + 带锚点复跑

| 运行 | 作用 | artifact 闸（1e-9） | 1e-6 arm 闸 | 线程 |
|---|---|---|---|---|
| `origin` | 首跑，自产本线 anchor（arm 闸行记 SKIP） | max|Δ| 0.000000000000 PASS | SKIP(origin) | `OMP_NUM_THREADS=1, OPENBLAS_NUM_THREADS=1, MKL_NUM_THREADS=1, VECLIB_MAXIMUM_THREADS=1, NUMEXPR_NUM_THREADS=1` |
| `gated` | 带 anchor 复跑（同机两相闸） | max|Δ| 0.000000000000 PASS | PASS | `OMP_NUM_THREADS=1, OPENBLAS_NUM_THREADS=1, MKL_NUM_THREADS=1, VECLIB_MAXIMUM_THREADS=1, NUMEXPR_NUM_THREADS=1` |

说明：本目录 `m4_dual_origin/deploy_report.md` 与 `m4_dual_gated/deploy_report.md` 由当时版本的脚本生成，其中「单机内逐位可复现」严格指**求解器 / 拟合**（探针两次重跑系数与概率 0 bit；两相 bundle 的 cell 模型逐位相同）；**产物整表并不逐字节相同**（`alert_list` / `hit_rates` 的分数差 ≤2.3e-16，`hit_rates.csv` 因此字节不同），原因见 §4.6 的 rf `n_jobs=-1`。

闸逐行读数（含非致命的披露行）：

| 闸 | 模型 | 容差 | 比对数 | 最大偏差 | 结果 | 运行 |
|---|---|---|---|---|---|---|
| `b4a_ref:SKIPPED(origin_run_emits_anchor)` | logreg,rf,xgb | 1e-06 | 0 | 0.000000e+00 | SKIP(首跑·自产锚点) | `origin` |
| `prior_canonical_lbfgs_B4a_logreg_disclosure:auroc_presence` | logreg | 0.002 | 6 | 3.170732e-01 | FAIL(4 格)·披露 | `origin` |
| `prior_canonical_lbfgs_B4a_logreg_disclosure:auroc_embedding` | logreg | 0.002 | 6 | 6.096491e-01 | FAIL(2 格)·披露 | `origin` |
| `prior_canonical_lbfgs_B4a_rf_disclosure:auroc_presence` | rf | 0.002 | 6 | 0.000000e+00 | PASS·披露 | `origin` |
| `prior_canonical_lbfgs_B4a_rf_disclosure:auroc_embedding` | rf | 0.002 | 6 | 5.967720e-03 | FAIL(1 格)·披露 | `origin` |
| `prior_canonical_lbfgs_B4a_xgb_disclosure:auroc_presence` | xgb | 0.002 | 6 | 0.000000e+00 | PASS·披露 | `origin` |
| `prior_canonical_lbfgs_B4a_xgb_disclosure:auroc_embedding` | xgb | 0.002 | 6 | 0.000000e+00 | PASS·披露 | `origin` |
| `m4_dual_anchor:auroc_presence` | logreg,rf,xgb | 1e-06 | 18 | 0.000000e+00 | PASS | `gated` |
| `m4_dual_anchor:auroc_embedding` | logreg,rf,xgb | 1e-06 | 18 | 0.000000e+00 | PASS | `gated` |
| `prior_canonical_lbfgs_B4a_logreg_disclosure:auroc_presence` | logreg | 0.002 | 6 | 3.170732e-01 | FAIL(4 格)·披露 | `gated` |
| `prior_canonical_lbfgs_B4a_logreg_disclosure:auroc_embedding` | logreg | 0.002 | 6 | 6.096491e-01 | FAIL(2 格)·披露 | `gated` |
| `prior_canonical_lbfgs_B4a_rf_disclosure:auroc_presence` | rf | 0.002 | 6 | 0.000000e+00 | PASS·披露 | `gated` |
| `prior_canonical_lbfgs_B4a_rf_disclosure:auroc_embedding` | rf | 0.002 | 6 | 5.967720e-03 | FAIL(1 格)·披露 | `gated` |
| `prior_canonical_lbfgs_B4a_xgb_disclosure:auroc_presence` | xgb | 0.002 | 6 | 0.000000e+00 | PASS·披露 | `gated` |
| `prior_canonical_lbfgs_B4a_xgb_disclosure:auroc_embedding` | xgb | 0.002 | 6 | 0.000000e+00 | PASS·披露 | `gated` |

## 3. win4070（跨机）：单线程 liblinear_dual

- **本轮 4070 零产物（fail-closed）**：闸不过即不写任何产物，读数只在 `logs/h3_dual_20261108/win4070_dual_run1.log` 里。

| 闸 | 模型 | 容差 | 比对数 | 最大偏差 | 结果 |
|---|---|---|---|---|---|
| `m4_dual_anchor:auroc_embedding` | logreg,rf,xgb | 1e-06 | 18 | 0.005967720060 | FAIL(3 格) |
| 工件 vs 本机 route AUROC | — | 1e-09 | 15 | 0.001094890511 | FAIL |

- `m4_dual_anchor:auroc_embedding` 失败格：`cefotaxime/logreg` run=0.437226277372 vs ref=0.438686131387；`ceftazidime/logreg` run=0.335006103350 vs ref=0.335921605859；`ceftazidime/rf` run=0.877627831276 vs ref=0.883595551336。
- artifact 闸失败：`Escherichia coli/cefotaxime/logreg: artifact=0.460583941606 canonical=0.459489051095`。
- artifact 闸失败：`Escherichia coli/ceftazidime/logreg: artifact=0.264580225146 canonical=0.264003797640`。

同一台 4070 上此前的两轮（primal liblinear，`logs/h3_liblinear_20261108/logs/run3.log` / `run4_threads1.log`）作为对照，判据与容差未变：

| 轮次 | 求解器 | 线程 | artifact 闸（1e-9） | 1e-6 arm 闸 | 结局 |
|---|---|---|---|---|---|
| run3 | `liblinear`（primal） | 默认（OpenBLAS 多线程） | FAIL 1.70e-03（3 格 logreg） | FAIL 5.97e-03（rf 1 格 + logreg 4 格） | rc=1，零产物 |
| run4 | `liblinear`（primal） | 单线程 | FAIL 1.70e-03（同 3 格） | PASS | rc=1，零产物 |
| run1（本轮） | `liblinear_dual` | 单线程 | FAIL 0.001094890511 | FAIL 0.005967720060 | rc=1，零产物 |

三轮合起来的读法是：**线程数先动 arm 闸**（多线程下 4070 连 rf 的臂表都漂到 5.97e-3），**换求解器再动 artifact 闸的失败格**（primal 失败 3 格、dual 失败 2 格，且失败格集合不同），**但没有任何一轮同时过两道闸**。所以「换 liblinear 变体」解决不了跨机复现：残差不在求解器里。

## 4. 机制证据（solver probe，两机同跑）

探针：`logs/h3_liblinear_20261108/tools/solver_probe.py`；读数落 `reconcile/solver_probe_*.json`。

### 4.1 输入逐位相同

`E. coli / {cefotaxime, ceftazidime} × {presence, embedding}` 四组 `(X_tr, y)` 的 sha256 两机全等（`data_digests` 全 `same`）——差异不来自数据通路。

### 4.2 系数差末位

| 臂 | 系数向量 bit 差 | 相对差 |
|---|---|---|
| `cefotaxime|embedding|dual|coef` | 1100/1152 | 9.29e-16 |
| `cefotaxime|embedding|primal|coef` | 867/1152 | 5.55e-15 |
| `cefotaxime|presence|dual|coef` | 122/151 | 3.54e-16 |
| `cefotaxime|presence|primal|coef` | 140/151 | 1.06e-15 |
| `ceftazidime|embedding|dual|coef` | 1093/1152 | 1.58e-15 |
| `ceftazidime|embedding|primal|coef` | 1011/1152 | 1.98e-15 |
| `ceftazidime|presence|dual|coef` | 125/158 | 2.58e-16 |
| `ceftazidime|presence|primal|coef` | 155/158 | 1.08e-15 |

`n_iter_` 两机完全一致（primal presence 8 / embedding 6；dual 17–24 / 13），所以不是「换 basin」，是编译产物（liblinear C 代码在 ARM/x86 上的向量化与 FMA 收缩差异）带来的末位差。

### 4.3 打分路径也有末位差

把 **m4 的同一组系数**套到两机各自的 test 矩阵：presence 臂（稀疏 matvec）1 bit 差，embedding 臂（740×1152 稠密 float32→float64 的 `dgemv`）最多 255 bit 差。**这一项与解算器无关**。

### 4.4 并列分数把末位差放大成 1e-3

| 格 | AUROC | 不同分数值个数 | 分数区间宽度 | 最大分并列占比 |
|---|---|---|---|---|
| `cefotaxime|embedding|dual` | 0.438686 | 9 | 2.91e-03 | 0.3584% |
| `cefotaxime|embedding|primal` | 0.438686 | 9 | 2.91e-03 | 0.3584% |
| `cefotaxime|presence|dual` | 0.870803 | 33 | 1.86e-01 | 20.0717% |
| `cefotaxime|presence|primal` | 0.870803 | 33 | 1.86e-01 | 20.0717% |
| `ceftazidime|embedding|dual` | 0.335922 | 10 | 2.70e-03 | 0.4049% |
| `ceftazidime|embedding|primal` | 0.335922 | 10 | 2.70e-03 | 0.4049% |
| `ceftazidime|presence|dual` | 0.752170 | 38 | 1.75e-01 | 2.0243% |
| `ceftazidime|presence|primal` | 0.752170 | 38 | 1.75e-01 | 2.0243% |

logreg 的 embedding 臂在这些格上只有 9–10 个互不相同的分数值（247–279 个 test 基因组），分数区间仅 2.7e-3 宽：末位扰动把「原本恒等」的并列拆成有序，AUROC 的并列记分（0.5）随之改变，一格就移动 1e-3 量级。artifact 闸（1e-9）在**同一台机器**上要求两条拟合路径给出同一份排序，恰好卡在这个并列块上。

### 4.5 换解算器有没有用（`crossbox_probe.py`，两机同跑）

同一批真实 H3 格、同一 `(X, y)`（输入两机逐位相同）、同一 `C/max_iter`，三族 logreg 跨机对比：

| 解算器 | 系数 bit 差 | 概率 bit 差 | 该批格的最大 AUROC 差 |
|---|---|---|---|
| `lbfgs` | 2578/2613 | 978/1052 | 0.000949 |
| `newton-cholesky` | 2540/2613 | 816/1052 | 0.000000 |
| `liblinear_dual` | 2440/2613 | 856/1052 | 0.000000 |

（全族合计：系数 7558/7839 bit 差、概率 2650/3156 bit 差。）**newton-cholesky 不是替代方案**：它用稠密 Hessian + Cholesky 求解，同样落在 BLAS 上；上表的跨机系数 bit 差与 lbfgs 同量级（三者都在 93–99% 的系数上差至少 1 bit），三条路都过不了「逐位」这条线。

### 4.6 rf 的跨机/跨进程不稳定（与 logreg 求解器无关）

| 对比 | rf `n_jobs=-1` | rf `n_jobs=1` |
|---|---|---|
| 4070 同机重跑（概率 bit 差） | 369/1052 | 0/1052 |
| 跨机（概率 bit 差） | 585/1052 | 526/1052 |

`n_jobs=-1` 时 sklearn 用多线程把 200 棵树累加进同一个数组，累加顺序不固定 → 同机重跑就能差 1 ULP；`n_jobs=1` 时同机逐位可复现。但**跨机即使 `n_jobs=1` 也不逐位**（树的分裂阈值在并列处由平台相关的排序/分区决定），这正是旧线把 rf 定为 `pending_canonical_win4070`（只披露不致命）的原因。

## 5. 口径对账：liblinear_dual（本线）vs lbfgs（旧 H3 树 / 主表口径）

同机 m4、同 seed、同 C：**6/17 个指标列移动，max|Δ| = 0.6096**。全部位移只来自 logreg；rf/xgb 的 B4a 列在两树间逐位相同（本线 rf/xgb 不受 `AMR_LOGREG_SOLVER` 影响）。

| 列 | 比对数 | max|Δ| | 移动值 | 超 1e-6 |
|---|---|---|---|---|
| auroc | 264 | 0.60964912 | 11 | 11 |
| auroc_embedding | 264 | 0.60964912 | 12 | 12 |
| auroc_route | 264 | 0.35191638 | 12 | 12 |
| auroc_artifact | 264 | 0.35191638 | 12 | 12 |
| auroc_presence | 264 | 0.31707317 | 16 | 16 |
| auroc_embedding_zs | 264 | 0.00145985 | 4 | 4 |
| n_train | 264 | 0.00000000 | 0 | 0 |
| n_missing_embedding | 264 | 0.00000000 | 0 | 0 |
| test_frac_oov_any | 264 | 0.00000000 | 0 | 0 |
| n_test | 264 | 0.00000000 | 0 | 0 |
| test_novel_family_frac_median | 264 | 0.00000000 | 0 | 0 |
| test_frac_novel_family_any | 264 | 0.00000000 | 0 | 0 |
| n_test_groups | 264 | 0.00000000 | 0 | 0 |
| n_test_S | 264 | 0.00000000 | 0 | 0 |
| n_test_R | 264 | 0.00000000 | 0 | 0 |
| n_train_R | 264 | 0.00000000 | 0 | 0 |
| n_oof_splits | 264 | 0.00000000 | 0 | 0 |

位移最大的一批格（每格只列一次，取其最大 |Δ| 列）：

| species | drug | model | 列 | lbfgs | liblinear_dual | |Δ| | n_test_R/S |
|---|---|---|---|---|---|---|---|
| Escherichia coli | ampicillin | logreg | auroc | 0.135965 | 0.745614 | 0.609649 | 228/1 |
| Escherichia coli | meropenem | logreg | auroc_artifact | 0.324042 | 0.675958 | 0.351916 | 1/287 |

位移集中在「测试侧少数类只有 1 个基因组」的退化格：AUROC 等于那一个基因组的排名，分数一动整格就跳 0.3–0.6。**指标列**里可报告格（min(n_R, n_S) >= 2）的最大位移是 ≤1e-6（无移动）；但 **paired（Δ + CI）列**在可报告格里也会动，最大 0.713923——因为路由参数本身随臂分数变（下表 `t`/`oof_*` 移动），Δ 不是臂 AUROC 的线性函数。

类别翻转的格（`significance_classes.csv`）：

| species | drug | model | route 类别 | embedding 类别 |
|---|---|---|---|---|
| Escherichia coli | cefotaxime | logreg | regressed → uncertain | uncertain → uncertain |
| Escherichia coli | meropenem | logreg | regressed → improved | regressed → improved |

### 5.1 显著类别重算（Δ(route−presence) / Δ(embedding−presence) 的 CI 类别）

| model | 口径 | 有 CI 的格 | 显著回退 | 显著改进 | 不确定 | Δ 中位 |
|---|---|---|---|---|---|---|
| logreg | lbfgs_old | 6 | 4 | 2 | 0 | -0.2736 |
| rf | lbfgs_old | 6 | 2 | 3 | 1 | 0.0920 |
| xgb | lbfgs_old | 6 | 2 | 2 | 2 | -0.0222 |
| logreg | liblinear_dual_m4 | 6 | 2 | 3 | 1 | -0.0035 |
| rf | liblinear_dual_m4 | 6 | 2 | 3 | 1 | 0.0920 |
| xgb | liblinear_dual_m4 | 6 | 2 | 2 | 2 | -0.0222 |

- 类别翻转：route **2** 格（logreg 2 格、rf/xgb 0 格）、embedding **1** 格；逐格见 `reconcile/significance_classes.csv`。**引用 H3 的 logreg 读数时必须同时给出求解器口径**：旧树那句「6 个可评格里 4 格显著回退」在新口径下要按上表重述。

### 5.2 学到的路由参数 / 决策档 / 命中率

| 参数 | 比对数 | 移动数 | max|Δ| |
|---|---|---|---|
| `n_train` | 54 | 0 | 0.00000000 |
| `n_test` | 54 | 0 | 0.00000000 |
| `n_train_R` | 54 | 0 | 0.00000000 |
| `n_test_R` | 54 | 0 | 0.00000000 |
| `n_test_S` | 54 | 0 | 0.00000000 |
| `n_test_groups` | 54 | 0 | 0.00000000 |
| `test_frac_novel_family_any` | 54 | 0 | 0.00000000 |
| `test_novel_family_frac_median` | 54 | 0 | 0.00000000 |
| `test_frac_oov_any` | 54 | 0 | 0.00000000 |
| `n_oof_splits` | 54 | 0 | 0.00000000 |
| `t` | 54 | 6 | 0.12500000 |
| `oof_lead_e_minus_p` | 45 | 15 | 0.29149990 |
| `margin` | 54 | 0 | 0.00000000 |
| `oof_auroc_best` | 45 | 15 | 0.05494505 |
| `oof_auroc_presence` | 45 | 15 | 0.05082418 |
| `oof_auroc_embedding` | 45 | 15 | 0.30655613 |
| `oof_novelty_min` | 45 | 0 | 0.00000000 |
| `oof_novelty_max` | 45 | 0 | 0.00000000 |
| `oof_novelty_mean` | 45 | 0 | 0.00000000 |
| `oof_frac_novelty_gt_0` | 45 | 0 | 0.00000000 |
| `n_grid` | 54 | 0 | 0.00000000 |
| `n_argmax` | 54 | 6 | 2.00000000 |
| `oof_auroc_route` | 45 | 15 | 0.05494505 |
| `sec_thr_mut` | 54 | 0 | 0.00000000 |
| `sec_thr_pm` | 54 | 0 | 0.00000000 |
| `sec_thr_delta` | 54 | 0 | 0.00000000 |
| `sec_canon_delta_oof` | 45 | 15 | 0.29149990 |
| `sec_oof_auroc_route` | 45 | 15 | 0.05494505 |
| `sec_n_zs_oof` | 54 | 6 | 3.00000000 |
| `sec_n_grid_secondary` | 54 | 0 | 0.00000000 |
| `sec_oof_auroc_embedding` | 45 | 15 | 0.30655613 |
| `sec_oof_auroc_embedding_zs` | 45 | 15 | 0.06955684 |
| `sec_oof_lead_zs_minus_e` | 45 | 15 | 0.30808081 |

| 决策档 | 旧 lbfgs 行数 | 本线行数 | Δ |
|---|---|---|---|
| IN_DISTRIBUTION | 458 | 341 | -117 |
| NOVEL_DETECTED | 5422 | 5539 | 117 |
| STRUCTURAL_GAP | 7056 | 7056 | 0 |

| model | scope | route_q TP/FP | recall | precision | FPR | 旧 lbfgs TP/FP |
|---|---|---|---|---|---|---|
| logreg | all_cells | 59/81 | 0.0779 | 0.4214 | 0.0971 | 55/85 |
| logreg | reportable_trusted | 36/22 | 0.0814 | 0.6207 | 0.1719 | 32/26 |
| rf | all_cells | 74/66 | 0.0978 | 0.5286 | 0.0791 | 74/66 |
| rf | reportable_trusted | 50/8 | 0.1131 | 0.8621 | 0.0625 | 50/8 |
| xgb | all_cells | 78/62 | 0.1030 | 0.5571 | 0.0743 | 78/62 |
| xgb | reportable_trusted | 55/3 | 0.1244 | 0.9483 | 0.0234 | 55/3 |

## 6. 跨机数值对账（m4_dual_gated vs win4070_dual）

- **4070 无产物**（fail-closed），所以「m4_gated vs win4070」的逐列/逐文件对账在本轮**没有对象可对**；跨机只有闸读数（§3）与探针级证据（§4）。
- 可对的是**同机两相**：`reconcile/parity_cells.csv` 的 `same_box_two_phase:*` 行给出逐列 max|Δ|（最大 1.110e-16），逐字节比对见 `reconcile/parity_files.csv`（6/11 件相同）。
- 若要按「跨机数值对账」推进，须先让 4070 那一轮过闸（策略见 §8），否则该表永远为空——这正是 fail-closed 的语义。

## 7. 产物清单与校验

| 路径 | 内容 |
|---|---|
| `results/router_deployment_canonical/m4_dual_origin/` | 14 件产物 + 每件 `.sha256` sidecar（+ `bundle/`），logreg solver `liblinear_dual` |
| `results/router_deployment_canonical/m4_dual_gated/` | 14 件产物 + 每件 `.sha256` sidecar（+ `bundle/`），logreg solver `liblinear_dual` |
| `results/router_deployment_canonical/win4070_dual/` | 无（fail-closed，零产物） |
| `b4a_anchor_m4_dual.csv(.sha256)` | 本线 1e-6 arm 闸的 m4 锚点（origin 首跑自产） |
| `reconcile/` | 全部机器可读读数（gate/parity/shift/flip/params/tier/probe） |

复算：

```bash
# m4air：首跑自产 anchor（线程 pin 1），再带 anchor 复跑
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
VECLIB_MAXIMUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
  .venv/bin/python experiments/router_deployment_replay.py \
  --logreg-solver liblinear_dual \
  --out-dir results/router_deployment_canonical/m4_dual_origin \
  --bundle-dir results/router_deployment_canonical/m4_dual_origin/bundle \
  --emit-anchor results/router_deployment_canonical/b4a_anchor_m4_dual.csv
#（第二相把 --emit-anchor 换成 --b4a-ref <anchor> --out-dir .../m4_dual_gated）
# win4070：隔离 chain tree + 同一 anchor（脚本自带 anchor sha 校验与 fail-closed）
ssh win4070 ~/rf_chain/h3_dual_20261108/h3_run_win4070_dual.sh run1
# 探针（两机同跑，证据 JSON 落 reconcile/）
bash logs/h3_liblinear_20261108/tools/probe_both.sh
.venv/bin/python logs/h3_dual_20261108/tools/crossbox_probe.py dump|compare ...
# 对账表与本文
.venv/bin/python logs/h3_dual_20261108/tools/reconcile_h3_canonical.py
```

## 8. 未完成项与需要拍板的三条路径

1. **判据层**：把跨机判据从「AUROC 1e-6 / 逐位」改成对并列稳健的口径（例如只在同一 bundle 上做 predict-only、或先做 tie-aware 秩比较）。改判据须明确批准，本轮未改。
2. **方法层**：为本线自建确定性打分（纯 float64、固定累加顺序、不调 BLAS），代价是本线 logreg 不再是 sklearn of-record 路径，须写进方法 of record 与 provenance。
3. **状态层**：维持 `results/router_deployment/` 的 m4 本地代跑标注（H3 继续没有 canonical），本目录只作为留档证据。

未做：rf/xgb 的跨机漂移（rf embedding 5.97e-3）不在本轮范围；主表 / 救援判定的 lbfgs 口径未动；`docs/report_draft*.md` 与 `README.md` 里引用 H3 数字的段落未改（须随本对账一并更新）。

