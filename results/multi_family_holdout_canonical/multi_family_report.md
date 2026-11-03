# 多家族留出复现：把 CTX-M 单家族发现升级为跨家族规律（B3）

> **canonical 状态（2026-11-02）**：（lane C 同机锚点）本目录 = win4070（canonical 机）用同一冻结输入复跑的**同机锚点**，供 B4b/C4 的 same-box 复现闸使用；m4 本地已发表读数原样保留在 `results/multi_family_holdout/`，两者逐格差异见 `results/rf_canonical_v20261102/`（`RECONCILE_REPORT.md`、`diff_*.csv`、`reconcile_summary.json`）。数值与容差、判据定义均未动。

**性质**：B2 受控实验（`results/era_matched/`）的直接复现扩展——era-matched 条件下家族新颖性触发救援目前只有 CTX-M 一个 held-out 家族（era_matched.md 遗留①）。本实验在**同款协议**（21 号 cell_rows、seeds 42/43/44、presence DictVectorizer、冻结 ESMC-600M 基因组嵌入、grouped paired bootstrap B=10,000、logreg 主读数）下新增 SHV 与 TEM 两个 era-matched 纯家族留出折，与 CTX-M 结果并列为跨家族复现表。**不改任何既有数字**：`data/processed/splits*/`、`results/era_matched/`、`results/embed_baseline/`、`results/ft_paired_delta/` 均只读；新切分四件套落 `results/multi_family_holdout/splits/`（32 号脚本、15 号冻结契约），评测产物全部落本目录。**非预注册**：复现判据在看新数之前写死于本脚本 （flip=ΔCI_lo>0、reportable、train_fragile、可信翻转规则见 docstring）。

## 0. 输入与 headline 自洽（fail-closed，先查后算）

| 检查项 | 期望（既有 headline） | 实测 | 判定 |
|---|---|---|---|
| family_ok_rows | 24 | 24 | PASS |
| family_flips | 10 | 10 | PASS |
| pip_tazo_rows | 1 | 1 | PASS |
| pip_tazo_presence | 0.145 | 0.145 | PASS |
| pip_tazo_embedding | 0.959 | 0.959 | PASS |
| time_ok_rows | 39 | 39 | PASS |
| time_flips | 6 | 6 | PASS |
| g4_time_superior | 0 | 0 | PASS |
| g4_time_equiv | 6 | 6 | PASS |
| g4_time_inferior | 1 | 1 | PASS |
| b2_em_logreg_ok_rows | 7 | 7 | PASS |
| b2_em_logreg_flips | 2 | 2 | PASS |
| b2_ertapenem_rows | 1 | 1 | PASS |
| b2_ertapenem_delta | 0.397 | 0.397 | PASS |
| b2_ertapenem_ci_lo | 0.199 | 0.199 | PASS |
| b2_pip_tazo_rows | 1 | 1 | PASS |
| b2_pip_tazo_delta | 0.544 | 0.544 | PASS |
| b2_pip_tazo_ci_lo | 0.169 | 0.169 | PASS |
| b2_em_era_quality_rows | 1 | 1 | PASS |
| b2_em_year_tvd | 0.089 | 0.089 | PASS |

## 1. 三个 era-matched 家族留出折

| 臂 | train 家族（pure） | test 家族（pure） | 窗口 | 稀释 | 切分 | 来源 |
|---|---|---|---|---|---|---|
| CTX-M（B2 引用） | TEM/SHV | CTX-M | 2003–2017 | 无 | `splits_era_matched/family_era_matched.npz` | 引用 `results/era_matched/paired_delta_era_matched.csv`（7 OK / 2 翻转） |
| SHV（新） | TEM/CTX-M | SHV | 1999–2019 | 无（pure SHV 1117，够量不稀释） | `multi_family_holdout/splits/family_era_matched_shv.npz` | 本实验 |
| TEM（新） | SHV/CTX-M | TEM | 1999–2020 | 无（pure TEM 2641，够量不稀释） | `multi_family_holdout/splits/family_era_matched_tem.npz` | 本实验 |

构造配方与 B2 完全一致（范围交集窗口 + 逐年 cap=⌈5×n_test⌉ + genome_id 字典序确定性选取 + 缺失年剔除 + 共携带体剔除），外加一道 shared-year-support 限制：capping 前两侧都限制到**共有年份支撑**，杜绝任何方向的时间外推（CTX-M 折不需要这道限制；pure TEM 有 6 个 1999 年基因组而 pure SHV/CTX-M 没有，若不裁剪会破坏不变式）。裁剪量已记入契约 `year_support_dropped`（SHV 臂 train 侧 6 个、TEM 臂 test 侧 6 个，均为 1999 年）。四件套契约（npz+csv+json+sha256 sidecar，schema_version 2、arrays_sha256、labels_sha256 与 15 号脚本一致）；重跑冻结逐位一致。

## 2. era 匹配质量（era 残余排查）

| arm | train 年份 | test 年份 | year TVD | test 质量落入 train 支撑 | 缺失年 (tr/te) |
|---|---|---|---|---|---|
| CTX-M (cited B2) | 2003–2017 | 2003–2017 | 0.089 | 1.000 | 0/0 |
| SHV (new) | 2000–2019 | 2000–2019 | 0.299 | 1.000 | 0/0 |
| TEM (new) | 2000–2020 | 2000–2020 | 0.313 | 1.000 | 0/0 |
| time | 1970–2017 | 2018–2022 | 1.000 | 0.000 | 0/0 |

两个新臂的 year-TVD（SHV 0.299、TEM 0.313）明显高于 CTX-M 臂的 0.089：cap=5 只给 train 每年封顶，不保证 train 年份边际贴住 test——新臂 train 池（TEM/CTX-M 或 SHV/CTX-M）在若干早年候选不足 5×n_test，封顶不生效，边际残差留在 0.30 量级。**这是诚实报告的 era 残余**，判读时注意两点：(i) Δ 是 paired 的，era 错配对 presence 与 embedding 两侧同等施压，本身造不出正 Δ；(ii) time 臂（TVD=1.0、家族全见过）不翻转、CTX-M 臂（TVD 0.09）翻转——era 轴与翻转的既有关系并不支持「新臂翻转=era 残余」的替代解释；反之若新臂不翻转，era 残余可能衰减信号，须与样本量、物种结构一并讨论（§6）。

## 3. novelty census（presence 是否真的全盲）

| 臂 | test 携带 novel-family OOV 比例 | train 词表键 | train 家族数 |
|---|---|---|---|
| CTX-M（B2 引用） | 1.000 | 239 | 26 |
| SHV（新） | 0.985 | 288 | 25 |
| TEM（新） | 0.989 | 244 | 26 |

三臂 test 的留出家族对 presence 词表几乎全盲：CTX-M 臂 1.000、SHV 臂 0.985、TEM 臂 0.989 的 test 基因组携带 novel-family OOV。新臂残余的非 novel 基因组（SHV 18 个 / TEM 24 个）逐个核过：或无任何 feature-eligible 呼叫（空词表，SHV 15 个），或只携带 train 已见的染色体点突变家族（如 CHR:ompK35）——留出 β-内酰胺酶家族本身对 presence 词表 100% 全盲，塌方空间与 CTX-M 臂同构。novel keys 见 novelty_census.json。

## 4. 逐格读数（logreg 主读数；status 照实标注）

### 4.1 SHV 留出（train pure TEM/CTX-M → test pure SHV）

| species | drug | n_train | n_test | R/S | presence | embedding | Δ | ΔCI | 状态 |
|---|---|---|---|---|---|---|---|---|---|
| Escherichia coli | ampicillin | 1584 | 84 | 84/0 | — | — | — | — | SINGLE_CLASS_TEST |
| Escherichia coli | aztreonam | 225 | 17 | 2/15 | 0.567 | 1.000 | +0.433 | [+0.000, +1.000] | OK |
| Escherichia coli | cefotaxime | 1829 | 100 | 21/79 | 0.554 | 0.833 | +0.279 | [+0.096, +0.442] | OK |
| Escherichia coli | cefpodoxime | 3 | 0 | 0/0 | — | — | — | — | UNAVAILABLE_CLASS_COUNTS |
| Escherichia coli | ceftazidime | 1794 | 100 | 21/79 | 0.595 | 0.922 | +0.327 | [+0.218, +0.428] | OK |
| Escherichia coli | ceftazidime/avibactam | 1 | 0 | 0/0 | — | — | — | — | UNAVAILABLE_CLASS_COUNTS |
| Escherichia coli | ceftriaxone | 119 | 1 | 1/0 | — | — | — | — | SINGLE_CLASS_TEST |
| Escherichia coli | ertapenem | 245 | 15 | 1/14 | 1.000 | 0.036 | -0.964 | [-1.000, -0.885] | OK |
| Escherichia coli | imipenem | 319 | 27 | 0/27 | — | — | — | — | SINGLE_CLASS_TEST |
| Escherichia coli | meropenem | 1533 | 74 | 0/74 | — | — | — | — | SINGLE_CLASS_TEST |
| Escherichia coli | piperacillin/tazobactam | 1765 | 100 | 6/94 | 0.429 | 0.574 | +0.145 | [-0.157, +0.426] | OK |
| Klebsiella pneumoniae | ampicillin | 3 | 389 | 388/1 | — | — | — | — | UNAVAILABLE_CLASS_COUNTS |
| Klebsiella pneumoniae | aztreonam | 3 | 295 | 127/168 | 0.857 | 0.587 | -0.270 | [-0.339, -0.201] | OK |
| Klebsiella pneumoniae | cefotaxime | 0 | 397 | 31/366 | — | — | — | — | UNAVAILABLE_CLASS_COUNTS |
| Klebsiella pneumoniae | cefpodoxime | 0 | 0 | 0/0 | — | — | — | — | UNAVAILABLE_CLASS_COUNTS |
| Klebsiella pneumoniae | ceftazidime | 3 | 833 | 155/678 | 0.822 | 0.531 | -0.291 | [-0.335, -0.247] | OK |
| Klebsiella pneumoniae | ceftazidime/avibactam | 0 | 0 | 0/0 | — | — | — | — | UNAVAILABLE_CLASS_COUNTS |
| Klebsiella pneumoniae | ceftriaxone | 2 | 350 | 124/226 | 0.862 | 0.578 | -0.284 | [-0.348, -0.222] | OK |
| Klebsiella pneumoniae | ertapenem | 1 | 155 | 6/149 | — | — | — | — | UNAVAILABLE_CLASS_COUNTS |
| Klebsiella pneumoniae | imipenem | 2 | 170 | 9/161 | — | — | — | — | UNAVAILABLE_CLASS_COUNTS |
| Klebsiella pneumoniae | meropenem | 3 | 851 | 9/842 | — | — | — | — | UNAVAILABLE_CLASS_COUNTS |
| Klebsiella pneumoniae | piperacillin/tazobactam | 3 | 357 | 89/268 | 0.764 | 0.539 | -0.224 | [-0.286, -0.164] | OK |

### 4.2 TEM 留出（train pure SHV/CTX-M → test pure TEM）

| species | drug | n_train | n_test | R/S | presence | embedding | Δ | ΔCI | 状态 |
|---|---|---|---|---|---|---|---|---|---|
| Escherichia coli | ampicillin | 336 | 1797 | 1752/45 | 0.469 | 0.373 | -0.096 | [-0.199, +0.011] | OK |
| Escherichia coli | aztreonam | 65 | 377 | 3/374 | 0.274 | 0.532 | +0.258 | [+0.122, +0.348] | OK |
| Escherichia coli | cefotaxime | 406 | 1966 | 18/1948 | 0.632 | 0.355 | -0.278 | [-0.461, -0.098] | OK |
| Escherichia coli | cefpodoxime | 2 | 0 | 0/0 | — | — | — | — | UNAVAILABLE_CLASS_COUNTS |
| Escherichia coli | ceftazidime | 374 | 2198 | 17/2181 | 0.617 | 0.502 | -0.115 | [-0.343, +0.119] | OK |
| Escherichia coli | ceftazidime/avibactam | 5 | 56 | 0/56 | — | — | — | — | UNAVAILABLE_CLASS_COUNTS |
| Escherichia coli | ceftriaxone | 85 | 193 | 4/189 | 0.563 | 0.521 | -0.042 | [-0.439, +0.482] | OK |
| Escherichia coli | ertapenem | 91 | 204 | 0/204 | — | — | — | — | SINGLE_CLASS_TEST |
| Escherichia coli | imipenem | 80 | 570 | 0/570 | — | — | — | — | SINGLE_CLASS_TEST |
| Escherichia coli | meropenem | 369 | 1679 | 1/1678 | 0.658 | 0.527 | -0.131 | [-0.154, -0.108] | OK |
| Escherichia coli | piperacillin/tazobactam | 404 | 1980 | 124/1856 | 0.438 | 0.547 | +0.109 | [+0.048, +0.170] | OK |
| Klebsiella pneumoniae | ampicillin | 479 | 2 | 2/0 | — | — | — | — | SINGLE_CLASS_TEST |
| Klebsiella pneumoniae | aztreonam | 370 | 2 | 1/1 | 0.500 | 0.500 | +0.000 | [+0.000, +0.000] | OK |
| Klebsiella pneumoniae | cefotaxime | 425 | 0 | 0/0 | — | — | — | — | UNAVAILABLE_CLASS_COUNTS |
| Klebsiella pneumoniae | cefpodoxime | 0 | 0 | 0/0 | — | — | — | — | UNAVAILABLE_CLASS_COUNTS |
| Klebsiella pneumoniae | ceftazidime | 936 | 2 | 1/1 | 0.500 | 0.500 | +0.000 | [+0.000, +0.000] | OK |
| Klebsiella pneumoniae | ceftazidime/avibactam | 2 | 0 | 0/0 | — | — | — | — | UNAVAILABLE_CLASS_COUNTS |
| Klebsiella pneumoniae | ceftriaxone | 435 | 1 | 0/1 | — | — | — | — | SINGLE_CLASS_TEST |
| Klebsiella pneumoniae | ertapenem | 46 | 1 | 0/1 | — | — | — | — | SINGLE_CLASS_TEST |
| Klebsiella pneumoniae | imipenem | 376 | 1 | 0/1 | — | — | — | — | SINGLE_CLASS_TEST |
| Klebsiella pneumoniae | meropenem | 948 | 2 | 0/2 | — | — | — | — | SINGLE_CLASS_TEST |
| Klebsiella pneumoniae | piperacillin/tazobactam | 443 | 2 | 0/2 | — | — | — | — | SINGLE_CLASS_TEST |

rf/xgb 参考：rf: SHV (new) 2/9、TEM (new) 3/9。xgb: SHV (new) 1/9、TEM (new) 0/9（参考，聚合以 logreg 为主）

## 5. 跨家族复现表（三臂并列，logreg status-OK 行）

| arm | species | drug | n_train (R) | n_test (R/S) | presence | embedding | Δ | ΔCI | flip | reportable | train fragile | 判定 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| CTX-M (cited B2) | Escherichia coli | ampicillin | 968 (953) | 250 (249/1) | 0.410 | 0.129 | -0.281 | [-0.357, -0.207] | n | n | n | no_rescue |
| CTX-M (cited B2) | Escherichia coli | aztreonam | 219 (6) | 47 (25/22) | 0.499 | 0.364 | -0.135 | [-0.345, +0.103] | n | Y | n | no_rescue |
| CTX-M (cited B2) | Escherichia coli | cefotaxime | 1015 (32) | 304 (298/6) | 0.792 | 0.419 | -0.373 | [-0.787, +0.057] | n | Y | n | no_rescue |
| CTX-M (cited B2) | Escherichia coli | ceftazidime | 1096 (36) | 272 (166/106) | 0.594 | 0.351 | -0.243 | [-0.329, -0.152] | n | Y | n | no_rescue |
| CTX-M (cited B2) | Escherichia coli | ceftriaxone | 100 (6) | 83 (80/3) | 0.444 | 0.529 | +0.085 | [-0.506, +0.473] | n | Y | n | no_rescue |
| CTX-M (cited B2) | Escherichia coli | ertapenem | 148 (1) | 75 (2/73) | 0.356 | 0.753 | +0.397 | [+0.199, +0.570] | Y | Y | Y | flip(train-fragile) |
| CTX-M (cited B2) | Escherichia coli | piperacillin/tazobactam | 1005 (78) | 302 (2/300) | 0.087 | 0.631 | +0.544 | [+0.169, +0.903] | Y | Y | n | credible_flip |
| SHV (new) | Escherichia coli | aztreonam | 225 (41) | 17 (2/15) | 0.567 | 1.000 | +0.433 | [+0.000, +1.000] | n | Y | n | no_rescue |
| SHV (new) | Escherichia coli | cefotaxime | 1829 (481) | 100 (21/79) | 0.554 | 0.833 | +0.279 | [+0.096, +0.442] | Y | Y | n | credible_flip |
| SHV (new) | Escherichia coli | ceftazidime | 1794 (228) | 100 (21/79) | 0.595 | 0.922 | +0.327 | [+0.218, +0.428] | Y | Y | n | credible_flip |
| SHV (new) | Escherichia coli | ertapenem | 245 (7) | 15 (1/14) | 1.000 | 0.036 | -0.964 | [-1.000, -0.885] | n | n | n | no_rescue |
| SHV (new) | Escherichia coli | piperacillin/tazobactam | 1765 (115) | 100 (6/94) | 0.429 | 0.574 | +0.145 | [-0.157, +0.426] | n | Y | n | no_rescue |
| SHV (new) | Klebsiella pneumoniae | aztreonam | 3 (2) | 295 (127/168) | 0.857 | 0.587 | -0.270 | [-0.339, -0.201] | n | Y | Y | no_rescue |
| SHV (new) | Klebsiella pneumoniae | ceftazidime | 3 (2) | 833 (155/678) | 0.822 | 0.531 | -0.291 | [-0.335, -0.247] | n | Y | Y | no_rescue |
| SHV (new) | Klebsiella pneumoniae | ceftriaxone | 2 (1) | 350 (124/226) | 0.862 | 0.578 | -0.284 | [-0.348, -0.222] | n | Y | Y | no_rescue |
| SHV (new) | Klebsiella pneumoniae | piperacillin/tazobactam | 3 (1) | 357 (89/268) | 0.764 | 0.539 | -0.224 | [-0.286, -0.164] | n | Y | Y | no_rescue |
| TEM (new) | Escherichia coli | ampicillin | 336 (335) | 1797 (1752/45) | 0.469 | 0.373 | -0.096 | [-0.199, +0.011] | n | Y | Y | no_rescue |
| TEM (new) | Escherichia coli | aztreonam | 65 (28) | 377 (3/374) | 0.274 | 0.532 | +0.258 | [+0.122, +0.348] | Y | Y | n | credible_flip |
| TEM (new) | Escherichia coli | cefotaxime | 406 (321) | 1966 (18/1948) | 0.632 | 0.355 | -0.278 | [-0.461, -0.098] | n | Y | n | no_rescue |
| TEM (new) | Escherichia coli | ceftazidime | 374 (189) | 2198 (17/2181) | 0.617 | 0.502 | -0.115 | [-0.343, +0.119] | n | Y | n | no_rescue |
| TEM (new) | Escherichia coli | ceftriaxone | 85 (82) | 193 (4/189) | 0.563 | 0.521 | -0.042 | [-0.439, +0.482] | n | Y | n | no_rescue |
| TEM (new) | Escherichia coli | meropenem | 369 (1) | 1679 (1/1678) | 0.658 | 0.527 | -0.131 | [-0.154, -0.108] | n | n | Y | no_rescue |
| TEM (new) | Escherichia coli | piperacillin/tazobactam | 404 (8) | 1980 (124/1856) | 0.438 | 0.547 | +0.109 | [+0.048, +0.170] | Y | Y | n | credible_flip |
| TEM (new) | Klebsiella pneumoniae | aztreonam | 370 (310) | 2 (1/1) | 0.500 | 0.500 | +0.000 | [+0.000, +0.000] | n | n | n | no_rescue |
| TEM (new) | Klebsiella pneumoniae | ceftazidime | 936 (374) | 2 (1/1) | 0.500 | 0.500 | +0.000 | [+0.000, +0.000] | n | n | n | no_rescue |

### 5.1 臂级复现判定

| arm | OK 行 | 翻转 | reportable 翻转 | 可信翻转 | train 脆弱翻转 | 塌方→高位 | 判定 |
|---|---|---|---|---|---|---|---|
| CTX-M (cited B2) | 7 | 2 | 2 | 1 | 1 | 0 | replicated |
| SHV (new) | 9 | 2 | 2 | 2 | 0 | 0 | replicated |
| TEM (new) | 9 | 2 | 2 | 2 | 0 | 0 | replicated |

**复现判据（看数前写死）**：flip = status OK 且 ΔCI_lo>0；可信翻转 = flip ∧ reportable（test min(R,S)≥2 且 n≥10）∧ train 非脆弱（n_train≥10 且 min(train R,S)≥2）；臂级复现 = ≥1 可信翻转。「塌方→高位」= 可信翻转中 presence≤0.5 且 embedding≥0.75（描述性，不替代 CI 门）。

**逐臂结论**：CTX-M（引用）=**复现**（可信翻转 1 格：Escherichia coli/piperacillin/tazobactam）；SHV=**复现**（可信翻转 2 格：Escherichia coli/cefotaxime；Escherichia coli/ceftazidime）；TEM=**复现**（可信翻转 2 格：Escherichia coli/aztreonam；Escherichia coli/piperacillin/tazobactam）。

**格级异质性（如实标注）**：三臂的翻转格并不重合——CTX-M 翻转 ertapenem/pip-tazo，SHV 翻转 cefotaxime/ceftazidime（ertapenem 反向：presence 1.000 → embedding 0.036），TEM 翻转 aztreonam/pip-tazo。跨家族稳定的是**臂级规律**（每个留出家族都有 ≥1 个可信翻转格，presence 侧在新颖家族格塌方或偏弱、embedding 显著抬回），而不是同一药物格逐一复现；唯一跨两臂复现的格是 pip-tazo（CTX-M Δ+0.544、TEM Δ+0.109）。这与 rescue_decomposition 的「塌方空间由家族新颖性提供、兑现位置取决于该家族在各药物下的 presence 盲区分布」自洽。

## 6. family novelty 之外的解释：逐一排查

**(a) 样本量**：逐格 n_train/n_test/R/S 见 §4/§5 表。两个新臂的 OK 格里 SHV 侧 train 池天然偏科（train=TEM/CTX-M 几乎全是 E. coli，K. pneumoniae 留出格的 train 只有个位数基因组——这类格会落 train_fragile，翻转不计可信）；TEM 侧 test 是 E. coli 压倒性多数，K. pneumoniae 格 n_test≤2 落 SINGLE_CLASS/small。**可信翻转只在双侧样本都够的格上计数**，原始翻转数与 可信翻转数在 §5.1 分列，不混报。

**(b) era 残余**：见 §2——新臂 TVD 0.30 量级 vs CTX-M 0.09。paired Δ 设计 使 era 错配不能单独制造正 Δ；且既有 time 臂（TVD 1.0、无家族新颖性）不翻转，与「救援=家族新颖性」一致。若新臂不翻转，era 残余是候选衰减因子之一，与 (a)(c) 并列讨论，不单独立论。

**(c) 物种结构**：SHV 留出 test 以 K. pneumoniae 为主（~89%）而 train 家族池以 E. coli 为主；TEM 留出相反（test ~99.9% E. coli）。这与 CTX-M 臂（test ~99.8% E. coli、train 双物种）不同构。物种错配会影响绝对 AUROC，但presence 与 embedding 共享同一批 train/test 行，对比仍是同格配对；判读时 K. pneumoniae×SHV 的 train 饥饿格已由 train_fragile 规则剔出可信集。

**(d) novelty 结构本身**：§3 census 证明三臂 test 的留出家族对 presence 词表全盲（novel-family OOV 比例 0.985–1.000，残余为无特征呼叫或纯染色体点突变基因组）——不存在「新臂 presence 其实见过留出家族」的反向解释。

## 7. 限制与遗留

1. **非预注册、多重比较未校正**：判据写死于脚本但实验非盲态；逐格翻转计数未做多重比较校正，聚合以 logreg 为主；
2. **era 匹配残余**：cap=5 下新臂 year-TVD ~0.30（§2），弱于 CTX-M 臂的 0.09；更强匹配会改变数据量制度，未作为主冻结；
3. **物种结构不对称**（§6c）：SHV 折 Kp 格 train 饥饿、TEM 折 Kp 格 test 过小——跨家族复现的有效证据集中在 E. coli 格；
4. **rf/xgb 跨机器漂移风险照旧**（rescue_decomposition 已知），聚合不依赖它们；
5. **train 侧个别格退化**（如 SHV 折 Kp 格 train n=3）照实标 status 与 train_fragile，不解释为救援证据；
6. 共携带体一律剔除（纯留出），无 double-new 式稀释；若未来家族纯载体不足需混合留出，必须在契约 family_policy 写明稀释比例（本实验未触发）。

## 8. 产物与复现

- 切分四件套：`results/multi_family_holdout/splits/`（npz+csv+json+sidecar，15 号冻结契约、入库友好布局；重建：`.venv/bin/python scripts/32_era_matched_splits.py --splits family_era_matched_shv,family_era_matched_tem --out-dir results/multi_family_holdout/splits`，幂等冻结）；
- 评测：`paired_delta_multi_family.csv`(+sidecar) / `cross_family_replication.csv`(+sidecar) / `era_matching_quality.csv`(+sidecar) / `novelty_census.json`(+sidecar) / `provenance.json`；重建：`.venv/bin/python experiments/multi_family_holdout_eval.py`（先 fail-closed headline 检查，任何既有产物漂移即 abort）；
- 本目录全部文件附 sha256 sidecar；provenance.json 含全部输入文件 sha256、协议参数与 headline 检查结果。

