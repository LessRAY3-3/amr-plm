# A4 三路路由主表：presence / embedding / embedding+zs + margin 门槛（四折 + era-matched）

> **canonical 状态（2026-11-02）**：本目录 = win4070（canonical 机）复跑产物，rf/xgb 行为本机数值；被取代的 m4 本地代跑读数原样保留在 `results/gated_routing_v2/`。逐格差异与判据对账见 `results/rf_canonical_v20261102/`（`RECONCILIATION.md`、`diff_*.csv`、`reconcile_summary.json`）。本文件仅机器/状态标签按 canonical 改写，数值与判据定义未动。

- 切分：frozen audit_v3 四折 + `family_era_matched`（labels sha `38a5a4f6ea59016c…`）；模型：logreg / rf / xgb；seeds (42, 43, 44)；OOF = StratifiedGroupKFold（folds=5，组 = 合同 group_key，fold seed=42）；门控标量 = novel_family_frac；**A4-2 margin**：t=-1 需 OOF 领先 Δ_AUROC ≥ 0.02（预注册，docstring 冻结），否则在非 -1 argmax 重选/回退 t=0；**A4-1 二级条件**：canon_delta_oof ≤ thr_delta 且 n_mut ≤ thr_mut 且 presence_margin ≥ thr_pm 时嵌入支路走 embedding+zs（indep_esmc-600m），阈值 OOF 网格学得，D2 预注册默认 (0.85, 0.35, 0.0)；grouped paired bootstrap B=10000（seed 42）。
- zs 方案：indep_esmc-600m（D2 最优，4/14 补活）；分数表 sha 验签 fail-closed。
- 执行机：lessray-JiguangX-Series-GM6AQ7C（win4070 canonical 机）；**rf 为 canonical 读数**；logreg/xgb 为主读数。
- 质量闸：全部通过 (±1e-03)；五个切分 verified_split + 嵌入缓存 labels_sha 验签通过。

## 四臂对比（AUROC 3-seed mean-of-scores；ΔCI 为 in-run paired bootstrap）

| 评测组 | 格数 | presence 中位 | embedding 中位 | emb+zs 中位 | route 中位 | Δ(route−presence) 中位 | route 显著胜 | route 显著负 |
|---|---|---|---|---|---|---|---|---|
| random 17 G1 PASS 格 | 51 | 0.976 | 0.960 | 0.961 | 0.977 | +0.000 | 1 | 0 |
| random 全部可评格 | 66 | 0.969 | 0.959 | 0.957 | 0.975 | +0.000 | 5 | 0 |
| genome_clonal 17 G1 PASS 格 | 51 | 0.960 | 0.954 | 0.953 | 0.963 | +0.000 | 2 | 0 |
| genome_clonal 全部可评格 | 66 | 0.953 | 0.951 | 0.949 | 0.959 | +0.000 | 3 | 1 |
| family 可评格（8 药 × 3 模型 = 24 格） | 24 | 0.488 | 0.500 | 0.534 | 0.560 | +0.001 | 9 | 2 |
| time 可评格（13 药格 × 3 模型 = 39 格） | 39 | 0.975 | 0.980 | 0.977 | 0.975 | +0.000 | 0 | 0 |
| family_era_matched 可评格 | 21 | 0.500 | 0.500 | 0.500 | 0.500 | +0.070 | 7 | 4 |

## 判据 1：family 救援保持（24 格）

- 定义：R = embedding 对 presence 显著翻盘格（in-run ΔCI_lo>0，计数 **10/24**）。判据线：R 内路由保持 **≥3/10 及格（A3 hard 基线）、10/10 满分**；ROUTE_FAILED / DEFAULT_NO_OOF 按丢失计（fail-closed）；family 内路由对 presence 显著回退作为上下文。
- R 内保持：**6/10**；显著回退 2 格；family ROUTE_FAILED 0 / DEFAULT_NO_OOF 6。
- **判据 1 结论：及格**

R 格明细（species / drug / model：presence / embedding / emb+zs / route，route ΔCI）：
- Escherichia coli / ampicillin / logreg: 0.048 / 0.129 / 0.450 / 0.740；route Δ=+0.692 [+0.643, +0.742] — 保持
- Escherichia coli / ampicillin / rf: 0.016 / 0.256 / 0.280 / 0.256；route Δ=+0.240 [+0.194, +0.288] — 保持
- Escherichia coli / ampicillin / xgb: 0.331 / 0.500 / 0.304 / 0.353；route Δ=+0.022 [-0.042, +0.085] — 丢失
- Escherichia coli / ceftazidime / xgb: 0.495 / 0.783 / 0.782 / 0.783；route Δ=+0.288 [+0.199, +0.378] — 保持
- Escherichia coli / ertapenem / logreg: 0.271 / 0.753 / 0.199 / 0.753；route Δ=+0.483 [+0.365, +0.597] — 丢失；status=DEFAULT_NO_OOF
- Escherichia coli / ertapenem / rf: 0.349 / 0.719 / 0.726 / 0.719；route Δ=+0.370 [+0.146, +0.565] — 丢失；status=DEFAULT_NO_OOF
- Escherichia coli / meropenem / rf: 0.454 / 0.653 / 0.673 / 0.653；route Δ=+0.198 [+0.146, +0.250] — 丢失；status=DEFAULT_NO_OOF
- Escherichia coli / piperacillin/tazobactam / logreg: 0.145 / 0.959 / 0.539 / 0.724；route Δ=+0.579 [+0.151, +0.973] — 保持
- Escherichia coli / piperacillin/tazobactam / rf: 0.486 / 0.757 / 0.881 / 0.757；route Δ=+0.272 [+0.092, +0.470] — 保持
- Escherichia coli / piperacillin/tazobactam / xgb: 0.431 / 0.918 / 0.878 / 0.918；route Δ=+0.487 [+0.081, +0.889] — 保持

## 判据 2：random / time 不掉于 presence（random 17 G1 PASS 格 + time 可评格）

- 定义（任务口径）：不掉点 ⇔ 路由对 presence 显著回退格数（ΔCI_hi<0）= 0；ROUTE_FAILED / DEFAULT_NO_OOF 单独披露为覆盖缺口，fail-closed：既不计入回退，也不作为无回退的正面证据。
- random 17 格（51 模型格）：route 显著回退 **0**，覆盖缺口 0，点估计负 9/51，Δ 中位 +0.000。
- time 可评格（39 格）：route 显著回退 **0**，覆盖缺口 3，点估计负 0/39，Δ 中位 +0.000。
- **判据 2 结论：成立**；覆盖完整性（缺口=0）：否（random 0 / time 3 格不可评，见遗留）

## 与 A3（hard 两路）/ A / A2 对比

| 判据指标 | A 路 concat | A2 路 stacking_lr | A3 hard | **A4 route（本表）** |
|---|---|---|---|---|
| family 救援保持 | 3/10 | 3/10 | 7/10 | **6/10** |
| family 显著回退格 | 4 | 4 | 2 | **2** |
| random（17 G1 格）显著回退格 | 1 | 1 | 2 | **0** |
| time 显著回退格 | 0 | 0 | 0 | **0** |

- A 路来源：recomputed in-run from results/fusion_v2/paired_delta.csv；A2 路来源：recomputed in-run from results/stacking_v2/paired_delta.csv；A3 来源：results/gated_routing/paired_delta.csv（in-run 引用重算，不改）。

## era-matched 读数（family_era_matched，受控家族新颖性）

- 可评格：21；embedding 显著翻盘格：7；route 保住 **5/7**；route 对 presence 显著回退 4 格。

## 异常与口径备注

- ROUTE_FAILED：0；DEFAULT_NO_OOF（A4-3 结构性单类 train 回退）：12；margin 拦截 t=-1 次数（seed 级）：168。明细见 paired_delta.csv / routing_thresholds.csv。
- 二级条件与 margin 全部只看 OOF/训练侧；测试侧 presence_margin 用 in-run presence 分数（无测试标签）。emb_cos_dist_* 仅诊断（承 A3）。
- genome_clonal bootstrap 单位为 cluster_id，其余为 genome_id（承 A3）。
- 评测机：lessray-JiguangX-Series-GM6AQ7C；**rf 已由 win4070 canonical 复评（本表即 canonical）**；A/A2/A3 为引用数字，不改。未做 git commit；experiments/LOG.md 未写。

