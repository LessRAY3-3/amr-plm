# 新颖度门控路由主表：presence / embedding 条件路由（四折 + era-matched）

- 切分：frozen audit_v3 四折 + `family_era_matched`（labels sha `38a5a4f6ea59016c…`）；模型：logreg / rf / xgb；seeds (42, 43, 44)；OOF = StratifiedGroupKFold（folds=5，组 = 合同 group_key，fold seed=42）；门控标量 = novel_family_frac（训练词表外且家族未见键占比）；硬路由阈值 t 逐 cell×model×seed 在 OOF 上最大化 OOF AUROC 学得（平局取最小 active t；presence OOF 占优且无 active 平局时回退预注册默认 t=0——检出基因新颖性即走嵌入）；软路由 w = 1−exp(−20·max(nov−t, 0)) 共用同一 t；grouped paired bootstrap B=10000（seed 42）。
- 对照臂：presence-only、embedding-only（in-run 重拟合，21 口径）；A 路（concat）/ A2 路（stacking_lr）判据数字另表引用 recomputed in-run from results/fusion_v2/paired_delta.csv、recomputed in-run from results/stacking_v2/paired_delta.csv。
- 质量闸：全部通过 (±1e-03)；五个切分 verified_split + 嵌入缓存 labels_sha 验签通过。

## 四臂对比（AUROC 3-seed mean-of-scores；ΔCI 为 in-run paired bootstrap）

| 评测组 | 格数 | presence 中位 | embedding 中位 | hard 中位 | soft 中位 | Δ(hard−presence) 中位 | hard 显著胜 | hard 显著负 | Δ(soft−presence) 中位 | soft 显著胜 | soft 显著负 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| random 17 G1 PASS 格 | 51 | 0.976 | 0.960 | 0.978 | 0.979 | +0.000 | 2 | 2 | +0.000 | 3 | 0 |
| random 全部可评格 | 66 | 0.969 | 0.959 | 0.975 | 0.975 | +0.000 | 5 | 2 | +0.000 | 6 | 1 |
| genome_clonal 17 G1 PASS 格 | 51 | 0.960 | 0.954 | 0.967 | 0.968 | +0.000 | 4 | 2 | +0.000 | 5 | 2 |
| genome_clonal 全部可评格 | 66 | 0.953 | 0.951 | 0.961 | 0.961 | +0.000 | 5 | 2 | +0.000 | 6 | 2 |
| family 可评格（8 药 × 3 模型 = 24 格） | 24 | 0.488 | 0.500 | 0.496 | 0.484 | +0.001 | 7 | 2 | +0.001 | 4 | 3 |
| time 可评格（13 药格 × 3 模型 = 39 格） | 39 | 0.975 | 0.980 | 0.980 | 0.980 | +0.000 | 3 | 0 | +0.000 | 3 | 0 |
| family_era_matched 可评格 | 21 | 0.500 | 0.500 | 0.440 | 0.504 | +0.016 | 5 | 3 | -0.058 | 1 | 6 |

## 判据 1：family 救援保持（24 格）

- 定义：R = embedding 对 presence 显著翻盘格（in-run ΔCI_lo>0，计数 **10/24**，与 A/A2 路 10/24 对照）。判据线：R 内路由保持 **≥3/10 及格、10/10 满分**；ROUTE_FAILED 格按丢失计（fail-closed）；family 内路由对 presence 显著回退（ΔCI_hi<0）作为上下文一并报告（A/A2 亦因此失分，不改变本判据的及格线）。
- R 内保持：hard **7/10**，soft **3/10**；显著回退：hard 2 格，soft 3 格；family ROUTE_FAILED 格：6。
- **判据 1 结论（hard）：及格**；**（soft）：及格**

R 格明细（species / drug / model：presence / embedding / hard / soft，hard ΔCI / soft ΔCI）：
- Escherichia coli / ampicillin / logreg: 0.048 / 0.129 / 0.129 / 0.036；hard Δ=+0.081 [+0.044, +0.118] — 保持；soft Δ=-0.012 [-0.040, +0.016] — 丢失
- Escherichia coli / ampicillin / rf: 0.016 / 0.256 / 0.256 / 0.163；hard Δ=+0.240 [+0.194, +0.288] — 保持；soft Δ=+0.147 [+0.099, +0.196] — 保持
- Escherichia coli / ampicillin / xgb: 0.331 / 0.500 / 0.500 / 0.812；hard Δ=+0.169 [+0.126, +0.210] — 保持；soft Δ=+0.480 [+0.423, +0.538] — 保持
- Escherichia coli / ceftazidime / xgb: 0.495 / 0.783 / 0.783 / 0.770；hard Δ=+0.288 [+0.199, +0.378] — 保持；soft Δ=+0.275 [+0.195, +0.359] — 保持
- Escherichia coli / ertapenem / logreg: 0.271 / 0.753 / nan / nan；hard Δ=+nan [+nan, +nan] — 丢失；soft Δ=+nan [+nan, +nan] — 丢失
- Escherichia coli / ertapenem / rf: 0.349 / 0.719 / nan / nan；hard Δ=+nan [+nan, +nan] — 丢失；soft Δ=+nan [+nan, +nan] — 丢失
- Escherichia coli / meropenem / rf: 0.454 / 0.653 / nan / nan；hard Δ=+nan [+nan, +nan] — 丢失；soft Δ=+nan [+nan, +nan] — 丢失
- Escherichia coli / piperacillin/tazobactam / logreg: 0.145 / 0.959 / 0.959 / 0.095；hard Δ=+0.814 [+0.636, +0.973] — 保持；soft Δ=-0.050 [-0.171, +0.060] — 丢失
- Escherichia coli / piperacillin/tazobactam / rf: 0.486 / 0.757 / 0.757 / 0.477；hard Δ=+0.272 [+0.092, +0.470] — 保持；soft Δ=-0.009 [-0.688, +0.678] — 丢失
- Escherichia coli / piperacillin/tazobactam / xgb: 0.431 / 0.918 / 0.918 / 0.850；hard Δ=+0.487 [+0.081, +0.889] — 保持；soft Δ=+0.419 [-0.013, +0.843] — 丢失

## 判据 2：random / time 不掉于 presence（random 17 G1 PASS 格 + time 可评格）

- 定义（任务口径）：不掉点 ⇔ 路由对 presence 显著回退格数（ΔCI_hi<0）= 0，覆盖 random 17 G1 PASS 格与 time 全部可评格；点估计负格数与 Δ 中位作为上下文。ROUTE_FAILED（OOF 折退化，多为 train 少数类 1-2 例的结构性失败，A2 同口径亦有 time 3 格 OOF_FAILED）单独披露为覆盖缺口，fail-closed：既不计入回退，也不作为无回退的正面证据。
- random 17 格（51 模型格）：hard 显著回退 **2**（soft 0），ROUTE_FAILED 0，hard 点估计负 17/51，Δ 中位 +0.000。
- time 可评格（39 格）：hard 显著回退 **0**（soft 0），ROUTE_FAILED 3，hard 点估计负 1/39，Δ 中位 +0.000。
- **判据 2 结论（任务口径，hard）：不成立**；**（soft）：成立**；覆盖完整性（ROUTE_FAILED=0）：否（random 0 / time 3 格不可评，见遗留）
- random hard 显著回退明细：
  - Escherichia coli / aztreonam / xgb: hard 0.944 vs presence 0.985，Δ=-0.041 [-0.096, -0.000]
  - Klebsiella pneumoniae / ceftriaxone / xgb: hard 0.983 vs presence 0.993，Δ=-0.010 [-0.020, -0.001]

## 与 A 路（concat fusion_v2）/ A2 路（stacking_lr）对比

| 判据指标 | A 路 concat | A2 路 stacking_lr | 路由 hard | 路由 soft |
|---|---|---|---|---|
| family 救援保持 | 3/10 | 3/10 | 7/10 | 3/10 |
| family 显著回退格 | 4 | 4 | 2 | 3 |
| random（17 G1 格）显著回退格 | 1 | 1 | 2 | 0 |
| random（全可评格）显著回退格 | 2 | 4 | 2 | 1 |
| time 显著回退格 | 0 | 0 | 0 | 0 |

- A 路来源：recomputed in-run from results/fusion_v2/paired_delta.csv；A2 路来源：recomputed in-run from results/stacking_v2/paired_delta.csv。random 两行分别对应 17 G1 PASS 格口径（两份 summary 的判据 2）与全部可评格口径；A/A2 判据数字为引用，不改。

## era-matched 读数（family_era_matched，受控家族新颖性）

- 可评格（OK + ROUTE_FAILED）：21；embedding 显著翻盘格 （ΔCI_lo>0）：7；hard 保住 **5/7**，soft 保住 **1/7**；hard 对 presence 显著回退 3 格，soft 6 格。
era 翻转格明细（logreg 主读数 + 其他模型）：
- Escherichia coli / ertapenem / logreg: presence 0.356 / embedding 0.753 / hard nan / soft nan；hard — 丢失，soft — 丢失
- Escherichia coli / piperacillin/tazobactam / logreg: presence 0.087 / embedding 0.631 / hard 0.631 / soft 0.203；hard — 保持，soft — 丢失
- Escherichia coli / ertapenem / rf: presence 0.349 / embedding 0.719 / hard nan / soft nan；hard — 丢失，soft — 丢失
- Escherichia coli / piperacillin/tazobactam / rf: presence 0.476 / embedding 0.959 / hard 0.959 / soft 0.918；hard — 保持，soft — 丢失
- Escherichia coli / ampicillin / xgb: presence 0.653 / embedding 0.807 / hard 0.807 / soft 0.705；hard — 保持，soft — 丢失
- Escherichia coli / ceftazidime / xgb: presence 0.537 / embedding 0.757 / hard 0.757 / soft 0.805；hard — 保持，soft — 保持
- Escherichia coli / piperacillin/tazobactam / xgb: presence 0.439 / embedding 0.918 / hard 0.918 / soft 0.850；hard — 保持，soft — 丢失

## 门控诊断（可评格）

- random 17 G1 PASS 格：test 携带 novel-family 基因组占比中位 0.000；Δ(hard−embedding) 中位 +0.008，显著胜 20，显著负 0
- random 全部可评格：test 携带 novel-family 基因组占比中位 0.001；Δ(hard−embedding) 中位 +0.005，显著胜 20，显著负 1
- genome_clonal 17 G1 PASS 格：test 携带 novel-family 基因组占比中位 0.002；Δ(hard−embedding) 中位 +0.000，显著胜 7，显著负 0
- genome_clonal 全部可评格：test 携带 novel-family 基因组占比中位 0.003；Δ(hard−embedding) 中位 +0.000，显著胜 7，显著负 0
- family 可评格（8 药 × 3 模型 = 24 格）：test 携带 novel-family 基因组占比中位 1.000；Δ(hard−embedding) 中位 +0.000，显著胜 2，显著负 0
- time 可评格（13 药格 × 3 模型 = 39 格）：test 携带 novel-family 基因组占比中位 0.000；Δ(hard−embedding) 中位 +0.000，显著胜 1，显著负 2
- family_era_matched 可评格：test 携带 novel-family 基因组占比中位 1.000；Δ(hard−embedding) 中位 +0.000，显著胜 2，显著负 3

## 异常与口径备注

- ROUTE_FAILED 格（OOF 折退化 / 阈值学习失败，fail-closed 不参与判据正面计数）：12；明细见 paired_delta.csv 的 route_error 列。
- 阈值与 OOF 诊断见 routing_thresholds.csv；逐测试基因组门控特征见 novelty_test_features.csv.gz；路由定义（特征、网格、平局规则、软权重）见 routing_definition.json。
- OOF 新颖度按折-train 词表计算（全-train 词表会让全部 train 基因组 OOV=0，退化）；测试侧新颖度按 cell-train 词表（与 presence DictVectorizer 同词表）。emb_cos_dist_* 仅诊断，不参与门控。
- genome_clonal 的 bootstrap 单位为 cluster_id（合同 group_key），其余四折为 genome_id——与 16/21/fusion_04/05 一致。
- 评测机契约：最终 rf 口径在 win4070 产（跨机 sklearn RF 漂移），本次运行 host 见 gated_routing_provenance.json；对照臂 A/A2 为引用数字，不改。
- 判据完整格级数字见 paired_delta.csv；机器署名与 sha 见 gated_routing_provenance.json。未做 git commit；experiments/LOG.md 未写（按任务要求）。

