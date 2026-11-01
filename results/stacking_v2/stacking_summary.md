# Stacking 晚融合主表：presence ⊕ ESMC-600M OOF 融合（四折）

- 切分：frozen audit_v3 四折（labels sha `38a5a4f6ea59016c…`）；第一层模型：logreg / rf / xgb（presence 与 embedding 两侧同族）；OOF = StratifiedGroupKFold（folds=5，组 = 合同 group_key：random/family/time=genome_id，genome_clonal=cluster_id，fold seed=42）；第二层：stacking_lr（logreg 于两列 OOF 概率）与 stacking_wavg（presence 权重 w 由 OOF AUROC 101 网格学得，平局取 argmax 中位），均只见 OOF 不见测试集；seeds 42,43,44 mean-of-scores；grouped paired bootstrap B=10000（seed 42）。
- 对照臂：presence-only、embedding-only、A 路朴素拼接 presence+embedding（与 fusion_04 同一 fit，本机 in-run 重算）；A 路判据数字另表引用 recomputed in-run from results/fusion_v2/paired_delta.csv。
- 质量闸：全部通过 (±1e-03)；四折 verified_split + 嵌入缓存 labels_sha 验签通过。

## 五臂对比（AUROC 3-seed mean-of-scores；ΔCI 为 in-run paired bootstrap）

| 评测组 | 格数 | presence 中位 | embedding 中位 | concat 中位 | stack_lr 中位 | Δ(lr−presence) 中位 | 显著胜 | 显著负 | 点估计负 |
|---|---|---|---|---|---|---|---|---|---|
| random 17 G1 PASS 格 | 51 | 0.976 | 0.960 | 0.976 | 0.980 | +0.002 | 12 | 1 | 15 |
| random 全部可评格 | 66 | 0.969 | 0.959 | 0.973 | 0.975 | +0.001 | 14 | 4 | 22 |
| genome_clonal 17 G1 PASS 格 | 51 | 0.960 | 0.954 | 0.965 | 0.970 | +0.006 | 14 | 0 | 10 |
| genome_clonal 全部可评格 | 66 | 0.953 | 0.951 | 0.958 | 0.966 | +0.005 | 15 | 2 | 16 |
| family 可评格（8 药 × 3 模型 = 24 格） | 18 | 0.492 | 0.500 | 0.537 | 0.541 | +0.002 | 3 | 4 | 6 |
| time 可评格（13 药格 × 3 模型 = 39 格） | 36 | 0.975 | 0.981 | 0.985 | 0.986 | +0.003 | 9 | 0 | 5 |

## 判据 1：family 救援保持（24 格）

- 定义：R = embedding 对 presence 显著翻盘格（in-run ΔCI_lo>0，计数 **10/24**，与 A 路 10/24 对照）。救援保持 ⇔ R 内 stack_lr 对 presence 仍显著翻盘**全部保持**且 24 格内无显著回退（ΔCI_hi<0 计 0）；OOF_FAILED 格按丢失计（fail-closed）。
- R 内保持：stack_lr **3/10**，stack_wavg **3/10**；显著回退：stack_lr 4 格，stack_wavg 5 格；family OOF_FAILED 格：6。
- **判据 1 结论：不成立**

R 格明细（species / drug / model：presence / embedding / concat / stack_lr / stack_wavg，stack_lr ΔCI）：
- Escherichia coli / ampicillin / logreg: 0.048 / 0.129 / 0.048 / 0.048 / 0.028；stack_lr Δ=+0.000 [+0.000, +0.000] — 丢失
- Escherichia coli / ampicillin / rf: 0.016 / 0.256 / 0.012 / 0.020 / 0.044；stack_lr Δ=+0.004 [+0.000, +0.012] — 丢失
- Escherichia coli / ampicillin / xgb: 0.331 / 0.500 / 0.534 / 0.331 / 0.331；stack_lr Δ=+0.000 [+0.000, +0.000] — 丢失
- Escherichia coli / ceftazidime / xgb: 0.495 / 0.783 / 0.449 / 0.681 / 0.607；stack_lr Δ=+0.187 [+0.147, +0.230] — 保持
- Escherichia coli / ertapenem / logreg: 0.271 / 0.753 / 0.349 / nan / nan；stack_lr Δ=+nan [+nan, +nan] — 丢失
- Escherichia coli / ertapenem / rf: 0.349 / 0.719 / 0.414 / nan / nan；stack_lr Δ=+nan [+nan, +nan] — 丢失
- Escherichia coli / meropenem / rf: 0.454 / 0.653 / 0.454 / nan / nan；stack_lr Δ=+nan [+nan, +nan] — 丢失
- Escherichia coli / piperacillin/tazobactam / logreg: 0.145 / 0.959 / 0.145 / 0.145 / 0.145；stack_lr Δ=+0.000 [+0.000, +0.000] — 丢失
- Escherichia coli / piperacillin/tazobactam / rf: 0.486 / 0.757 / 0.758 / 0.577 / 0.617；stack_lr Δ=+0.091 [+0.003, +0.189] — 保持
- Escherichia coli / piperacillin/tazobactam / xgb: 0.431 / 0.918 / 0.897 / 0.851 / 0.921；stack_lr Δ=+0.420 [+0.162, +0.696] — 保持

## 判据 2：random / time 不掉于 presence（random 17 G1 PASS 格 + time 可评格）

- 定义：不掉点 ⇔ stack_lr 对 presence 无显著回退格（ΔCI_hi<0 计 0）且无 OOF_FAILED 格（fail-closed：不可评即不通过）同时覆盖 random 17 G1 PASS 格与 time 全部可评格；点估计负格数与 Δ 中位作为上下文。
- random 17 格（51 模型格）：stack_lr 显著回退 **1**（stack_wavg 1），OOF_FAILED 0，点估计负 15/51，Δ 中位 +0.002。
- time 可评格（39 格）：stack_lr 显著回退 **0**（stack_wavg 0），OOF_FAILED 3，点估计负 5/39，Δ 中位 +0.003。
- **判据 2 结论：不成立**
- random stack_lr 显著回退明细：
  - Escherichia coli / aztreonam / rf: stack_lr 0.973 vs presence 0.980，Δ=-0.007 [-0.017, -0.000]

## 与 A 路（朴素拼接 fusion_v2）对比

| 判据指标 | A 路 concat（fusion_v2，m4air 产） | stacking_lr（本机 in-run） | stacking_wavg（本机 in-run） |
|---|---|---|---|
| family 救援保持 | 3/10 | 3/10 | 3/10 |
| family 显著回退格 | 4 | 4 | 5 |
| random（全可评格）显著回退格 | 2 | 4 | 2 |
| time 显著回退格 | 0 | 0 | 0 |

- A 路数字来源：recomputed in-run from results/fusion_v2/paired_delta.csv。random 列口径差异注记：A 路引用值按fusion_summary.md 的随机全可评格口径；本机 random 17 G1 格回退见判据 2。
- 本机 concat 臂为 4070 in-run 重算，rf 格与 m4 产物可能有跨机树拟合漂移（logreg/xgb 闸内一致）；A 路引用数字不改。

## stack_lr vs concat / vs embedding（上下文，非判据）

- random 17 G1 PASS 格：Δ(lr−concat) 中位 +0.002，显著胜 8，显著负 1；Δ(lr−embedding) 中位 +0.013，显著胜 35，显著负 0
- random 全部可评格：Δ(lr−concat) 中位 +0.001，显著胜 10，显著负 4；Δ(lr−embedding) 中位 +0.010，显著胜 36，显著负 4
- genome_clonal 17 G1 PASS 格：Δ(lr−concat) 中位 +0.001，显著胜 2，显著负 0；Δ(lr−embedding) 中位 +0.012，显著胜 14，显著负 0
- genome_clonal 全部可评格：Δ(lr−concat) 中位 +0.000，显著胜 2，显著负 2；Δ(lr−embedding) 中位 +0.010，显著胜 14，显著负 2
- family 可评格（8 药 × 3 模型 = 24 格）：Δ(lr−concat) 中位 +0.000，显著胜 1，显著负 1；Δ(lr−embedding) 中位 -0.063，显著胜 4，显著负 5
- time 可评格（13 药格 × 3 模型 = 39 格）：Δ(lr−concat) 中位 +0.000，显著胜 1，显著负 0；Δ(lr−embedding) 中位 +0.002，显著胜 3，显著负 0

## 异常与口径备注

- OOF 失败格（OOF_FAILED，stacking 臂不参与判据）：9；明细见 paired_delta.csv 的 oof_error 列。
- 层 2 权重/系数与 OOF AUROC 见 layer2_weights.csv；完整 OOF 概率见 oof_predictions.csv.gz。词表在全训练集上拟合（inventory 派生、二值、无标签泄漏），折内仅模型拟合分组。
- genome_clonal 的 bootstrap 单位为 cluster_id，其余三折为 genome_id——与 16/21/fusion_04 一致。
- 判据完整格级数字见 paired_delta.csv；机器署名与 sha 见 stacking_v2_provenance.json。未做 git commit；experiments/LOG.md 未写（按任务要求）。

