# 融合 v2 主表：presence ⊕ ESMC-600M 嵌入（四折）

- 切分：frozen audit_v3 四折（random / genome_clonal / family / time，labels sha `38a5a4f6ea59016c…`）；模型：logreg / rf / xgb；seeds 42,43,44；grouped paired bootstrap B=10000（seed 42，单位 = 合同 group_key：random/family/time=genome_id，genome_clonal=cluster_id）。
- 特征：presence = gene_inventory 等位/基因 one-hot（16/21 同源 per-cell DictVectorizer）；embedding = 冻结 ESMC-600M 均值池化基因组向量（1152 维，缺失基因组零填充并计数）；fusion = 两者拼接。presence/embedding 两侧 in-run 重拟合（21 口径），三方 AUROC 与 Δ 同一测试行内部一致。
- 质量闸：全部通过 (±1e-03)；四折 verified_split + 嵌入缓存 labels_sha 验签通过。

## 三方对比（AUROC 3-seed mean-of-scores；ΔCI 为 in-run paired bootstrap）

| 评测组 | 格数 | presence 中位 | embedding 中位 | fusion 中位 | Δ(fusion−presence) 中位 | 显著胜 | 显著负 | 点估计负 |
|---|---|---|---|---|---|---|---|---|
| random 17 G1 PASS 格 | 51 | 0.976 | 0.960 | 0.976 | +0.001 | 4 | 1 | 19 |
| random 全部可评格 | 66 | 0.969 | 0.959 | 0.973 | +0.001 | 7 | 2 | 23 |
| genome_clonal 17 G1 PASS 格 | 51 | 0.960 | 0.954 | 0.965 | +0.002 | 7 | 1 | 15 |
| genome_clonal 全部可评格 | 66 | 0.953 | 0.951 | 0.958 | +0.002 | 8 | 1 | 18 |
| family 可评格（8 药 × 3 模型 = 24 格） | 24 | 0.488 | 0.500 | 0.495 | +0.000 | 4 | 4 | 7 |
| time 可评格（13 药格 × 3 模型 = 39 格） | 39 | 0.975 | 0.980 | 0.983 | +0.003 | 6 | 0 | 7 |

## 判据 1：family 救援保持（24 格）

- 定义：R = embedding 对 presence 显著翻盘格（ΔCI_lo>0，in-run 计数 **10/24**；与既有 family paired-delta 的 10/24 对照）。救援保持 ⇔ R 内 fusion 对 presence 仍显著翻盘（fusion ΔCI_lo>0）**全部保持** 且 24 格内 fusion 对 presence 无显著回退（ΔCI_hi<0 计 0）。
- R 内保持：**3/10**；fusion 额外新增显著翻盘格：1；fusion 对 presence 显著回退格：4；fusion 点估计低于 max(presence, embedding) 的格：16/24。
- **判据 1 结论：不成立**（保持 3/10，且有 4 格显著回退）

R 格明细（species / drug / model：presence / embedding / fusion，fusion ΔCI）：
- Escherichia coli / ampicillin / logreg: 0.048 / 0.129 / 0.048；fusion Δ=+0.000 [+0.000, +0.000] — 丢失
- Escherichia coli / ampicillin / rf: 0.016 / 0.256 / 0.032；fusion Δ=+0.016 [+0.000, +0.036] — 丢失
- Escherichia coli / ampicillin / xgb: 0.331 / 0.500 / 0.534；fusion Δ=+0.202 [+0.155, +0.254] — 保持
- Escherichia coli / ceftazidime / xgb: 0.495 / 0.783 / 0.449；fusion Δ=-0.046 [-0.114, +0.024] — 丢失
- Escherichia coli / ertapenem / logreg: 0.271 / 0.753 / 0.349；fusion Δ=+0.079 [+0.027, +0.151] — 保持
- Escherichia coli / ertapenem / rf: 0.349 / 0.719 / 0.414；fusion Δ=+0.065 [-0.192, +0.333] — 丢失
- Escherichia coli / meropenem / rf: 0.454 / 0.653 / 0.454；fusion Δ=+0.000 [+0.000, +0.000] — 丢失
- Escherichia coli / piperacillin/tazobactam / logreg: 0.145 / 0.959 / 0.145；fusion Δ=+0.000 [+0.000, +0.000] — 丢失
- Escherichia coli / piperacillin/tazobactam / rf: 0.486 / 0.757 / 0.808；fusion Δ=+0.323 [-0.194, +0.844] — 丢失
- Escherichia coli / piperacillin/tazobactam / xgb: 0.431 / 0.918 / 0.897；fusion Δ=+0.467 [+0.048, +0.877] — 保持

fusion 点估计低于最佳单族的格：
- Escherichia coli / ampicillin / logreg: embedding 0.129 > fusion 0.048
- Escherichia coli / ampicillin / rf: embedding 0.256 > fusion 0.032
- Escherichia coli / aztreonam / logreg: presence 0.485 > fusion 0.331
- Escherichia coli / aztreonam / rf: presence 0.486 > fusion 0.300
- Escherichia coli / aztreonam / xgb: presence 0.560 > fusion 0.339
- Escherichia coli / ceftazidime / logreg: presence 0.661 > fusion 0.632
- Escherichia coli / ceftazidime / rf: embedding 0.590 > fusion 0.534
- Escherichia coli / ceftazidime / xgb: embedding 0.783 > fusion 0.449
- Escherichia coli / ceftriaxone / logreg: presence 0.727 > fusion 0.669
- Escherichia coli / ceftriaxone / rf: embedding 0.604 > fusion 0.540
- Escherichia coli / ceftriaxone / xgb: embedding 0.500 > fusion 0.490
- Escherichia coli / ertapenem / logreg: embedding 0.753 > fusion 0.349
- Escherichia coli / ertapenem / rf: embedding 0.719 > fusion 0.414
- Escherichia coli / meropenem / rf: embedding 0.653 > fusion 0.454
- Escherichia coli / piperacillin/tazobactam / logreg: embedding 0.959 > fusion 0.145
- Escherichia coli / piperacillin/tazobactam / xgb: embedding 0.918 > fusion 0.897

## 判据 2：random / time 不掉于 presence（random 17 G1 PASS 格 + time 可评格）

- 定义：不掉点 ⇔ fusion 对 presence 无显著回退格（ΔCI_hi<0 计 0）同时覆盖 random 17 G1 PASS 格与 time 全部可评格；点估计负格数与 Δ 中位作为上下文一并报告（不单独作为否决项）。
- random 17 格（51 模型格）：显著回退 **1**，点估计负 19/51，Δ 中位 +0.001；fusion 中位 0.976 vs presence 中位 0.976。
- time 可评格（39 格）：显著回退 **0**，点估计负 7/39，Δ 中位 +0.003；fusion 中位 0.983 vs presence 中位 0.975。
- **判据 2 结论：不成立**
- random 显著回退明细：
  - Escherichia coli / ceftriaxone / rf: fusion 0.956 vs presence 0.976，Δ=-0.020 [-0.044, -0.002]

## 融合 vs 嵌入单族（上下文，非判据）

- random 17 G1 PASS 格：Δ(fusion−embedding) 中位 +0.009，显著胜 25，显著负 0，点估计负 10/51
- random 全部可评格：Δ(fusion−embedding) 中位 +0.006，显著胜 26，显著负 2，点估计负 16/66
- genome_clonal 17 G1 PASS 格：Δ(fusion−embedding) 中位 +0.009，显著胜 12，显著负 0，点估计负 11/51
- genome_clonal 全部可评格：Δ(fusion−embedding) 中位 +0.009，显著胜 12，显著负 0，点估计负 12/66
- family 可评格（8 药 × 3 模型 = 24 格）：Δ(fusion−embedding) 中位 -0.027，显著胜 3，显著负 7，点估计负 14/24
- time 可评格（13 药格 × 3 模型 = 39 格）：Δ(fusion−embedding) 中位 +0.000，显著胜 2，显著负 2，点估计负 11/39

## 异常与口径备注

- 跨机 rf 漂移注记：本机（m4air, sklearn 1.9.1, arm64）in-run embedding×rf 与既有 family paired-delta（win4070 产出）有 3 格点估计漂移：aztreonam 既有 0.405 / 本机 0.358，cefotaxime 既有 0.627 / 本机 0.444，ceftazidime 既有 0.326 / 本机 0.590。本环境内 rf 同 seed 三次重拟合 AUROC 完全一致；logreg/xgb 与 presence×rf 逐格一致（≤1e-15）；R 集合（10 格翻盘）与既有产物完全相同，判据 1 结论不受影响。成因判定为跨机/跨 sklearn 版本树拟合差异，非本流水线错误。
- 嵌入缓存缺失基因组零填充（每格计数见 fusion_metrics.csv 的 n_missing_embedding 列）；presence 词表外基因组自然零向量。
- genome_clonal 的 bootstrap 单位为 cluster_id（合同 group_key），其余三折为 genome_id——与 16/21 一致。
- random/genome_clonal 的 embedding−presence 对照在本机此前无 frozen-audit_v3 口径产物（仅有 dedup95_balanced / ANI99 grouped 敏感性版），由本脚本 in-run 重算补齐；family/time 与既有 paired-delta CSV 过闸对照。
- 判据 1/2 的完整格级数字见 paired_delta.csv；机器署名与 sha 见 fusion_v2_provenance.json。未做 git commit（按任务要求）；experiments/LOG.md 未写（按任务要求）。

