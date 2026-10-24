# G2 family 折种子稳定性复验（3-seed vs 8-seed）

- 3-seed: `results/embed_baseline/paired_delta_vs_presence_family.csv` (seeds 42,43,44)
- 8-seed: `results/embed_baseline/paired_delta_vs_presence_family_seed8.csv` (seeds 42,43,44,45,46,47,48,49)
- 判据: 严格翻盘 = ΔCI_lo > 0（grouped paired bootstrap, B=10000）
- OK 格数: 3-seed 24 / 8-seed 24

## 翻盘稳定性

- 3-seed 翻盘: **10/24**；8-seed 翻盘: **10/24**
- 交集（仍翻盘）: **9/10**
- 消失的翻盘: **1**；新出现的翻盘: **1**

## 逐格对照

| species | drug | model | Δ3 | CI_lo3 | CI_hi3 | flip3 | Δ8 | CI_lo8 | CI_hi8 | flip8 | Δ(8-3) | 判定变化 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| Escherichia coli | ampicillin | logreg | 0.0813 | 0.0440 | 0.1175 | Y | 0.0813 | 0.0440 | 0.1175 | Y | +0.0000 |  |
| Escherichia coli | ampicillin | rf | 0.2401 | 0.1944 | 0.2877 | Y | 0.2083 | 0.1548 | 0.2620 | Y | -0.0317 |  |
| Escherichia coli | ampicillin | xgb | 0.1687 | 0.1257 | 0.2103 | Y | 0.1687 | 0.1257 | 0.2103 | Y | +0.0000 |  |
| Escherichia coli | aztreonam | logreg | -0.1209 | -0.3440 | 0.1200 | - | -0.1209 | -0.3440 | 0.1200 | - | +0.0000 |  |
| Escherichia coli | aztreonam | rf | -0.0809 | -0.2854 | 0.1461 | - | -0.1427 | -0.3602 | 0.0953 | - | -0.0618 |  |
| Escherichia coli | aztreonam | xgb | -0.1582 | -0.3216 | 0.0179 | - | -0.1582 | -0.3216 | 0.0179 | - | +0.0000 |  |
| Escherichia coli | cefotaxime | logreg | -0.3644 | -0.7755 | 0.0642 | - | -0.3644 | -0.7755 | 0.0642 | - | +0.0000 |  |
| Escherichia coli | cefotaxime | rf | 0.0008 | -0.1241 | 0.1330 | - | -0.1672 | -0.5033 | 0.1628 | - | -0.1681 |  |
| Escherichia coli | cefotaxime | xgb | -0.0956 | -0.3979 | 0.2291 | - | -0.0956 | -0.3979 | 0.2291 | - | +0.0000 |  |
| Escherichia coli | ceftazidime | logreg | -0.3080 | -0.3999 | -0.2116 | - | -0.3080 | -0.3999 | -0.2116 | - | +0.0000 |  |
| Escherichia coli | ceftazidime | rf | -0.2421 | -0.3528 | -0.1288 | - | 0.2612 | 0.1719 | 0.3481 | Y | +0.5033 | 新增 |
| Escherichia coli | ceftazidime | xgb | 0.2879 | 0.1991 | 0.3784 | Y | 0.2879 | 0.1991 | 0.3784 | Y | +0.0000 |  |
| Escherichia coli | ceftriaxone | logreg | -0.1988 | -0.2978 | -0.0882 | - | -0.1988 | -0.2978 | -0.0882 | - | +0.0000 |  |
| Escherichia coli | ceftriaxone | rf | 0.0643 | -0.2735 | 0.6294 | - | -0.0080 | -0.3363 | 0.5536 | - | -0.0723 |  |
| Escherichia coli | ceftriaxone | xgb | 0.0100 | -0.4471 | 0.4940 | - | 0.0100 | -0.4471 | 0.4940 | - | +0.0000 |  |
| Escherichia coli | ertapenem | logreg | 0.4829 | 0.3649 | 0.5972 | Y | 0.4829 | 0.3649 | 0.5972 | Y | +0.0000 |  |
| Escherichia coli | ertapenem | rf | 0.3699 | 0.1458 | 0.5651 | Y | 0.1301 | -0.2877 | 0.5616 | - | -0.2397 | 消失 |
| Escherichia coli | ertapenem | xgb | 0.0000 | 0.0000 | 0.0000 | - | 0.0000 | 0.0000 | 0.0000 | - | +0.0000 |  |
| Escherichia coli | meropenem | logreg | -0.0322 | -0.1207 | 0.0595 | - | -0.0322 | -0.1207 | 0.0595 | - | +0.0000 |  |
| Escherichia coli | meropenem | rf | 0.1983 | 0.1460 | 0.2500 | Y | 0.2220 | 0.1712 | 0.2729 | Y | +0.0237 |  |
| Escherichia coli | meropenem | xgb | 0.0000 | 0.0000 | 0.0000 | - | 0.0000 | 0.0000 | 0.0000 | - | +0.0000 |  |
| Escherichia coli | piperacillin/tazobactam | logreg | 0.8142 | 0.6362 | 0.9733 | Y | 0.8142 | 0.6362 | 0.9733 | Y | +0.0000 |  |
| Escherichia coli | piperacillin/tazobactam | rf | 0.2717 | 0.0917 | 0.4700 | Y | 0.5558 | 0.2517 | 0.8472 | Y | +0.2842 |  |
| Escherichia coli | piperacillin/tazobactam | xgb | 0.4875 | 0.0813 | 0.8887 | Y | 0.4875 | 0.0813 | 0.8887 | Y | +0.0000 |  |

## 核心格漂移

| species | drug | model | Δ3 | Δ8 | Δ漂移 | CI_lo 3→8 | flip3→8 |
|---|---|---|---|---|---|---|---|
| Escherichia coli | piperacillin/tazobactam | logreg | 0.8142 | 0.8142 | +0.0000 | 0.6362→0.6362 | Y→Y |
| Escherichia coli | piperacillin/tazobactam | rf | 0.2717 | 0.5558 | +0.2842 | 0.0917→0.2517 | Y→Y |
| Escherichia coli | piperacillin/tazobactam | xgb | 0.4875 | 0.4875 | +0.0000 | 0.0813→0.0813 | Y→Y |
| Escherichia coli | ertapenem | logreg | 0.4829 | 0.4829 | +0.0000 | 0.3649→0.3649 | Y→Y |
| Escherichia coli | ertapenem | rf | 0.3699 | 0.1301 | -0.2397 | 0.1458→-0.2877 | Y→- |
| Escherichia coli | ertapenem | xgb | 0.0000 | 0.0000 | +0.0000 | 0.0000→0.0000 | -→- |
| Escherichia coli | ceftazidime | logreg | -0.3080 | -0.3080 | +0.0000 | -0.3999→-0.3999 | -→- |
| Escherichia coli | ceftazidime | rf | -0.2421 | 0.2612 | +0.5033 | -0.3528→0.1719 | -→Y |
| Escherichia coli | ceftazidime | xgb | 0.2879 | 0.2879 | +0.0000 | 0.1991→0.1991 | Y→Y |

## 质控

- presence 侧同格 |AUROC 8-seed − 3-seed| 最大漂移: logreg=0.00e+00, rf=8.08e-02, xgb=0.00e+00（logreg 要求 <1e-9）
- embeddings: features_sha256_8 = `83d7d9c21e05f5ff15aaded64465840798422945e7d3a2d82000da9d2aa77735`（3-seed 为 `83d7d9c21e05f5ff15aaded64465840798422945e7d3a2d82000da9d2aa77735`）
- labels_sha256_8 = `38a5a4f6ea59016c4538b13d1445093f259739ebfa1dca0c09a5813bf68ffa2e`（3-seed 为 `38a5a4f6ea59016c4538b13d1445093f259739ebfa1dca0c09a5813bf68ffa2e`）

## 结论

结论：9/10 翻盘在 8-seed 下稳定（消失 1，新增 1）；核心格 pip-tazo Δ 漂移 max 0.2842，判定全部不变；ertapenem Δ 漂移 max 0.2397，判定有变化；ceftazidime Δ 漂移 max 0.5033，判定有变化。

