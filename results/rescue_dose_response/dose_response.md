# 剂量-反应探索性初测（B4b-A 部分，2026-11-02，m4air 本地）

> **canonical 对账（2026-11-02）**：本文件数字为 **m4 本地代跑原值**（含 rf 跨机漂移），逐字未改写；win4070 canonical 复跑读数见 `results/rescue_dose_response_canonical/`，逐格差异见 `results/rf_canonical_v20261102/diff_*.csv`。

> 状态：**探索性初测，不构成结论**。触发条件：深挖二波五路因 402 余额中断、
> m3/win4070 断连，仅本地数据可及；per-genome 级正式剂量-反应（B4b 原设计）
> 留待机器/配额恢复后跑。

## 数据与口径
- Δ = auroc_embedding − auroc_presence，取 `results/multi_family_holdout/
  cross_family_replication.csv` 的 OK 行（三臂 = family_era_matched 的
  CTX-M/SHV/TEM 留出，logreg/rf/xgb × 格）。
- 新颖度特征来自 `results/zs_rescue_v2/profile_cells.csv`（原 family 折
  14 边缘格的 mean_n_mut / presence_margin / canon_delta_emb；与 era-matched
  同为 CTX-M 测试家族，格级近似合并）。

## 读数（全部 n=4，描述性）
- CTX-M 臂逐格 Δ vs mean_n_mut：logreg ρ=+1.0、xgb ρ=+1.0（n=4，**无统计
  意义，仅记方向**）；rf 的 presence_margin ρ=−1.0（n=4，同上）。
- logreg n_mut 中位二分（0.777）：低 n_mut 半层 mean Δ=−0.308 vs 高半层
  −0.025（各 n=2）——**方向与 D2 画像相反，但 n=2/2 为纯噪声，不作解读**。
- 臂级汇总（logreg，可信翻转）：CTX-M 1/7（mean Δ −0.001）、SHV 2/9
  （−0.094）、TEM 2/9（−0.032）——与 B3 一致。

## 结论
格级样本（4-7/臂）不足以支撑剂量-反应推断；正式版需要 per-genome
新颖度 × 残差回归（B4b 原设计，需本地全量特征 + win4070 canonical rf）。
本初测仅证明数据通路可用。
