# PROGRESS — H1-A joint ProSST-tied 臂 canonical 评测（zs_rescue_prosst_joint_canonical）

状态：**已收口（2026-11-04）**。headline：**joint_prosst2048 = 3/14**
（aztreonam/logreg、ceftazidime/logreg、ceftazidime/rf），**未突破**
indep_esmc-600m 的 4/14 上限；与 indep_prosst2048 完全同格；joint_esmc-6b 亦 3/14
（互有攻守：ProSST joint 臂赢回 ceftazidime/logreg、丢掉 meropenem/logreg）。

## 已完成

1. 依赖同步：7 张 zs 表 + sidecar rsync 至 win4070（4070 原缺
   `zs_rescue_prosst/scores/` 两表，已补并远端验签 OK）；zs_09 脚本两机 sha256
   一致（`82ca997b…50bd66`）。
2. 运行：win4070 `~/miniforge3/envs/amr`（python 3.12.15, xgboost 3.4.1），
   nohup，日志 `~/amr-plm/logs/zs09_joint_canonical.log`，约 25 分钟。
3. 全闸通过：presence 24/24、embedding 24/24（gate_tol 1e-3）、d1 闸 14 格
   within 1e-06、edge=14；1092 行（840 OK）。
4. 回传 m4 双侧逐件 `shasum -c` OK；补 `joint_arm_verdict.md`（结论 + 管线质量门
   + fp32/bf16 档注记）并签 sidecar。
5. xgb 全臂 0 救援；救援集中 logreg/rf，与既有救援画像一致（近 WT、presence 自信错、
   嵌入失效）。

## 折叠/打分开销（上游，勿重复）

m3 折叠 95/95（92 等位 ∪ 3 ref；mps fp32 10×50；pLDDT 0.970–0.975；KPC-2 校折
0.9702 vs canonical bf16 0.96948，|Δ|≈7e-4 等效）；zs_12 `--scheme joint` 打分
（masked_forwards=228、distinct_dllr=87、zero_sub=6）。
