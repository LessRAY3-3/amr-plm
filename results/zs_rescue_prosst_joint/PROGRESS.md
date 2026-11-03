# PROGRESS — H1-A joint ProSST-tied 臂评测·本地速读（zs_rescue_prosst_joint）

状态：**已收口（2026-11-04）**。本目录为 logreg/xgb 速读；headline 以
`results/zs_rescue_prosst_joint_canonical/`（win4070，含 rf）为准：
**joint_prosst2048 = 3/14，未突破 indep_esmc-600m 的 4/14**。

## 已完成

1. 输入 7 张 zs 表（含 `results/zs_rescue_prosst/scores/allele_score_joint_prosst2048.csv`，
   tied 头 sha `42146fdf9793…482b72` 硬门通过）全部 `shasum -c` OK。
2. `.venv` python 3.12.14（xgboost 3.4.1；`.venv-ci` 无 xgb，首跑 fail-closed 拦停，
   未残留半截产物）；日志 `logs/zs09_joint_local_eval.log`。
3. 全闸通过：presence 16/16、embedding 16/16、d1 闸 10 格 within 1e-06、edge=14；
   728 行（560 OK）。
4. 本地读数：joint_prosst2048 2/14（aztreonam/logreg、ceftazidime/logreg），
   indep_prosst2048 同 2/14；indep_esmc-600m 3/14（rf 两格本地不可见）。
5. 产物四件套 + `zs_rescue_prosst_joint_eval.md`，各带 .sha256（`shasum -c` OK）。

## 判读补充

joint 化对 ProSST 无额外增益亦无损失（canonical 下与 indep 孪生臂同格同分 3/14）；
两臂均缺 600m 独占的 meropenem/logreg。详见 canonical 目录 `joint_arm_verdict.md`。
