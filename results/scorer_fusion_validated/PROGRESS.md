# PROGRESS — H1-B 多打分器融合正规验证（scorer_fusion_validated）

状态：**已收口（2026-11-04）**。headline：**位点分组 OOF 下无任何融合显著优于
6B 单打**；in-sample 的 6B+ProSST greedy 0.7628（vs 6B 0.7578）**未复现**
——greedy 全流程 OOF 0.7397（Δ−0.0180 [−0.0426,+0.0063]），fixed-6B+ProSST-zmean
OOF 0.7629 仅 +0.0051、CI 过零且集合本身 in-sample 选出。**G3b 以 6B 单打为准**，
引用融合数字须带本口径（详见 `scorer_fusion_validated.md`）。

## 已完成

1. 脚本 `scripts/rv12_scorer_fusion_validated.py`（sha `aafdc581…db8c1`）：
   GroupKFold(10) on sequential_pos，z 参数/ECDF/logit-stack/greedy-inner-CV
   全部只在训练位点学；paired site-grouped bootstrap B=10,000 seed 20261015；
   口径自校验通过（6B 0.7577611064952837、ProSST-tied 0.7094032549728753
   重算 = pinned）；拒绝覆盖守卫。ruff/py_compile/--help 全过。
2. smoke（B=200）→ 正式跑，日志 `logs/rv12_fusion_validated_20261104.log`。
3. 产物四件套 + `scorer_fusion_validated.md`，各带 .sha256（`shasum -c` OK）。
4. 关键发现（以 `greedy_selections.csv` 为准）：9/10 折内层选中 6b+prosst、
   1 折选 6B 单打，但外折 OOF 反而更低——「集合选对」不泛化，是选择偏差实锤。
5. WT-LR 参照点 0.737176（`g3b_wtlr_delta_ci_B10000_tied.csv`，仅点值对照）。

## 遗留

LOG.md 条目（G3b 融合 OOF 阴性 + H1-A joint 臂 3/14）留给主 agent；红线：未
commit/push、未动 experiments/LOG.md。
