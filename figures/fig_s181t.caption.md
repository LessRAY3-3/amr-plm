# 图注草稿：fig_s181t.png

> **勘误重制（2026-11-02，`prosst_untied_head_2026-11-02`）**：本图已按 **tied
> LM head** 口径重制（原图 sha `2212e79014a5…` 废止）。右面板的 ProSST 分数
> 全部来自 `*_tied` 产物：S181T 结构分由旧 **+0.764249（面板 p97.4）** 变为
> **−1.168691（p25.8，173/233 条更高）**，**低于 WT 锚 0**——旧版"三线一致支持
> S181T"的叙述作废，结构线不再提供正向支撑（详见
> `results/esm3_design/recheck_summary.md` 勘误标记与
> `results/prosst_untied_erratum/erratum.md`）。

**图 X. S181T（ESM3 生成候选）在三条证据线上的定位——结构线在 tied 口径下翻转。**
左/中：KPC-2 单突变全扫描（5,567 个单突变）的 masked-marginal ΔLLR 分布，
竖线为 S181T——ESMC-600M **+2.875，排名 27/5,567（top 0.5%）**；ESMC-6B
**+2.094，排名 60/5,567（top 1.1%）**。且 S181 位 19 种替换中 **T 在两个全扫表中
均为全场最优**（600M 次优 S181L −0.625；6B 次优 S181A −3.28）——效应是替换
特异的，不是"该位宽松"。右：ESMFold2 折叠 + ProSST-2048（tied 头）在临床等位
面板（n=233 条 status=ok，mean +0.1925 / std 2.7997）上的分数分布，S181T
**−1.169，p25.8**（173/233 更高，z=−0.49），**低于 WT KPC-2 的构造性基线 0**，
也低于案例等位 KPC-31（D178Y+H272Y，tied **−0.374，p42.5**，灰点线）。
⇒ 两条序列线仍正向、结构线转为中性偏负：S181T 的支撑从"三线"减为
**两线＋文献无反证**，G5「candidate, not validated」立场因此被**强化**而非削弱
（其唯一的结构学"有益"证据本就是随机头伪影）。

口径备注：600M 全扫表（m3 MPS bf16 产出）中 S181T 为 +2.875/rank 27；
`results/esm3_design/recheck_summary.md` 的 win4070 joint 独立复算值为
+3.0000/rank 28——跨后端 bf16 舍入差，符号与排序完全一致，不影响任何判定。
6B 侧复核查表值与全扫表一致（+2.09375，rank 60）。文献侧：S181（Ambler
S182）无裸替换记载，无反证（见 recheck_summary.md 文献对表节）。

数据：`results/g3b_kpc2/esmc-600m__kpc2_full_scan.csv`、
`results/g3b_kpc2/esmc-6b__kpc2_full_scan.csv`、
`results/prosst_kpc_panel/scores_tied.csv`（S181T 折叠分来自
`results/prosst_design_check/scores_tied.csv` −1.168691，sha `1c60ae3599fd…`，
头 sha `42146fdf9793…`）。作图：`scripts/rv05_figures.py --figs fig_s181t`。
旧图数据源 `scores.csv` / `prosst_design_check/scores.csv` 已废止、仅作审计。
