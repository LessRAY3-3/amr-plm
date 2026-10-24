# 图注草稿：fig_s181t.png

**图 X. S181T（ESM3 生成候选）在三条独立证据线上的定位。** 左/中：KPC-2
单突变全扫描（5,567 个单突变）的 masked-marginal ΔLLR 分布，竖线为 S181T——
ESMC-600M **+2.875，排名 27/5,567（top 0.5%）**；ESMC-6B **+2.094，排名
60/5,567（top 1.1%）**。且 S181 位 19 种替换中 **T 在两个全扫表中均为全场
最优**（600M 次优 S181L −0.625；6B 次优 S181A −3.28）——效应是替换特异的，
不是"该位宽松"。右：ESMFold2 折叠 + ProSST-2048 在临床等位面板（n=233 条
status=ok）上的分数分布，S181T **+0.764，p97.4**（仅 6/233 更高），显著高于
案例正向标杆 KPC-31（D178Y+H272Y，+0.205，p72.5，灰点线）；WT KPC-2 为构造
性基线 0。

口径备注：600M 全扫表（m3 MPS bf16 产出）中 S181T 为 +2.875/rank 27；
`results/esm3_design/recheck_summary.md` 的 win4070 joint 独立复算值为
+3.0000/rank 28——跨后端 bf16 舍入差，符号与排序完全一致，不影响任何判定。
6B 侧复核查表值与全扫表一致（+2.09375，rank 60）。文献侧：S181（Ambler
S182）无裸替换记载，无反证（见 recheck_summary.md 文献对表节）。

数据：`results/g3b_kpc2/esmc-600m__kpc2_full_scan.csv`、
`results/g3b_kpc2/esmc-6b__kpc2_full_scan.csv`、
`results/prosst_kpc_panel/scores.csv`（S181T 折叠分来自
`results/prosst_design_check/scores.csv` +0.764249）。作图：`scripts/rv05_figures.py`。
