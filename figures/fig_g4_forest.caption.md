# 图注草稿：fig_g4_forest.png

**图 X. G4 微调经济学五档森林图：39 格微调头相对 presence 基线的 ΔAUROC 与
grouped paired bootstrap 95% CI。** 每行一格（物种 × 药 × 档），x 为
ΔAUROC = AUROC(微调头) − AUROC(presence 基线)；每格按 **auroc_presence 最优
模型行**（logreg/rf/xgb 三行中 presence AUROC 最高者）取数，误差线为
B=10,000 grouped paired bootstrap 95% CI（`results/ft_paired_delta/
paired_delta_*_vs_presence.csv`，presence 基线在微调测试人群重拟合）。
竖虚线为零。**实心点 = CI 全负（显著劣于 presence）**，空心点 = CI 跨零。

结果：**严格翻盘 0/39**（无一格 CI 下界 > 0）；**31/39 格显著劣于 presence**
（CI 上界 < 0）——tier1 frozen-600M+head 5/5、tier2 LoRA-600M (ft01) 3/5、
tier3 fullFT-300M (ft02) 5/5、tier4 fullFT-600M 5/5、tier5 多任务序数头 (ft03)
13/19。能力越强的档伤得越重的方向性在图上一目了然。

口径备注：报告正文 tier5 的"11/19 显著劣"来自另一行选取口径；本图按审稿
加固指定的"auroc_presence 最优行"口径为 13/19（logreg 行口径 12/19，rf/xgb
行口径各 8/19）。两口径下"0 格严格翻盘"的 G4 终判不变。

数据：`results/ft_paired_delta/paired_delta_{ft_tier1,ft01,ft02,ft_tier4,ft03}_vs_presence.csv`
（status=OK 全格）。作图：`scripts/rv05_figures.py`。
