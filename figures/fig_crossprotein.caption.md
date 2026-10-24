# 图注草稿：fig_crossprotein.png

**图 X. 跨蛋白零样本排序能力：12 个单蛋白 DMS 集 × 3 个蛋白语言模型的
Spearman ρ。** 每行一个 assay（按 ESMC-6B 的 ρ 由低到高排序），三色点分别为
ESM2-650M / ESMC-600M / ESMC-6B 的 masked-marginal ΔLLR 与 DMS 分数的
Spearman 相关；蓝带为 TEM-1（BLAT_ECOLX）四集，红带为人源蛋白三集。误差线
为 bootstrap 95% CI（扩面 8 集自带；TEM-1 四集的 base 行在
`g3a_spearman_summary.csv` 中未附 CI，故仅画点）。

结果：**蛋白家族依赖的结论在三模型下成立**——细菌/AMR 酶上 6B 随规模占优
（M.HaeIII MTase 0.528→0.664→**0.762**；APH(3') 0.601→0.650→**0.711**；
AAC(6') 0.491→0.498→**0.526**），TEM-1 四集 6B 全面小幅领先
（Δ≈+0.02~+0.06）；**VIM-2（唯一非 TEM β-内酰胺酶）6B 0.734 仅追平 ESM2
0.738**，"6B 优于 ESM2"不外推全 β-内酰胺酶家族；**人源蛋白反噬**——HRAS 单调
恶化 0.500→0.364→**0.276**，CYP2C9 活性 ESM2 0.679 领先（6B 0.619），TPMT
600M 最高（0.561）而 6B 回落（0.514）。

集合口径备注：数据源 `results/zero_shot_extended/summary.csv` 含 **8 个**扩面
assay（VIM-2/AAC/APH/DHFR/MTH3/TPMT/CYP2C9/HRAS），与 TEM-1×4 **无一重复**，
故本图为 **12 个唯一 assay**（4+8）；`docs/report_draft.md` 表头"跨蛋白（11 集）"
与数据不符（4+8=12），建议报告侧统一改 12 或注明被排除的具体 assay。

数据：`results/zero_shot_tem1_calibration/g3a_spearman_summary.csv`（TEM-1）+
`results/zero_shot_extended/summary.csv`（扩面 8 集，三模型 24 行）。作图：
`scripts/rv05_figures.py`。
