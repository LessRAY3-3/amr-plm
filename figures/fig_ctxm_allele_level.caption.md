# 图注：fig_ctxm_allele_level.png

**图 X. CTX-M 等位级正式化：family 折两个赢格的等位排序、谱系结构与第二镜头（dllr）。**
左列上下两格为两个赢格（logreg × ESMC-600M 基因组嵌入，seeds 42/43/44 平均）——
由于本折 test 基因组嵌入即其 CTX-M 等位嵌入的均值池化，基因组排序在纯单等位基因组上
逐位等于等位排序，故直接以**等位嵌入在赢格 logreg 头下的平均决策值**作 x（闸门：等位
决策值与纯单等位携带者的基因组分数中位数 Spearman ρ=1.0，两格均过；AUROC 与
`family_lofo_eval.csv` 逐格 |Δ|<1e-9）。上格 piperacillin/tazobactam（9 个已定级等位，
298 个已定级基因组），下格 ertapenem（6 个等位，74 个基因组）；家族级裸调用 `blaCTX-M`
（pip 4 + erta 1 个基因组）无法定级、不在图中，pip-tazo 的 1 个双等位基因组
（CTX-M-15+27）计入其主等位 CTX-M-15 组。y 轴等位按 pip-tazo 决策值降序固定，两格与
右列共用。点大小 ∝ √(组内基因组数)（图例 n=1/20/138）；点颜色 = 该组在**该格**内的
主导 MLST 型（同 ST 跨面板同色，便于对照谱系）；黑边 + `#R` 标注 = 该组含耐药携带者
（两格各 2 个 R 基因组：pip-tazo 为 CTX-M-191/ST964 与 CTX-M-14/ST131；ertapenem 两
个 R 均在 ST131，分别携带 CTX-M-27 与 CTX-M-14；562.42833 两格同为 R）。右列为第二
镜头：同一等位的零样本 joint ΔLLR（dllr，ESMC-600M masked-marginal，参照=家族库 WT，
逐等位序列计算、不含任何队列/谱系信息；CTX-M-15 为家族 WT 故 dllr=0 是定义值），
点大小/颜色沿用 pip-tazo 格以便逐行对照。**读图要点**：(1) 嵌入决策值把 9 个等位压缩在
pip-tazo 约 0.024 log-odds、erta 约 0.010 log-odds 的窄带内给出稳定排序；(2) 排序两端在 dllr
镜头下大幅反序——CTX-M-191 嵌入全场最高但 dllr 全场最低（−5.63），CTX-M-8 嵌入最低
但 dllr 次高（+3.80），两镜头不收敛（pip-tazo Spearman ρ=−0.52，erta ρ=+0.20）；
(3) R 事件不随等位跨谱系复现：CTX-M-14 组的 pip-tazo 唯一 R 落在 ST131，其主导谱系
ST428 的 24 株全 S——等位轴与谱系轴在本折深度共线，图中颜色结构（CTX-M-27 的 94%
ST131）即共线性的直接可视化。

数据与脚本：`results/embed_baseline/ctxm_strengthening_overview.json`（输入 sha256 链）
+ `scripts/embed_03_ctxm_st_strengthening.py`（dpi 220；置换检验 B=10,000、seed 42）。
完整数值表见同目录 `ctxm_st_allele_summary.csv` / `ctxm_convergence_allele.csv` /
`ctxm_strengthening_stats.csv`，结论见 `ctxm_strengthening.md`。
