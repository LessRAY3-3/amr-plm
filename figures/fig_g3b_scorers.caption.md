# 图注草稿：fig_g3b_scorers.png

**图 X. KPC-2 单突变全扫描上四个打分器的 beneficial-vs-rest AUROC。**
n=5,567 个单突变，其中 37 个为定向进化金标准有益替换（Nat Ecol Evol 2025
Fig.5B Source Data，doi:10.1038/s41559-025-02804-6，37 unique）。柱高为各打分器 dllr 的 AUROC，误差线为
bootstrap 95% 置信区间（ESM2-650M/ESMC-600M/ESMC-6B 沿用 `zs_02_g3_stats.py`
B=10,000、seed=20261015；ProSST-2048 为本次补算，B=1,000、同 seed、同重采样
方案，故其 CI 略保守）。虚线为三条位点评分基线：随机期望 0.5、Ω-loop
（sequential 164–182）one-hot 0.603、known-decision 位点
{93,168,170,178,239,272} one-hot 0.612。三个序列 pLM（0.706/0.734/0.758）
均超过 one-hot 基线，ESMC-6B 最优；ProSST-2048（结构 token 路线）
AUROC=0.461，CI 跨 0.5，不优于随机——多打分器在"定向进化有益"这一任务上
出现实质分歧，案例报告中如实并列，不以单一打分器定论。

数据：`results/g3b_kpc2/g3b_auroc_summary_v2.csv`。
