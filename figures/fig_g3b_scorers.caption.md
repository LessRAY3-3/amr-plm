# 图注草稿：fig_g3b_scorers.png

> **勘误重制（2026-11-02，`prosst_untied_head_2026-11-02`）**：本图已重制
> （原图 sha `28ed52d12740…` 废止）。ProSST 行改用 **tied LM head** 口径、
> CI 统一到 **B=10,000**：旧柱 **0.461（B=1,000，CI 跨 0.5）** 作废——该值来自
> checkpoint 缺失、被 transformers 5.x 随机初始化的 LM 头，逐次运行都不同。
> 图中四行现为同一 B=10,000 位点分组 paired bootstrap 口径（seed 20261015）。

**图 X. KPC-2 单突变全扫描上四个打分器的 beneficial-vs-rest AUROC。**
n=5,567 个单突变，其中 37 个为定向进化金标准有益替换（Nat Ecol Evol 2025
Fig.5B Source Data，doi:10.1038/s41559-025-02804-6，37 unique）。柱高为各打分器
dllr 的 AUROC，误差线为 bootstrap 95% 置信区间（ESM2-650M/ESMC-600M/ESMC-6B
沿用 `zs_02_g3_stats.py` B=10,000、seed=20261015；ProSST-2048 用
`scripts/rv01_prosst_g3b_ci.py` **同口径同 seed** 重算，`--scan` 指向
`prosst-2048__kpc2_full_scan_tied.csv`）。虚线为三条位点评分基线：随机期望 0.5、
Ω-loop（sequential 164–182）one-hot 0.603、known-decision 位点
{93,168,170,178,239,272} one-hot 0.612。

四个打分器**全部超过两条 one-hot 基线**：ESMC-6B 0.758（0.669–0.837）>
ESMC-600M 0.734（0.644–0.816）> **ProSST-2048 0.709（0.646–0.770，tied）** >
ESM2-650M 0.706（0.612–0.793）。即结构 token 路线**居中偏上**，不是此前记载的
"最弱/接近随机"；但**没有任何打分器的 CI 支持 G3b 完整预注册 PASS**——对三条
基线的位点分组 ΔCI 下界并非全部 > 0（见
`results/g3b_kpc2/g3b_wtlr_delta_ci_B10000_tied.csv`）。多打分器在同一任务上
仍有实质分歧（0.706–0.758 跨约 0.05），案例报告中如实并列、不以单一打分器定论；
top-40 有益富集整体很低（esm2-650m 1/40、esmc-600m 2/40、esmc-6b 3/40，
ProSST tied **0/40**；定向进化有益集含大量 destabilizing/passenger 突变）。

数据：ESM 三行 `results/g3b_kpc2/g3b_auroc_summary_v2.csv`（未改写，其 prosst 行
仍为废止的 untied 值）；ProSST 行 `results/g3b_kpc2/prosst_g3b_ci_B10000_tied.csv`
（sha `a2e03b330882…`）。作图：`scripts/rv05_figures.py --figs fig_g3b_scorers`。
