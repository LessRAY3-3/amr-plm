# 图注草稿：fig_imipenem_era.png

**图 X. 时间折大肠杆菌 imipenem 格的"机制时代切换"反向证据：KPC 期训练 → NDM 期
测试，嵌入头被构成漂移反转（post-hoc 诊断，logreg 头）。** 左面板 A 为碳青霉烯酶
等位构成堆叠条：train-R（≤2017，24 个 R）vs test-R（2018–2022，69 个 R），每个
基因组按其碳青霉烯酶等位计一次。train-R 中 9 个携带 KPC（KPC-3 ×6、KPC-2 ×3）、
5 个携带 NDM（NDM-5 ×2、NDM-1/7/9 各 ×1）、10 个不携带任何碳青霉烯酶——KPC 主导
的训练期；test-R 则 69/69 全部携带 NDM（NDM-5 ×59、NDM-4 ×8、NDM-1 ×2），其中
10/69 同时共携带 OXA-48 类 OXA-181（计入其 NDM 段，无基因组携带两个 NDM）。
训练期的 24 个 R 里嵌入头唯一可见的碳青霉烯酶信号以 KPC 为主，测试期等位构成
整体漂移到 NDM 时代。

右面板 B 为 73 个 test 基因组（69R/4S）的逐基因组分数排序图：x 为按分数降序的
排名，y 为 logreg 三 seed（42/43/44）平均分，红 = R、蓝 = S。嵌入头（AUROC 0.199）
把 3 个仅携带 CMY-2 的同克隆 S 基因组（562.45846/51/52）排在第 1–3 名/73，高于
全部 69 个 R——嵌入分数整体被压缩到近零（S ≈ 0.03 vs R 地毯 ≈ 0.02），排名微小的
系统性反向即把 AUROC 压到 0.199（插图为 ranks 1–12 放大）；presence one-hot 头
（AUROC 1.000）则把 4 个 S 排在最末、69 个 R 单调可分。这是"嵌入头部学的是 train
期等位构成（含 34% 零向量 S 结构）、构成漂移即失效"的极端例证——与词表无关
（该格 5 个 OOV 等位全部在 R 侧、嵌入缺失 0），而与 `time_mechanism.md` §4 的
构成漂移（TVD）假说一致。

口径警示：单格 post-hoc 探索性诊断（非预注册），logreg 头口径；分数由
`experiments/imipenem_era_fig.py` 以 16/20 号脚本同款核与同款特征 npz 复算
（AUROC 0.199/1.000 与 `paired_delta_vs_presence_time.csv` 逐位一致）；
train-R 仅 24 个阳性，本图只可视化已发表的复算结果，不构成独立统计证据。

数据：`data/processed/audit_v3/labels_genome_drug.csv`、
`data/processed/splits/time.npz`、`data/processed/amrfinder_variants.csv`、
`results/embeddings/genome_features_esmc600m.npz`；逐基因组分数见
`results/embed_baseline/fig_imipenem_era_scores.csv`。作图：
`experiments/imipenem_era_fig.py`。

**Figure X. Imipenem era-switch reversal in the time-fold E. coli cell (post-hoc
diagnosis, logreg head): KPC-era train → NDM-era test.** Panel A: stacked
carbapenemase composition of train-R (≤2017, 24 R genomes) vs test-R
(2018–2022, 69 R genomes); each genome is counted once under its carbapenemase.
Train-R is KPC-dominated (KPC-3 ×6, KPC-2 ×3; NDM only ×5 total; 10/24 carry no
carbapenemase), whereas test-R is 69/69 NDM (NDM-5 ×59, NDM-4 ×8, NDM-1 ×2);
10/69 test-R genomes co-carry the OXA-48-like OXA-181 and are counted under
their NDM allele. The carbapenemase signal the embedding head saw during
training is therefore KPC-centric, while the test era is uniformly NDM.

Panel B ranks the 73 test genomes (69R/4S) by mean logreg score (seeds
42/43/44; red = R, blue = S). The embedding head (AUROC 0.199) places the 3
clonal CMY-2-only S genomes (562.45846/51/52) at ranks 1–3 of 73, above all 69
R genomes — scores are compressed near zero (S ≈ 0.03 vs an R carpet ≈ 0.02, see
the ranks 1–12 inset), so a mild systematic reversal is enough to crush AUROC
to 0.199, while the presence one-hot head (AUROC 1.000) puts all 4 S at the
bottom with a cleanly monotone R ranking. This is the extreme illustration of
"the embedding head learned the train-era allele composition (including the
34%-zero-vector S structure) and fails under composition drift" — unrelated to
vocabulary shift (all 5 OOV alleles of this cell sit on the R side; embedding
missing = 0) and consistent with the composition-drift (TVD) account in
`time_mechanism.md` §4.

Caveat: single-cell post-hoc exploratory diagnosis (not pre-registered),
logreg head; scores are recomputed by `experiments/imipenem_era_fig.py` with
the exact 16/20 kernels and feature npz (AUROC 0.199/1.000 match
`paired_delta_vs_presence_time.csv` digit for digit). Train-R has only 24
positives; the figure visualizes a reproduced diagnosis, not an independent
statistical result.

Data: `data/processed/audit_v3/labels_genome_drug.csv`,
`data/processed/splits/time.npz`, `data/processed/amrfinder_variants.csv`,
`results/embeddings/genome_features_esmc600m.npz`; per-genome scores in
`results/embed_baseline/fig_imipenem_era_scores.csv`. Plot:
`experiments/imipenem_era_fig.py`.
