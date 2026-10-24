# 图注草稿：fig_allele_embedding_space.png

**图 X. 等位嵌入空间的家族几何：家族级聚类与家族内功能梯度。** 面板 A 为
ESMC-600M 等位嵌入（1152 维残基均值池化）的 UMAP 二维投影
（`n_neighbors=15`、`min_dist=0.5`、`seed=42`），每点一条唯一蛋白序列，共 **342**
个等位——缓存含 354 个等位 id，其中 12 个无编号家族级 call 与编号等位序列完全
相同（如 CTX-M ≡ CTX-M-15、SHV ≡ SHV-1），去重时保留编号等位。按家族着色
TEM / SHV / CTX-M / KPC / OXA / CMY / 其他（n = 40 / 79 / 46 / 13 / 29 / 17 /
118），CTX-M 一律用星形标记以突出其两个子块；标注 TEM-1、SHV-1、CTX-M-15、
KPC-2、KPC-31 五个参考等位。各家族在投影中形成边界清晰的孤岛，**CTX-M 自身再
分为两个子块（18 + 28 个等位，子块中心相距 0.13，约为 TEM–SHV 家族中心间距
0.25 的一半）**，46/46 个 CTX-M 等位的最近邻等位仍落在 CTX-M 内（家族纯度 1）。
面板 B 给出原始 1152 维空间（L2 归一化）中家族中心的欧氏距离，是面板 A 邻域
关系的定量读数：最紧的具名家族对为 **TEM–SHV（0.25）**，而 **CTX-M 最近的家族
中心是 KPC（0.26）**，其后才是 SHV（0.37）与 TEM（0.39）——家族折"纯 TEM/SHV
训练 vs 纯 CTX-M 测试"横跨的是一道真实几何间隙，**几何邻近本身并不能解释迁移
成功**（"其他"为 23 个家族的异质聚合体，其中心不代表任何单一家族，仅作背景参照）。
面板 C 比较 TEM / SHV / CTX-M 三家族内"到家族 medoid 的距离"分布（同一 L2
归一化空间，欧氏）：TEM 中位 0.023（medoid = TEM-19）、SHV 0.026（medoid =
SHV-1）、CTX-M 0.124（medoid = CTX-M-3）——**家族内离散度并非零**，家族内部
呈连续梯度（家族内两两距离均值 TEM 0.037 / SHV 0.038 / CTX-M 0.113，而
TEM↔SHV 最近距离约 0.23，家族内比家族间紧约 6 倍），且 CTX-M 的家族内跨度约为
TEM/SHV 的 5 倍、分布右偏，与面板 A 的双子块结构一致。**机制注记：家族级聚类 ≠
功能排序；跨家族零样本迁移的可行性来自家族内部连续的功能梯度，而不是家族中心在
几何上的相互靠近——投影中的"孤岛"是家族身份的读出，岛内的连续位移才是功能信号
承载的地方。**

数据：`results/embeddings/esmc600m_allele.npz`（354 等位 × 1152，文件 sha256
`d1d95971357c…`，`model=biohub/ESMC-600M`、`pooling=mean_residue`，与
`experiments/LOG.md` 记录一致）+ `data/processed/allele_seqs.fa`（序列去重依据）+
`data/processed/bla_variant_labels.csv`（204 行 `gene_family` 与家族 token 规则
逐行交叉核对，0 处不一致）。家族 token = allele_id 首段字母大写（`CTX-M-15` →
`CTX`），与 `embed_02_bla_ablation_pool.py` / `embed_02_family_lofo_pool.py` 同规。
UMAP 约 13 s 跑完，未触发 PCA 兜底（`--proj pca` 路径已单独验证可用）。作图：
`scripts/rv07_fig_allele_embedding_space.py`（dpi 220）。

**Figure X. Family-level geometry of the allele embedding space: clustering by
family and functional gradients within families.** Panel A is a UMAP 2-D
projection (`n_neighbors=15`, `min_dist=0.5`, `seed=42`) of the ESMC-600M allele
embeddings (1152-d residue mean-pool), one point per unique protein sequence —
**n = 342**; the cache holds 354 allele ids, of which 12 unnumbered family-level
calls are sequence-identical to a numbered allele (e.g. CTX-M ≡ CTX-M-15,
SHV ≡ SHV-1) and the numbered allele is kept. Points are coloured by family
TEM / SHV / CTX-M / KPC / OXA / CMY / other (n = 40 / 79 / 46 / 13 / 29 / 17 /
118), with CTX-M drawn as stars to expose its two sub-blocks; the reference
alleles TEM-1, SHV-1, CTX-M-15, KPC-2 and KPC-31 are annotated. Every family
forms a sharply bounded island, and **CTX-M itself resolves into two sub-blocks
(18 + 28 alleles; their centroids sit 0.13 apart, about half the TEM–SHV centroid
gap of 0.25)**; all 46 CTX-M alleles have their nearest-neighbour allele inside
CTX-M (family purity 1). Panel B reports Euclidean distances between family
centroids in the original 1152-d space (L2-normalised) — the quantitative
read-out behind the neighbourhoods in panel A: the tightest named pair is
**TEM–SHV (0.25)**, whereas **CTX-M's nearest family centroid is KPC (0.26)**,
followed by SHV (0.37) and TEM (0.39). The family split "pure TEM/SHV train vs
pure CTX-M test" therefore crosses a genuine geometric gap, and **geometric
proximity by itself does not account for the transfer** ("other" is a
heterogeneous aggregate of 23 families whose centroid stands for no single
family and is shown only as background). Panel C compares the within-family
distance-to-medoid distributions for TEM / SHV / CTX-M (same L2-normalised
space, Euclidean): TEM median 0.023 (medoid = TEM-19), SHV 0.026 (medoid =
SHV-1), CTX-M 0.124 (medoid = CTX-M-3) — **within-family dispersion is not
zero**: each family carries a continuous internal gradient (mean pairwise
within-family distance 0.037 / 0.038 / 0.113 for TEM / SHV / CTX-M versus a
TEM↔SHV nearest distance of ~0.23, i.e. within-family roughly 6× tighter than
between-family), CTX-M spans about 5× more than TEM/SHV and is right-skewed,
matching the two sub-blocks in panel A. **Mechanism note: family-level
clustering is not a functional ordering — the feasibility of cross-family
zero-shot transfer comes from continuous functional gradients *within* each
class, not from the family centroids being close to one another in geometry;
the islands in the projection read out family identity, while the continuous
displacements inside each island are where the functional signal lives.**

Data: `results/embeddings/esmc600m_allele.npz` (354 alleles × 1152, file
sha256 `d1d95971357c…`, `model=biohub/ESMC-600M`, `pooling=mean_residue`,
matching the record in `experiments/LOG.md`) + `data/processed/allele_seqs.fa`
(basis for sequence de-duplication) + `data/processed/bla_variant_labels.csv`
(all 204 `gene_family` rows cross-checked against the family-token rule, 0
mismatches). Family token = leading alphabetic run of the allele id
(`CTX-M-15` → `CTX`), the same convention as `embed_02_bla_ablation_pool.py`
and `embed_02_family_lofo_pool.py`. UMAP completed in ~13 s, so the PCA
fallback was not needed (the `--proj pca` path was verified separately). Plot:
`scripts/rv07_fig_allele_embedding_space.py` (dpi 220).
