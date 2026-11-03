# C4.3 正式序列通道：`gene_sequences.fa` vs 等位重建代理

- 问题：C4.3 的 pooled 序列通道此前只能用 27 号**等位级确定性重建**当代理（同一等位在不同基因组的
  位点被折叠成同一条序列）。本轮从远端 assemblies + AMRFinder 逐位点坐标产出真·观察蛋白序列，
  用 `16_kmer_baseline --feature-mode pooled_kmer` 在同一切分/同一 loci 集上重跑，量化代理与真序列的差。
- 执行机：提取与 A/B 的 16 号跑在 **win4070**（Ubuntu，AMRFinder 4.2.7 环境）；本地产物校验、
  代理 FASTA、A/B 汇总与文档在 **m4**。含 rf 的读数一律 **未跑**，标 `pending_canonical_win4070`。

## 1. 正式通道产物

| 项 | 值 |
|---|---|
| 输入 assemblies | 13,502 个 `.fna`（soft-masked），labels 13,502 个基因组**全命中** |
| 输入 AMRFinder 输出 | `amrfinder/<gid>.tsv` 共 22,866 份，labels 命中 13,502/13,502 |
| 位点提取成功 | **19,698 / 19,701**（3 个失败见 §3） |
| 唯一蛋白序列 | **405** 条（aa 长度 246–390） |
| 链方向 | `+` 10,083 / `-` 9,615 |
| Method | ALLELEX 19,385 / BLASTX 313 |
| 交叉验证 | `nt_length == 3 × aa_length` **全 19,698 为真**；翻译长度对 report `Target length` **100% 一致** |
| 产物 | `data/processed/gene_sequences.fa`（sha `cae21a648e8f898c…`，6.7MB）+ `gene_sequences_nt.fa`（18MB）+ 全部 `.sha256` sidecar；清单/排除/基因组完成度 csv 与 provenance 在 `results/gene_sequences/` |

坐标语义（实测确认）：TSV `$2` Contig、`$3` Start、`$4` Stop、`$5` Strand，1-based 闭区间，
coding span **不含终止子**（例：858 nt = 286 aa）。

## 2. 代理与真序列差多少

`scripts/35b_proxy_loci_fasta.py` 把 27 号等位重建表达成**同格式 per-locus FASTA**，
并对存储的重建产物做**逐字节锚**（`reconstructed_allele_seqs.fa` sha 一致才继续，否则 SystemExit）。

| 量 | 值 |
|---|---|
| 两通道共同位点 | 19,698（位点集完全相同，故 A/B 只差序列来源） |
| **蛋白序列不同的位点** | **403 个 = 2.0459%** |
| 唯一序列数 | canonical **405** vs proxy **239** |
| 折叠比 | 1.6946 |

## 3. A/B：pooled_kmer 通道（family_era_matched，logreg/xgb，seeds 42,43,44，B=10,000）

44 格里 **14 格两通道都可评**，30 格两边同为 `UNAVAILABLE_CLASS_COUNTS`（同一原因，非通道差异）；
Klebsiella pneumoniae 格两通道均不可评。

Escherichia coli，logreg 逐格 AUROC（Δ = canonical − proxy）：

| drug | canonical | proxy | Δ |
|---|---|---|---|
| ampicillin | 0.5422 | 0.1928 | **+0.3494** |
| cefotaxime | 0.7710 | 0.6407 | +0.1303 |
| aztreonam | 0.7891 | 0.7073 | +0.0818 |
| ceftazidime | 0.7993 | 0.7743 | +0.0251 |
| ceftriaxone | 0.3563 | 0.4021 | **−0.0458** |
| ertapenem | 0.2055 | 0.2055 | 0.0000 |
| piperacillin/tazobactam | 0.7550 | 0.7550 | 0.0000 |
| **macro（7 格）** | **0.6026** | **0.5254** | **+0.0773** |

xgb：canonical macro 0.5069 vs proxy 0.5000（Δ +0.0069），7 格里 5 格两边都退化到 0.5。

**读数**：代理确有系统性乐观/失真——2.05% 位点序列不同，macro 上真序列通道比代理**高 0.077**，
7 格中 4 胜 1 负 2 平（最大位移在 ampicillin，+0.349）。但**结论方向不变**（见 §4）。

## 4. 对 C4.3 结论的复验：不可约性成立

leading 三格（ceftriaxone、ertapenem、piperacillin/tazobactam）logreg：

| 通道 | 逐格 AUROC | macro | vs embed0 线 0.638 |
|---|---|---|---|
| canonical（真观察序列） | 0.356 / 0.205 / 0.755 | **0.439** | 低于线 −0.199 |
| proxy（等位重建，同 loci 集） | 0.402 / 0.205 / 0.755 | **0.454** | 低于线 −0.184 |

proxy 的 0.454 与该臂原报告的 0.452 基本一致（差 3 个被排除位点）→ 复现锚通过。
**两条通道都远低于零标签嵌入线 0.638，因此 C4.3「协议估计量下序列通道不可购买」在正式通道下复验通过。**
即：把代理换成真序列虽然改变了逐格数值（最大 +0.349），但没有把任何一格推过 embed0 线。

## 5. 遗留与限制

1. **3 个位点翻译失败**（歧义碱基，不顶替、不静默补）：
   `562.57276|…|blaTEM`（NNN@idx83）、`573.1722|…|blaSHV-12`（GGR@idx231）、
   `573.5661|…|blaCTX-M`（GAN@idx235）。
   这 3 个基因组在 family / family_era_matched 均为 **excluded**（故本轮 A/B 不受影响），
   但在 random / time / genome_ani99_grouped / dedup95_balanced 为 **train**，
   且 `573.1722` 在 **genome_clonal 的 test**。
   → 正式通道在这些切分上会因 `16_pooled_features` 缺 sid 直接 ValueError（fail-closed，不顶替），
   **当前只能在 family_era_matched 上跑**；要跑其余切分需先决定这 3 个位点的处置口径。
2. **AMRProt 100% identity 交叉验证未做**——参考库未定位；本轮的独立验证靠
   `nt_length == 3×aa_length` 与翻译长度对 `Target length` 100% 一致两条内部一致性检验。
3. **整套 `experiments/irreducibility_eval.py` 未重跑**：其 `anchors["gene_sequences_fa"]`
   仍是 main() 内硬编码 `status="blocked"`，全套是 30 分钟级重跑器；本轮只在同 loci 集上重算了
   pooled_kmer 系臂（§4），并把 `results/irreducibility/irreducibility.md` 的 blocked **状态注记**
   更新为「已建成并复验、结论不变」（**未改任何数字**）。
4. Kp 格两通道全不可评（类计数），故正式通道未在 Kp 上给出任何读数。

## 6. 产物

| 文件 | sha256 前 16 |
|---|---|
| `scripts/35_extract_gene_sequences.py` | `240ce9d4041a693b` |
| `scripts/35b_proxy_loci_fasta.py` | `6b00409e91904e62` |
| `scripts/35c_gene_sequences_channel_ab.py` | `6594f081034458f2` |
| `data/processed/gene_sequences.fa` | `cae21a648e8f898c` |
| `results/gene_sequences/proxy_loci.fa` | `3c0dd10e0eab0d48` |
| `results/gene_sequences/metrics_pooled_kmer_canonical.csv` | `46ee732ea5b58f83` |
| `results/gene_sequences/metrics_pooled_kmer_proxy.csv` | `d8175b0ea8fd192a` |
| `results/gene_sequences/pooled_kmer_canonical_vs_proxy.csv` | `84595a8340a5676b` |
| `results/gene_sequences/pooled_kmer_channel_ab_summary.csv` | `2e4c5e8a06fc9e9f` |
| `results/gene_sequences/gene_sequences_channel_ab.provenance.json` | 含 **regeneration_anchor**：两通道重跑 metrics **逐字节一致** |

全部产物带 `.sha256` sidecar（`digest␣␣name` 格式）；`35c --rerun` 会重跑 16 号两个通道并
要求与存储 metrics 逐字节相同，否则 fail-closed。未做 git commit/push；未写 `experiments/LOG.md`。
