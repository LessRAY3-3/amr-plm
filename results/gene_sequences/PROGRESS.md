# gene_sequences extraction — progress

- updated: 2026-11-02T12:50:25Z
- machine: lessray-JiguangX-Series-GM6AQ7C / Python 3.12.15
- loci selected: 19701  ok: 19698  excluded: 3
- proteins written: 19698 (unique sequences 405)
- fasta: data/processed/gene_sequences.fa sha256 cae21a648e8f898c…
- nt fasta: data/processed/gene_sequences_nt.fa sha256 b10140e76ca69ed4…
- provenance: results/gene_sequences/gene_sequences.provenance.json
- excluded_by_status: {"translate_failed": 3}
- rule: report coordinates + strand -> CDS -> table-11 translation; translated length == report Target length; no substitution

## downstream（同目录，非提取器写入）

- 代理对照 FASTA：`proxy_loci.fa`（sha `3c0dd10e0eab0d48…`，`scripts/35b_proxy_loci_fasta.py`，
  对 27 号存储重建产物**逐字节锚定通过**）；19,698 位点中 **403 个（2.0459%）与真序列不同**，
  唯一序列 canonical 405 vs proxy 239（折叠比 1.6946）。
- pooled_kmer A/B（family_era_matched，logreg/xgb，seeds 42,43,44，B=10,000）：
  `metrics_pooled_kmer_canonical.csv` / `..._proxy.csv`（各 44 格，**14 格两通道可评**，
  30 格同为 `UNAVAILABLE_CLASS_COUNTS`）；对比表 `pooled_kmer_canonical_vs_proxy.csv` +
  `pooled_kmer_channel_ab_summary.csv`；`scripts/35c_gene_sequences_channel_ab.py --rerun`
  重跑两通道并要求 metrics **逐字节一致**（已通过，两通道 `byte_identical: true`），
  provenance `gene_sequences_channel_ab.provenance.json`。
  读数：Ec logreg canonical macro 0.6026 vs proxy 0.5254（Δ **+0.0773**，4 胜 1 负 2 平，
  最大 ampicillin +0.3494）；leading 三格 canonical **0.439** vs proxy **0.454**，
  均低于 embed0 线 0.638 → **C4.3 不可约结论在正式通道下复验通过、方向不变**。
- 3 个 `translate_failed` 位点的切分归属（实测）：family / family_era_matched = **excluded**；
  random / time / genome_ani99_grouped / dedup95_balanced = **train**；
  `573.1722` 在 **genome_clonal = test**。→ 正式通道目前只在 family_era_matched 可跑，
  其余切分会因 `pooled_features` 缺 sid 而 ValueError（fail-closed，不顶替）。
- 报告：`gene_sequences.md`。文档注记：`results/irreducibility/irreducibility.md` §5 第 4 条与
  §0 第 14 行的 `gene_sequences.fa` **状态**由 blocked 改为已建成并复验（**未改任何数字**）。
- 未做：AMRProt 100% identity 交叉验证（参考库未定位）；`experiments/irreducibility_eval.py`
  整套未重跑（其 `anchors["gene_sequences_fa"]` 仍硬编码 blocked）。
