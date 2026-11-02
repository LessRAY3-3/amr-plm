# 阶段 8 SAE 可解释性设计方案（v1，2026-10-19）

> 状态：**已施工**（结果见 `experiments/LOG.md` 2026-10-20 阶段 8 条目：
> 四档 gate 全未过、阴性如实报。**2026-10-27 收口**：显著 latent 计数已切换
> 为 pooled family×latent BH 全局 FDR 口径并再生——全局显著 latent 唯一计数
> dict4096=993 / dict32768=3099 / dict1024_l1x5=230 / dict1024_l1x15=218
> （runbook §6、LOG 2026-10-27）；旧跨家族 min-q 口径仅留历史。**四档原
> gate 全未过的科学结论不变**——显著关联数量≠gate 通过、≠临床解释）。
> 本文保留为设计记录，"待施工"字样不再适用。产出红线仍有效：解释性结论必须
> 经用户过目才进报告。

## 1. 科学问题

给研究 B 的全部判定补一层"为什么"：

- **Q1**：ESMC 嵌入空间里是否存在可解释的稀疏特征（SAE latent），其激活与
  耐药功能（DMS 效应）、结构区域（Ω-loop）、或表型相关？
- **Q2**：若有——它们能否解释两个已落判的现象：微调 0/39（G4 终判五档；本方案
  写作时点为 0/29）——监督信号破坏了哪些特征？——与零样本 6B 的排序能力
  （排序信号来自哪些特征？）。
- 次要：latent 激活能否区分 KPC 案例等位组合（KPC-31 vs KPC-3）——
  与 ProSST 面板对表（tied 口径 −0.374/−0.914；勘误 `prosst_untied_head_2026-11-02`：
  旧 +0.205/−0.069 系随机 LM head、废止。两者仍同向 KPC-31 > KPC-3，但差值
  由 0.27 缩到 0.54 且均在 WT 之下，"面板高档"的参照意义下降）。

## 2. 数据与输入

- **SAE 训练集**：bla 等位序列库（354 等位，allele_seqs.fa）+ 变异长表展开的
  唯一序列（amrfinder_variants 102k 行 → 去重估计 5~8 万条）。全部为
  **天然/临床序列**，不含 DMS 人造突变——避免 SAE 记 DMS 答案。
- **嵌入**：ESMC-600M 等位级、指定中间层（建议第 18/36 层，mean-pool，
  d=1280）。**资产待盘点**：`results/embeddings/` 在 m4 不存在，需确认
  m3/win4070 上的既有嵌入是等位级还是基因组级；若只有基因组级 pooled，
  需补一次等位级提取（复用 17b/18 嵌入链，m3 MPS，~1h）。
- **分析标注**（不参与训练）：TEM-1 DMS 四 assay 效应分、KPC-2 全扫 37
  beneficial、Ω-loop 残基区间（sequential 163–182）、KPC 面板等位标签。

## 3. 模型与训练（保守配方，先小后大）

- 结构：经典 SAE——encoder 线性 d→dict，ReLU，L1 稀疏惩罚；untied decoder。
- **Starter**：d=1280 → dict=32,768（16x 超完备），L1 α=0.02，batch=1024，
  Adam lr=3e-4，50 epoch。**算力归 win4070 CUDA**（2026-10-19 用户裁决：m3
  GPU 由 tier4 独占，A/B/C 全部归 4070）；4070 上预计分钟级，无需 nice 让路。
- 跑通后再视增益上 dict=65,536 档；两档都留 provenance。
- 重建质量门槛：cosine sim 与 L0（平均激活数）入 LOG，达不到
  （cos<0.95 或 L0>200）如实报阴性，不硬调。

## 4. 分析计划（BH-FDR 全程）

对每个 latent（3.2 万）：
1. **功能关联**：latent 激活 vs TEM-1 DMS 效应分 Spearman（四 assay 合并 +
   分列）；KPC-2 全扫 37 beneficial 的秩检验。
2. **结构关联**：max-activating 序列的 Ω-loop 覆盖率 vs 基线（超几何检验）。
3. **案例对表**：KPC-31 vs KPC-3 vs WT 的 latent 激活差异 top-N。
4. 多重检验：BH-FDR，q<0.05 为显著；latent 数多，效应量（ρ/Δ）与 CI 必报。

## 5. 交付物

- `results/sae/`：latent×annotation 关联表（csv+sha256）、top-latent 的
  max-activating 序列集、模型权重（gitignored，provenance json）。
- LOG.md 条目（机器署名 m3max CPU）。
- 报告素材：机制解释节草稿（等用户过目结论后进 `docs/report_draft.md`）。

## 6. 风险与边界

- 嵌入若只有基因组级 → 补提取一步（win4070 跑 extract），方案不变。
- SAE 解释性是**假设生成**不是机制证明——报告措辞用"consistent with"。
- tier4 队列在 m3 独占 GPU 期间，SAE/零样本扩面/ESM3 一律在 win4070 执行。
