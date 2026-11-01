# 文献与可行性核查记录（Literature Audit）

汇总 `docs/proposal.md` 附录 A 的两轮联网核查结论（第一轮：事实核实与
修正；第二轮：SOTA 审计，2026-10-09 立项依据）。URL 于 2026-10-09/10
复核可访问；数字均以方案 v3 定稿口径记录，执行阶段如与官方榜单更新冲突，
以复核当日实测为准并回写本表。

| 条目 | 结论 | 来源 URL |
|---|---|---|
| ESMC 发布事实与许可 | ESM Cambrian（ESMC）由 EvolutionaryScale 于 **2024-12-04 首发**，规格仅 300M/600M/6B；团队 2025-11 并入 Biohub 后于 **2026-05-27** 发布 world-model 整合包（ESMC + ESMFold2 + ESM Atlas：68 亿蛋白 / 11 亿结构），新权重 **MIT**（HF gated，接受许可即可下）；2024-12 老权重为非商用许可（回退线）。主干选 ESMC-600M，代码按官方实现安装、smoke test 过才进下游 | [EvolutionaryScale: ESM Cambrian (2024-12-04)](https://www.evolutionaryscale.ai/blog/esm-cambrian) · [Biohub: world model of protein biology (2026-05-27)](https://biohub.org/news/world-model-of-protein-biology/) · [Biohub/esm 代码](https://github.com/Biohub/esm) · [HF: biohub/esmc-600m-2024-12](https://huggingface.co/biohub/esmc-600m-2024-12) |
| ESMC 零样本 0.405/0.406 | 官方榜单实测 **ESM-C-300M = 0.406、ESM-C-600M = 0.405**，低于 ESM2-650M 的 0.414——ESMC 零样本平庸是已证实事实。零样本**不得单点依赖 ESMC ΔLLR**，改为多打分器面板；ESMC 转任表征/微调/结构主干 | [ProteinGym 官方榜单](https://proteingym.org/benchmarks) |
| ProteinGym 对标五条线 | **0.414** = ESM2-650M 单模型（序列旧线）；**0.455** = GEMME（MSA 单模型）；**0.507** = ProSST-2048（序列+结构 token 单模型王）；**0.518** = VenusREM（检索增强，结构+MSA）；**0.551** = VenusRAR（6 模型 + LLM agent 集成框架）。报告位置时必须注明框架与检索属性；G3 主判据用 TEM-1 per-assay Spearman 对标 ESM2-650M 同题参考 | [ProteinGym 榜单](https://proteingym.org/benchmarks) · [VenusRAR, arXiv:2602.00197](https://arxiv.org/abs/2602.00197) |
| PLM-SAE 数字修正 | 初稿"114 集 +0.138"张冠李戴：**零样本版** 217 个 DMS 集中 114 个有提升但**整体仅 +0.005**；**+0.138 是监督 steering（96 集）**，且基于 ESM-3。耐药场景尚无人做 SAE 拆解——本项目 SAE 模块价值在机制解释而非刷分，期望按 +0.005 量级管理，steering 复现降为附带 | [PLM-SAE / steering 预印本, bioRxiv 2026-05-12](https://www.biorxiv.org/content/10.64898/2026.05.12.724472v1) |
| KPC D179Y 文献 | 机制与"131 个变异"均真实：Taracila 2022（NMR：D179Y 不同构象解释 CAZ/AVI 耐药与 MEM/IMI 敏感并存）；Alsenani 2022（Ω-loop destabilization 结构机制）；"131 个抑制剂耐药 KPC 变异（截至 2025-03）"出自 Karaiskos 2025 综述转引 NCBI refgene 动态目录。**精确表述：D179Y 整体催化效率下降**，初稿"增强水解"是简化。案例全程用文献精确版；D179Y 等 Ω-loop 变异剔除出训练 | [Taracila 2022, PMC9017342](https://pmc.ncbi.nlm.nih.gov/articles/PMC9017342/) · [Alsenani 2022, PMID 35341315](https://pubmed.ncbi.nlm.nih.gov/35341315/) · [Karaiskos 2025 综述, PMC12108312](https://pmc.ncbi.nlm.nih.gov/articles/PMC12108312/) · [NCBI refgene #KPC](https://www.ncbi.nlm.nih.gov/pathogens/refgene/#KPC) |
| BLDB 无导出接口 | 数据源真实性核查通过，但 **BLDB（bldb.eu）无批量导出/API**：改为脚本化抓取 TEM/SHV/CTX-M/KPC 三家族页面（HTML 解析 + 缓存）；失败降级手工整理 ~50 个关键临床变异。风险登记为高，对策入方案 §7 | [BLDB](https://bldb.eu/) |
| Boltz-2 MIT + MPS 实测 | Boltz-2 权重 **MIT**；m3max 64G（boltz-community MPS 分支）**已实测 ~294 aa 端到端跑通**（本地实测，2026-10，非文献结论）。亲和力头训于非共价结合 → 阿维巴坦（共价抑制剂）/头孢他啶（可水解底物）分布外：只报相对 Δ + ipTM（≥3 次采样取中位、固定种子），不与实验 Ki 绝对值对标 | [Boltz 仓库 (MIT)](https://github.com/jwohlwend/boltz) |
| ESM3-1.4B 许可 | ESM3 仅 **1.4B（`esm3-sm-open-v1`）开放权重**，7B/98B 仅 Forge API；open 权重为**非商用许可**：学术 + 微调 + 衍生明确允许，衍生模型"ESM" 命名 + "Built with ESM" 标注约束落 methodology。许可接受记录与 G5 把关（不适配即砍阶段 9）；2026-05 Biohub 整合后 LICENSE 以仓库原文为准，阶段 2 下载时复核 | [HF: EvolutionaryScale/esm3-sm-open-v1](https://huggingface.co/EvolutionaryScale/esm3-sm-open-v1) |
| NDARO 仅染色体突变 | AMRFinderPlus / NDARO 点突变库**仅含染色体靶点**（ftsI、ompK35/36 等，2026-08 版 1515 条），**不含 bla 酶点突变**；BigQuery/FTP 通畅。→ bla 变异级标签仍靠 BV-BRC + BLDB + 文献；NDARO 点突变用于交叉校验并支撑第二任务族（染色体突变，G1.5 门控） | [NDARO](https://www.ncbi.nlm.nih.gov/pathogens/antimicrobial-resistance/) · [AMRFinderPlus / Reference Gene Catalog](https://www.ncbi.nlm.nih.gov/pathogens/antimicrobial-resistance/AMRFinder/) |
| KPC-2 定向进化集与 CTX-M-14 DMS 出处 | **无 KPC-2 CZA 全基因 DMS**；可得 KPC-2 定向进化集：Dabos et al., *Nat Ecol Evol* 2025（doi:10.1038/s41559-025-02804-6；CAZ 选择下 40 个有益替换 / 18 条轨迹，数据在补充材料；bioRxiv 预印本 2024-09）。CTX-M-14 活性位点 DMS：Judge et al., *Commun Biol* 2023（doi:10.1038/s42003-023-04422-z，~323 突变、3 种选择压力，脚本需邮件索取作者）。**OXA-48 无 DMS，明确不覆盖** | [KPC-2 定向进化, DOI 10.1038/s41559-025-02804-6](https://doi.org/10.1038/s41559-025-02804-6) · [KPC-2 定向进化, PMID 40739338](https://pubmed.ncbi.nlm.nih.gov/40739338/) · [bioRxiv 预印本](https://www.biorxiv.org/content/10.1101/2024.09.10.610996v1) · [CTX-M DMS, PMID 36635385](https://pubmed.ncbi.nlm.nih.gov/36635385/) · [Commun Biol 全文](https://www.nature.com/articles/s42003-023-04422-z) |

## 附注

- 第一轮核查另确认：CARD、ProteinGym、BV-BRC 等数据源真实可获取
  （获取方式见 `data/README.md` 来源清单）。
- 第二轮（SOTA 审计）的模块级处置（打分器面板化、SAE 期望管理、
  Boltz-2 只取相对值、染色体任务族门控等）已全部落入
  `docs/proposal.md` §4–§7。
- 本表随执行阶段滚动更新：官方榜单数字、许可状态（G0'/G5）如有变化，
  新增一行并注明复核日期，不覆盖旧结论。
