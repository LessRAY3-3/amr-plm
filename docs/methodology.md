# Methodology

> 骨架（阶段 1）：各节先写"将记录什么"，正文随阶段推进填充。
> 深细节入口，README 指向本文件。

## Data

记录全部数据源的获取方式、下载日期、版本与 sha256（CARD/RGI、NCBI
AMRFinderPlus/NDARO、ResFinder/PointFinder、BV-BRC、BLDB、ProteinGym、
DMS 扩面与临床变异面板），以及基因组级 AST → 变异级标签的升格管线、
折点版本与冲突处理规则。数据卡以 `data/README.md` 为索引，原始文件不入库。

## Splits

记录四套冻结切分的定义与生成脚本：random 80/20、MMseqs2 40% 簇切分、
家族外推（TEM+SHV → CTX-M）、时间切分（≤2023 → 2024–2026）；切分索引
版本化并带复现校验（不一致即 abort）。执行红线（Ω-loop/D179Y 等变异剔除
出训练）也在此声明。

## Models

记录基线与主模型阵容的关键配置：3-mer+LR/RF 与规则工具（RGI、
AMRFinderPlus）、冻结嵌入（ESMC-600M / ESM-2 650M + XGB/MLP）、零样本
多打分器面板、五档微调、多任务序数头、SAE 可解释性与结构模块；含模型
权重来源、许可与超参搜索空间。

## Statistics

记录统计规矩：3-seed mean ± std、Δ 效应量 + paired bootstrap（B=10,000）
95% CI、指标口径（AUROC/AUPRC/MCC/Spearman/top-k recall/risk-coverage/
ECE）、frozen splits 复现校验，以及每个决策门（G0'–G5）的结论与去向
（结论必落 `experiments/LOG.md`）。

## License notes

记录权重与数据许可：ESMC 新权重 MIT（HF gated 接受）、2024-12 老权重
非商用回退线、ESM3 `esm3-sm-open-v1` 非商用及衍生命名/标注约束、Boltz-2
MIT、CARD/BLDB/BV-BRC 等数据源的使用条款；随阶段 2/5/9 复核并更新。
