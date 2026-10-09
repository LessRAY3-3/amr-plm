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

### G0' 实测（2026-10-10）：biohub 三仓均为公开 MIT 权重

对 `biohub/ESMC-300M`、`biohub/ESMC-600M`、`biohub/ESMFold2` 做 hf-mirror 匿名
`model_info` + 仓库文件清单核验（无 token、`gated=False`、`private=False`）：

- **三仓仓库内均无独立 LICENSE/COPYING 文件**；许可依据为模型卡 YAML + 官方声明：
  - 模型卡 `license`：ESMFold2 = `mit`；ESMC-300M/600M = `mit` + `other`
    （`license_link` 指向 `THIRD_PARTY_NOTICE.md`，内容是第三方依赖库许可清单，
    非权重本体条款）。
  - 官方 `github.com/Biohub/esm` README「Licenses」节原文：
    *"These models are available under the MIT license."*
- **G0' 结论：三仓权重许可 = MIT**，可用于本项目训练/微调/发布衍生权重；
  模型卡另附 Biohub Acceptable Use Policy（使用约束，非许可条款）。
- 逐仓许可快照（卡片元数据 + 文件清单 + MIT 全文 + THIRD_PARTY_NOTICE +
  本机 `~/esm/LICENSE.md` 的 md5）存 `licenses/biohub-*.LICENSE`，随仓版本化。
- 前述"ESMC 新权重需 HF gated 接受"的前提**已过时**（实测匿名可下）；
  `esm3-sm-open-v1` 非商用与 2024-12 日期戳老权重的回退线不涉及本次三仓，
  若后续引入再单独复核。
