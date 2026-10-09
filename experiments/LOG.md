# 实验日志（Experiment Log）

## 约定

- **Newest first**：新条目永远加在文件最上面。
- 每条必含字段：
  - **日期**：YYYY-MM-DD
  - **问题**：这一步在回答哪个 RQ / 决策门（G0'–G5）
  - **方法**：数据、切分、模型、seed、关键配置
  - **headline 数字**：3-seed mean ± std（没有就写 N/A）+ paired bootstrap
    （B=10,000）95% CI；Δ 效应量按 QSAR 惯例报告
  - **commit**：对应 git 短 hash
  - **产出机器**：m4air / m3max / win4070 署名（跨机并行分别注明）
- 决策门结论必落本文件；frozen splits 复现校验失败即 abort，也记录在案。
- 阴性结果照常入日志（人设就是诚实基准）。

---

## 2026-10-09 · 项目立项 + 阶段 0 互联验收通过 + 阶段 1 仓库骨架建立

- **问题**：开工前置（阶段 0 验收判据）与仓库骨架（阶段 1 里程碑：
  骨架 + 文档三件 + CI 第 1 天生效）
- **方法**：三机互联验收全绿——SSH 免密（`ssh m3max hostname`、
  `ssh rtx4070 nvidia-smi`）、rsync 1GB 校验和一致、三机 git clone 成功；
  win4070 确认为 **Ubuntu 24.04.5 + RTX 4070 8G**；按 QSAR 仓库约定建立
  amr-plm 骨架（目录结构、pyproject ruff line-length 100 + pytest slow
  marker、environment.yml/requirements.txt 初版、CI 第 1 天生效、
  docs/proposal.md + literature_audit.md + methodology.md 骨架、数据卡骨架、
  本 LOG）
- **headline 数字**：N/A（骨架阶段，无模型评测）
- **commit**：仓库初始提交（"Repo skeleton: QSAR-style conventions,
  v3 proposal, literature audit"）
- **产出机器**：m4air（编排/文档）；win4070、m3max（验收参与）
