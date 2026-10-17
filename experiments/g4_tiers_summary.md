# G4 微调经济学五档总表（工作稿 2026-10-17）

口径：presence 基线在 ft 测试人群重拟合，grouped paired bootstrap B=10,000，ΔCI_lo>0 为严格翻盘。每格取 presence 三模型中最优行。

状态：tier2/5 完成（3-seed）；tier3 的 Kp ertapenem 为 1-seed 临时值（s43 被用户暂停打断，晚间 resume 后刷新）；tier1/tier4 在 m3 队列中。

| tier | 格 | ft AUROC | presence | Δ | CI_lo | CI_hi | 判定 |
|---|---|---|---|---|---|---|---|
| tier2_lora600m (ft01) | Escherichia aztreonam | 0.9478 | 0.9741 | -0.0264 | -0.0641 | +0.0092 | 无显著差异/负 |
| tier2_lora600m (ft01) | Escherichia ceftazidime | 0.9625 | 0.9737 | -0.0112 | -0.0240 | +0.0018 | 无显著差异/负 |
| tier2_lora600m (ft01) | Klebsiella ertapenem | 0.9688 | 0.9891 | -0.0202 | -0.0349 | -0.0080 | 显著劣于基线 |
| tier2_lora600m (ft01) | Klebsiella meropenem | 0.9559 | 0.9839 | -0.0280 | -0.0423 | -0.0144 | 显著劣于基线 |
| tier2_lora600m (ft01) | Klebsiella piperacillin/tazobactam | 0.8608 | 0.9523 | -0.0915 | -0.1214 | -0.0630 | 显著劣于基线 |
| tier2_lora600m (ft01) | **小计** | | | | | | **0/5 翻盘** |
| tier3_fullft300m (ft02) | Escherichia aztreonam | 0.9404 | 0.9741 | -0.0337 | -0.0638 | -0.0094 | 显著劣于基线 |
| tier3_fullft300m (ft02) | Escherichia ceftazidime | 0.9461 | 0.9737 | -0.0276 | -0.0460 | -0.0113 | 显著劣于基线 |
| tier3_fullft300m (ft02) | Klebsiella ertapenem | 0.9529 | 0.9891 | -0.0362 | -0.0567 | -0.0186 | 显著劣于基线 |
| tier3_fullft300m (ft02) | Klebsiella meropenem | 0.9639 | 0.9839 | -0.0200 | -0.0329 | -0.0080 | 显著劣于基线 |
| tier3_fullft300m (ft02) | Klebsiella piperacillin/tazobactam | 0.8810 | 0.9523 | -0.0713 | -0.0985 | -0.0455 | 显著劣于基线 |
| tier3_fullft300m (ft02) | **小计** | | | | | | **0/5 翻盘** |
| tier5_multitask (ft03) | Escherichia ampicillin | 0.7564 | 0.7559 | +0.0005 | -0.1915 | +0.1553 | 无显著差异/负 |
| tier5_multitask (ft03) | Escherichia aztreonam | 0.9336 | 0.9741 | -0.0405 | -0.0747 | -0.0118 | 显著劣于基线 |
| tier5_multitask (ft03) | Escherichia cefotaxime | 0.9673 | 0.9865 | -0.0191 | -0.0321 | -0.0070 | 显著劣于基线 |
| tier5_multitask (ft03) | Escherichia ceftazidime | 0.9501 | 0.9737 | -0.0237 | -0.0403 | -0.0082 | 显著劣于基线 |
| tier5_multitask (ft03) | Escherichia ceftazidime/avibactam | 1.0000 | 0.8333 | +0.1667 | +0.0000 | +0.3529 | 无显著差异/负 |
| tier5_multitask (ft03) | Escherichia ceftriaxone | 0.9542 | 0.9719 | -0.0177 | -0.0462 | +0.0051 | 无显著差异/负 |
| tier5_multitask (ft03) | Escherichia ertapenem | 0.8494 | 0.9691 | -0.1198 | -0.1826 | -0.0657 | 显著劣于基线 |
| tier5_multitask (ft03) | Escherichia imipenem | 0.9932 | 0.9986 | -0.0055 | -0.0198 | +0.0000 | 无显著差异/负 |
| tier5_multitask (ft03) | Escherichia meropenem | 0.8927 | 0.9313 | -0.0387 | -0.1192 | +0.0193 | 无显著差异/负 |
| tier5_multitask (ft03) | Escherichia piperacillin/tazobactam | 0.7942 | 0.9025 | -0.1083 | -0.1612 | -0.0530 | 显著劣于基线 |
| tier5_multitask (ft03) | Klebsiella aztreonam | 0.8609 | 0.9272 | -0.0664 | -0.1199 | -0.0174 | 显著劣于基线 |
| tier5_multitask (ft03) | Klebsiella cefotaxime | 0.9916 | 0.9896 | +0.0020 | -0.0049 | +0.0088 | 无显著差异/负 |
| tier5_multitask (ft03) | Klebsiella ceftazidime | 0.9771 | 0.9891 | -0.0120 | -0.0203 | -0.0046 | 显著劣于基线 |
| tier5_multitask (ft03) | Klebsiella ceftazidime/avibactam | 0.9122 | 0.9776 | -0.0654 | -0.1425 | -0.0051 | 显著劣于基线 |
| tier5_multitask (ft03) | Klebsiella ceftriaxone | 0.9858 | 0.9953 | -0.0095 | -0.0181 | -0.0023 | 显著劣于基线 |
| tier5_multitask (ft03) | Klebsiella ertapenem | 0.9497 | 0.9891 | -0.0394 | -0.0582 | -0.0229 | 显著劣于基线 |
| tier5_multitask (ft03) | Klebsiella imipenem | 0.9486 | 0.9844 | -0.0358 | -0.0540 | -0.0196 | 显著劣于基线 |
| tier5_multitask (ft03) | Klebsiella meropenem | 0.9643 | 0.9839 | -0.0196 | -0.0321 | -0.0078 | 显著劣于基线 |
| tier5_multitask (ft03) | Klebsiella piperacillin/tazobactam | 0.8665 | 0.9523 | -0.0858 | -0.1144 | -0.0591 | 显著劣于基线 |
| tier5_multitask (ft03) | **小计** | | | | | | **0/19 翻盘** |
