# 2026-11-08 审核修复与补充实验结果

本轮完成部署输入边界修复、文档勘误、历史模型定向重放，以及三项事后补充分析。基线 commit `550b691`，本轮尚未提交。所有计算在 m4air 完成，未使用 4070；M3 仅完成只读检查和建立空的独立目录，私有数据包传输被自动审批拒绝，未传输、未在远端跑实验。

结论：已有条件性增益应保留；“普遍不可约”“已独立验证”“可以安全部署”等强解释不成立。新增分析使边界更清楚，而非把所有结果变成阳性。执行前固定的[协议](audit_followup_2026-11-08.md)保持原样，原分割、门判、训练权重和结果表未覆盖。

## 1. 按严重程度的修复与影响

| 级别 | 问题及影响 | 本轮处理 | 尚存边界 |
|---|---|---|---|
| P1 | overlay 只查维度，可能混入不同模型/层/池化，并覆盖旧 genome 向量；影响新输入预测可信度 | 要求与 bundle 固定缓存一致的 model/revision/layer/residue_pooling/genome_pooling/normalization 契约，拒绝 NaN/Inf 和不同向量覆盖 | 旧缓存缺真实来源契约时不能接 overlay；须用来源可追溯的提取流程重建缓存及 bundle，不能补造元数据 |
| P1 | 缺嵌入仍可给出正常档位的零填充分数；影响拒判逻辑 | 选中 embedding 臂且缺嵌入时 STRUCTURAL_GAP、risk_score=NaN；原值仅留 diagnostic_risk_score，prediction_usable=False | 有效 presence 路由不受影响；旧 DEFAULT_NO_OOF 保留诊断分，但不可作可信预测 |
| P1 | 全部调用被过滤或完全无调用的 genome 可能无输出；影响覆盖率及失败率统计 | 保留无 eligible feature 的输入并拒判；支持 --genome-manifest 登记无调用样本；核对完整输出键，未知物种明确拒判 | 完全无调用且不在 manifest 的 genome 无法从调用表凭空发现；需要上游提供完整名单 |
| P1 | A3→A4→A4.1 使用已揭盲测试反馈；7/10 不能当独立验证 | README、方法、双语报告及使用说明标探索性开发结果 | 无独立确认数据；增加同数据实验不能修复独立性，未来须冻结规则后取得新数据 |
| P1 | 有限模型扫描被解释为信息论不可约，V=1 与 AUROC=0.5 被写成双向等价 | 改单向蕴含并限定确定性 embedding-only、双类测试集；有限实验只支持已测范围 | 新实验进一步表明至少 flagship pip-tazo 不存在该 presence 表示上的测试标签冲突瓶颈 |
| P2 | ANI99 grouped 被误当同源隔离；G3b 被误读为已确认阴性/临床预测 | 改为相关性敏感性分析；G3b 明确 positive-vs-unlabelled-background | 不消除残余同源共享；不升级 G3b 原门判 |
| P2 | 标签冲突、random 单位、A4.1 路由、H3 状态与代码/LOG 不一致 | 改为冲突 drop、按 genome 切分、实际 novelty/zs-veto 路由；H3 新旧口径分开 | H3 新 canonical 的 0.05×SE 容差是事后工程验收判据，不是正式统计等效证明 |

## 2. 工程验证

- `.venv-ci`：739 passed / 8 skipped / 1 deselected；`.venv`：744 passed / 3 skipped / 1 deselected；均为 `pytest -q -m 'not slow'`。重依赖/ProSST 跳过项不能算已覆盖。本次未修改 ProSST、未启动额外权重测试。
- `ruff check scripts experiments tests` 通过。新边界测试走实际 predict 路径，包含缺嵌入、全过滤、未知物种、manifest-only、物种冲突、有效 presence、严格拒判及 overlay 契约冲突。
- 两套已训练 bundle：旧 early_warning/lbfgs 与 win4070_stat/liblinear_dual；每套 392 个 genome、12,936 条 summary、21,168 条 seed trace。前后键、路由、阈值、档位一致；最大分数差均为 `2.220446049250313e-16`，低于预定 `1e-12`；36 个可评估 AUROC 比较全部差 0。
- 每套 5,880 条可信输出，其他历史结构缺口继续拒判。上述 36 个 AUROC 是有限分数诊断口径，含历史 DEFAULT_NO_OOF；不是新增 36 个可信部署任务。
- 14 个原有未提交 manifest 文件的摘要与开工快照完全相同，未重签模型、未覆盖原实验产物。

证据：`results/audit_followup_20261108/replay_final/{report.json,auroc_comparison.csv}`、`validation/`。这里验证的是两套固定 bundle 的读方修复，不代表所有历史研究结论获得重新验证。

## 3. 补充分析范围及口径

ESMC-600M 原缓存、原 train-only presence 词表；logreg/lbfgs、seeds 42/43/44；配对分组 bootstrap B=10,000。所有冻结 split 校验通过，22,601 个 genome 缓存由 allele 缓存重池化后逐元素完全相同。三 seed 的 AUROC 标准差近 0（最大约 1.36e-16）：这是该求解流程确定性的表现，不能解释为数据不确定性为 0。

| split | 检查格数 | 可评估 | 单类测试 | 训练不可评估 |
|---|---:|---:|---:|---:|
| random | 22 | 22 | 0 | 0 |
| genome_clonal | 22 | 22 | 0 | 0 |
| family | 22 | 8 | 9 | 5 |
| time | 22 | 13 | 8 | 1 |
| family_era_matched | 22 | 7 | 8 | 7 |
| 总计 | 110 | 72 | 25 | 13 |

这是全部有双类训练/测试的 logreg 诊断格，包含少数类只有 1–2 例的任务，不能替换原 G1 17 格、A4.1 10 个 rescue 格或 G4 39 格的分母。区间未作多重比较校正。

与历史 win4070 A4.1 表的单臂读数对账：72 格 presence AUROC 完全一致；family、年代匹配及 time 的 embedding AUROC 完全一致。random/clone 的 20 格 embedding 存在数值差，最大 0.0011068；72 格的 ΔCI 正/负/跨零类别无变化。本轮保留本机拟合值，未调参追平，也未覆盖 canonical；仅凭本次对账不能唯一确定差异原因。

## 4. A：固定表示边界

按真正输入分类器的完全相同 presence 稀疏行分组，经验 oracle 使用各组测试标签比例；其最大性证明与小样本穷举自检在协议和脚本中。这是使用测试标签的经验上限，不可部署、不代表总体泛化上限，也与旧“有限模型扫描 oracle”不是同一个量。

- family 的经验上限范围为 **0.7391–1.0000**，年代匹配为 **0.6936–1.0000**。family 的 8 格中 5 格有同输入异标签，embedding 组内 concordance 仅 2 格 >0.5；存在额外区分能力并不意味着每个任务都能利用。
- flagship *E. coli / piperacillin-tazobactam*：family 有 50 种 presence 输入，**0 个混合 R/S 组，经验上限=1**；年代匹配 41 种输入，同样上限=1。观察到的 presence AUROC 0.145/0.0867 不能直接归因于该表示在这些测试样本上必然混淆正负例。学习、训练覆盖和分布变化是需要区分的解释；本实验没有确认其中某一种。
- *E. coli / ertapenem*：family 上限 0.9075、组内 concordance 0.6667；年代匹配上限 0.8082、组内 concordance 0.5089。这支持逐格讨论表示边界，不支持普遍“不可约定律”。

既有 C4 工件也需要分层引用：protocol 模型类 leading 宏平均为 0.6087 < embed0 0.6378，但更宽的六模型 test-selected full 扫描为 canonical 0.7393 > 0.6378（旧 m4 0.726 已退休）。这不是部署验证，却足以说明不能把 protocol 子集的失败推广到所有已测模型。双语报告已改用 canonical 数字，并把“逐格 CI 全含0”限定为所述 leading 三格，不能扩展至全七格。

## 5. B：向量映射负对照

全部 15 个可评估 family/年代匹配格，各跑两类映射 ×20 次 ×3 seed，共 **600 个映射任务、1,800 次轻量拟合**。置换保持家族内向量集合；随机身份向量匹配维度和每条原向量范数；按原 unique-allele mean pooling 重建。下面的 ± 是跨 20 次映射的样本标准差，不是 20 个独立队列的标准误。

| 任务（均 E. coli） | 原嵌入 AUC | 家族内置换 AUC 均值±std | 原嵌入点估计胜出 | 随机身份 AUC 均值±std | 原嵌入点估计胜出 |
|---|---:|---:|---:|---:|---:|
| family / pip-tazo | 0.9592 | 0.5823±0.2596 | 18/20 | 0.4863±0.2797 | 20/20 |
| era-matched / pip-tazo | 0.6308 | 0.5601±0.2378 | 11/20 | 0.4506±0.2956 | 13/20 |
| family / ertapenem | 0.7534 | 0.3661±0.2014 | 20/20 | 0.5075±0.1811 | 18/20 |
| era-matched / ertapenem | 0.7534 | 0.3661±0.2014 | 20/20 | 0.5075±0.1811 | 18/20 |

family pip-tazo 提供原始向量对应关系有价值的探索性线索；年代匹配后优势明显减弱。其他任务保留阴性：例如 family ampicillin 原嵌入未严格胜过任一类型的任何一次映射；family ceftazidime 只胜过 4/20 置换及 7/20 随机映射。不能据此宣称普遍“pLM 学到了耐药机制”，也不能把映射胜出比例当随机化检验 p 值。全部逐映射 ΔCI、种子预测和失败格均保留。

## 6. C：删除影响与样本支撑

不重训，只对固定预测逐 genome/逐 MLST clone 删除后重算 ΔAUROC；未知 clone 按单 genome 处理。72 格中 **10 格**至少一次逐 genome 删除翻号，**14 格**至少一次逐 clone 删除翻号。近零效应尤其敏感；例如 time Kp/pip-tazo 原 Δ=0.000336，有 38 次 genome 删除、20 次 clone 删除翻号。

| 任务（均 E. coli） | presence AUC mean±std | embedding AUC mean±std | Δ及95% CI | test R/S | 逐 genome 删除后Δ范围 |
|---|---|---|---|---|---|
| family / pip-tazo | 0.1450±0.0000 | 0.9592±0.0000 | +0.8142 [0.6362,0.9733] | 2/300 | [0.6717,0.9567] |
| era-matched / pip-tazo | 0.0867±0.0000 | 0.6308±0.0000 | +0.5442 [0.1694,0.9033] | 2/300 | [0.2117,0.8767] |
| family / ertapenem | 0.2705±0.0000 | 0.7534±0.0000 | +0.4829 [0.3649,0.5972] | 2/73 | [0.4757,0.5000] |
| era-matched / ertapenem | 0.3562±0.0000 | 0.7534±0.0000 | +0.3973 [0.1986,0.5703] | 2/73 | [0.3014,0.4932] |

pip-tazo 在所有本轮可评估的 genome/clone 删除中保持正号，但只有 2 个 R，效应大小依赖它们；B=10,000 只有 8,677 次含双类的有效 bootstrap。ertapenem 训练仅 1 个 R，且删去承载两个 test R 的那个 clone 后变为单类不可评估；“没有可评估删除翻号”不等于“所有克隆删除都稳健”。72 格中 8 格存在逐 genome 删除后单类的问题，已单列，不记成通过。

## 7. 对现有结论的处置与下一步

1. **保留数值证据**：family pip-tazo 的 +0.8142 能重现；G4 的两格 family 正向结果、G3b 的原失败判定、A4.1 的开发后 7/10 均不因本轮而改判。
2. **修改解释**：不能把有限模型未追平解释为普遍表示信息缺失；不能把原嵌入在少数任务胜过随机对照解释为生物机制因果证明；不能把“零显著回退”解释为非劣效。
3. **论文现在可做**：采用本报告的限定性叙述，引用每格 R/S、有效 bootstrap 数、删除不可评估记录和完整负对照表；引用源见[主张—工件索引](claim_artifact_index_2026-11-08.md)。旧 LOG 保留历史原文，新勘误优先。
4. **真正改变证据等级的后续工作**：冻结模型、阈值、拒判和评价规则后，获得此前未用于开发的新基因组/新时间队列，尤其补充关键药物的少数类与独立克隆。样本量须根据目标效应和置信区间精度另行设计。本轮不以追加同数据模型扫描代替它。

## 8. 工件与复现

新增输出根：`results/audit_followup_20261108/`。`analysis_m4/` 为 random/clone/time，`analysis_m4_family/` 为 family/era；各自 `run_contract.json` 固定输入/代码/协议摘要和软件版本，`cells.csv` 含全部格，`cells/<hash>/` 含逐 seed 预测、表示分组、删除明细和对照；`manifest.json` 校验全部成员（分别 297、724 件）。`timing_pilot/` 和早期 `replay/` 不作正式结果来源。

```bash
env VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  .venv-ci/bin/python experiments/representation_followup.py \
  --splits random,genome_clonal,time --out results/<new-analysis-dir>
env VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  .venv-ci/bin/python experiments/representation_followup.py \
  --splits family,family_era_matched --out results/<new-family-dir>
.venv/bin/python experiments/router_boundary_replay.py \
  --before results/audit_followup_20261108/baseline/router_before.py \
  --out results/<new-replay-dir>
```

旧读取方可由基线 commit 提取 `scripts/36_rescue_router_predict.py` 恢复；运行还需本机历史模型及 gitignored 缓存，单纯 clone 仓库不包含这些大文件。所有输入契约或重池化校验失败立即停止。未 git commit/push。
