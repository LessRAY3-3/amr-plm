# 2026-11-08 审核后修复与补充分析协议

状态：执行前固定，数据此前已揭盲；这是事后探索性分析的执行协议，不是原研究预注册或独立确认。基线 commit `550b691`。不修改 frozen splits、原门判、已有结果文件；新增输出放 `results/audit_followup_20261108/`。旧未提交 manifest 改动单独摘要登记。

## 修复与重放

修复 overlay 来源与冲突校验、缺嵌入拒判、输入 genome 对账；不改 A4.1 阈值/训练/DEFAULT_NO_OOF 路由。旧缓存允许原固定缓存预测；缺少来源 schema 时禁止 overlay，不猜测旧模型 revision/layer。新缓存的 `embedding_contract` 是 NPZ 中的 JSON scalar，schema_version=1，必须明确 model/revision/layer/residue_pooling/genome_pooling/normalization。缓存内容本身须绑定 bundle 摘要；schema 是来源声明，不等于第三方真实性认证。

新增 overlay 必须与 bundle 固定缓存的 schema 完全相同，同 ID 仅接受完全相同向量，拒绝 NaN/Inf。历史缓存没有完整来源时，必须由来源可追溯的提取流程生成新缓存/新 bundle 才能接入新 overlay；不补造历史元数据。

预测可带 `--genome-manifest`（genome_id,species）表示无调用基因组；未知物种明确拒判。`prediction_usable` 是下游可信使用闸；缺嵌入但被路由到 embedding 的 risk_score=NaN、STRUCTURAL_GAP，diagnostic_risk_score 仅供诊断。历史 DEFAULT_NO_OOF 保留原分数和路由，但 prediction_usable=False。

定向重放比较旧/新读取方在同一历史 bundle、同一输入上的逐样本分数与逐 seed 路由。路由和样本键必须完全一致；有效原分数最大绝对误差 ≤1e-12（容纳 RF 并行累加误差，运行前固定），同时报告 AUROC，不能只比较 AUROC。新增拒判单独登记。不重新签署历史 bundle。

## 三项补充分析（冻结范围）

- 模型：logreg，solver=lbfgs；三训练种子 42/43/44。主读数同时报告 seed AUROC mean±sample std 与 mean-score AUROC，二者不混用。
- 数据：audit_v3 labels/inventory、原 ESMC600M allele/genome 缓存。每次 verify frozen splits；重池化必须逐元素复现原 genome features，否则 abort。
- 表示边界与删除影响：random/genome_clonal/family/time 四个原始切分全部 species×drug 格，不筛选已胜出格；单类/空训练测试明确列出状态。
- 负对照：family 与 family_era_matched 的全部可评价格。仅该窄 scope，非四折主实验；明确为探索性机制诊断。baseline 与 controls 使用相同训练/测试样本、相同 estimator，无调参。
- 负对照映射：20 次，种子 2026110800..2026110819；家族内等位—向量置换，保留家族向量集合；随机身份编码用与原维度相同的固定等位随机向量，每条范数匹配原等位向量。全局映射一致、按原去重 allele mean-pooling 重建；不读取表型制定映射。
- baseline 的 Δ(embedding−presence)：paired grouped bootstrap B=10000、seed=42、单位为对应 split contract group_ids，记录有效重复数。
- controls：每映射报告三 seed AUROC 和 Δ(original−control) 配对 bootstrap；跨映射报告分布，不把20次映射当作20个独立数据集，不使用该分布声称正式随机化检验显著性。无跨格“显著格数量”的确认性门判；每格区间均为未经多重比较校正的描述性区间。

### A. 固定表示边界

presence 表示以 train-only DictVectorizer 真正输入为准（含 OOV 丢列），按完全相同稀疏行分组。统计混合 R/S 组、样本和异类样本对数量；计算 embedding 在组内的异类样本对加权 concordance（只比较同组内正负例）。不以总体 AUC 替代条件区分。

用每组测试标签比例产生 optimistic empirical oracle：这是任意仅依赖该固定表示的确定性打分函数在这份测试集上的最大经验 AUROC，使用测试标签，不能部署、不能当总体/泛化上限。原理：同输入必同分；两组排序中，A在B上方较有利当且仅当 p_A*n_B ≥ p_B*n_A，按p/(p+n)排序实现全局最优。若组几乎全为单例，上限可能为1且不具解释力。新增标签后若重建词表，表示已变，旧上限不适用。

### B. 嵌入负对照

原始/家族内置换/随机等位身份编码均重新拟合下游模型；保留映射 seed 和数据摘要。结果仅说明特征—任务对应关系，不能证明生物因果机制或独立泛化。已有 pooled-kmer/channel 结果作背景，当前不重复整个消融网格。

### C. 固定预测删除影响

在原始冻结预测上逐 genome 和逐 MLST clone-group 删除，计算 ΔAUROC 变化；未知 clone 必须逐 genome 单例，不把所有 UNMAPPED 合成一个组。报告可评估/单类不可评估次数、符号翻转数、最差/最好Δ及最大影响。仅测试样本敏感性，不是重训练影响或独立验证。原表不替换；不删除不利样本后重新定义 headline。

## 接受与停止规则

工程验收与科学结果分开。输入/冻结契约或重池化不一致即 abort；不得为对齐历史数字调新参数。所有阴性结果保留；不因对照获胜而追加挑选模型、seed、格或阈值。结果解释前写全主要表和失败状态。无新未揭盲队列，A4.1 始终标探索性开发结果，7/10 不是独立确认，零显著回退不是非劣效证明。
