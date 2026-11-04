# 新变异零样本预警：蛋白语言模型的可用形态与边界
## ——β-内酰胺酶耐药变异预测的诚实基准、机制解释与设计展望

**AMR-pLM 总报告（定稿前工作版 2026-10-24；G4 验收口径对齐 2026-10-31；二波/三波/H 线收口 2026-11-04）**

> 全部数字可溯源：`experiments/LOG.md`、`experiments/g4_tiers_summary.md`、
> `docs/case_report_numbers.md`、`results/`（sha256 全产物溯源）。

## 摘要

本项目以预注册决策门和四级防泄漏切分，系统检验蛋白语言模型（pLM）在
β-内酰胺酶耐药预警上的真实能力边界。核心答案分四层：

1. **监督增量不存在**。菌株级 presence 规则在 17 个主表药格 AUROC 0.96–0.98；
   冻结嵌入未超越规则（G2：0/17）；微调经济学五档全绿收官 **0/39 翻盘**
   （tier4 fullFT-600M 五格全部显著劣于基线——**能力越强、伤得越重**）。
2. **零样本功能排序是 pLM 的可辩护增量，且蛋白依赖**。ESMC-6B 在 TEM-1
   四 DMS 集反超 ESM2（ΔSpearman +0.020~+0.056，CI 全正）、KPC-2 全扫
   AUROC 0.758；跨蛋白扫描（**12 个 DMS 集**，含 6B）显示该优势**在细菌/AMR 酶上随
   规模增强、在人源蛋白上反噬**（"更大=更通用"被证伪；全库含 6B 的终版结论：**三模型全库平局**，
   子集的 6B 酶类优势是抽样显影，此前的选型指引不再成立，逐 assay 定夺）。
3. **机制解释是实产出**：案例效应为组合背景依赖（孤立 D178Y 全打分器判
   非有益；勘误 prosst_untied_head_2026-11-02：旧"KPC-31 = D178Y+H272Y 居
   ProSST 面板最高档（+0.205）"系随机 LM head 产物、废止——tied 仅 −0.374、
   42.5 分位/rank 134，组合背景结论改由 dllr/临床证据线支撑）；多任务头把
   "CAZ-AVI 耐药∧碳青霉烯敏感" trade-off 模式**系统性高估**（预测 18.16%±2.42pp
   vs 实测 0/46）；SAE 表示层阴性互证功能级信号在条件似然、不在表示层。
4. **面向临床的工作流已演示**：对规则库外的新 bla 等位，零样本分诊的
   RED 预警全部落在已知耐药决定簇（CTX-M-178/255 同一 G239S 双背景，
   家族分位 0.98；分诊主判据=dllr 家族分位，勘误后不受 ProSST tied 重算影响，
   仅表内 ProSST 分位列改用 `demo_table_tied.csv`）；ESM3 生成设计的 **S181T
   只剩双线支撑**（复算一致 1e-5、全扫 top 0.5%、文献无反证；结构线已由 m3
   tied 重算收口：ProSST **+0.764249/p97.4 → −1.168691/25.8 分位**，低于 WT
   锚 0——旧"结构线强支持"作废，tied 结构线改为**中性偏反对**，四变体中最低
   分；勘误 prosst_untied_head_2026-11-02）——G5 双轨：
   生成线**探索 GO**（正式保留的低成本探索工具），**采纳 NO-GO**（S181T 仅
   candidate, not validated，多模型打分不替代实验）。

5. **救援定律（二波/三波/H 线）：pLM 的增量在特定切分上真实存在，但条件性、
   不可约，且必须逐格验证才能部署**。**存在**：家族折 24 格中 **10 格可信翻盘**
   （pip-tazo presence 0.145 → 嵌入 0.959，Δ +0.814 [0.636, 0.973]），跨家族
   复现 **3/3**（CTX-M/SHV/TEM 共 5 格，格级不重合）。**受控**：双条件——臂须
   对靶家族基因新颖 **且** 测试等位嵌入向量数 V ≥ 2；**V = 1 ⇒ AUROC ≡ 0.500
   （69/69 零反例）**，但条件**不充分**（阈上可信翻盘 6/49 = 12.2%；非 bla 域内
   剂量-响应 ρ = 0.24 与零不可区分）。**不可约**：845 个已知标签的 head-start
   买不回领先（三格 presence 仍 0.348/0.452/0.100），协议模型类 leading oracle
   0.609 < 全嵌入 0.638。**收割**：条件路由 A4.1 为 of record，canonical
   win4070 **fail-closed 7/10**（CI 过零口径 10/10），random 17 格、time 39
   模型格 **0 回退**。**部署边界**：2009 年末视角回放**工件 vs canonical route
   AUROC 15 项 max|Δ| = 0.00e+00**、基因级新颖命中 100%，但 logreg 6 个可评格
   **4 回退/2 改进**（Δ 中位 −0.2736，旗舰 Ec/cefotaxime 0.868 → 0.217）——
   **新颖是必要条件、不是充分条件**；上生产前必须逐格做嵌入臂 vs presence
   单臂对比（B4a 型基线）。

**一句话**：监督微调此路不通（0/39 五档成本曲线）；pLM 的可用形态是
**新变异零样本功能排序 + 等位组合注释 + 结构证据辅助**；ESM3 把项目从
"解释"延伸到"设计"；外推区的救援是**可收割但条件性的增量，不是普适优势**。

## 1. 背景与定位

AMR-ML 文献的系统性问题：随机切分虚高、基因组级泄漏（实测 91.9%）、
前瞻窗为空（BV-BRC 2024+ 为零）、预测标签混入（本项目剔出 11,074 条）。
本项目以诚实基准为设计原则：frozen 四级切分（random / **genome_clonal
（MLST ST-clone split，非 40% identity 隔离）** / 家族外推 /
时间 ≤2017|2018–2023），契约校验、分组 bootstrap、阴性结果与阳性同权。
临床锚点：KPC β-内酰胺酶在 CAZ-AVI 压力下的 Ω-loop 变异
（Ambler D179Y ≡ 序列 D178Y，+1 偏移已实证锚定）。

## 2. 数据资产

- BV-BRC：22,866 株 / 388,106 行 AST；三级来源分类 → G1 终版 17 PASS +
  5 CASE_ONLY 药格；时间边界已签署。
- AMRFinderPlus：102,625 行变异长表；MLST 克隆覆盖 98.3%。
- 研究 B 金标准（独立于整株药敏）：KPC-2 定向进化 5,567 单突变（37
  beneficial）、TEM-1 四组 DMS、ProteinGym 扩面 8 集（VIM-2/AAC/APH/
  DHFR/MTH3/TPMT/CYP2C9/HRAS）、BLDB 879 酶、bla 等位 354/355 序列库。
- 结构：ESMFold2 单体 235 个 KPC 变异（plDDT 0.969）；Boltz-2 复合物 18/18。
- 红线：D179Y/Ω-loop 50 等位全程等位子集剔除出监督训练。

## 3. 方法三线

**研究 A（菌株级）**：presence 特征（DictVectorizer）+ logreg/rf/xgb；冻结
ESMC-600M 等位嵌入 + 同协议头。3-seed mean±std + grouped paired
bootstrap B=10,000。

**研究 B（变异功能级）**：零样本四打分器面板（ESM2-650M / ESMC-600M / 6B /
ProSST-2048，masked-marginal ΔLLR + 结构 token ΔLLR）；微调经济学五档
（frozen-600M+head / LoRA-600M / fullFT-300M / fullFT-600M / 多任务序数头），
allelic exclusion ON；SAE 可解释性；ESM3-open 生成设计（许可快照入档）。

**结构线**：Boltz-2 复合物（caz_avi / mero 两配体，相对 Δ + ipTM，OOD
声明）；ESMFold2 + ProSST 面板。

## 4. 结果

### 4.1 研究 A：规则基线强，嵌入无增量（G2 阴性）

presence logreg 17 格 AUROC 0.96–0.98；冻结 ESMC-600M 嵌入 ΔCI>0 格数
**0/17** → G2 未过，主线切研究 B。

**规则工具对照已跑（2026-10-31）**：预注册的 RGI + AMRFinderPlus 规则线
（2,676 基因组、B=10,000 paired vs presence logreg）——rgi 中位 AUROC
**0.500**（0 正/17 显著负）、amrfinderplus 中位 **0.804**（0 正/10 负/7
等效）：**规则工具在 G1 cells 上不敌 learned presence logreg 基线**。

**dedup95 敏感性收口（2026-10-28，最终策略）**：95% 等位簇审计显示原
random 有 31 个跨 train/test 簇（test genomes 携带共享簇 1937/2701=71.71%，
口径为携带者占比而非近重复基因组占比）。**正式 random 敏感性 =
`dedup95_balanced`**——确定性 128 起点爬山优化，train/test/excluded =
51017/12670/0 与 base 完全相同、共享簇=0；15 格可评估（B=10,000、
3-seed）：logreg **0 显著正/7 显著负/8 不确定**（mean Δ −0.118098）、
rf 3/3/9、xgb 2/5/8；presence logreg 均值 **0.751417**、embedding
**0.633319**。**结构限制**：73% 开发行集中在一个 9540 基因组巨簇内，
E. coli/Kp cefpodoxime、Kp CAZ-AVI test=0——**不能称全 17 格完整验证**。
**原 0/17 是历史原切分结果，在 balanced 下也不是完全稳健**（出现少量
pLM 正向格，如 Ec meropenem xgb +0.239 [0.227, 0.251]）——**不是"所有切分
基线更强"，也不是 pLM 全面胜出**；不改 audit_v3/原四折/原门判。
`dedup95_purged`（16 格）与 `dedup95_purged_time`（9 格）**仅作极端压力
测试**；**time balanced 不采用**（结构失衡，原 time 队列继续），原 time
绝对指标谨慎解释；后续收菜后只对代表性微调格做净化对照。

**全基因组去重最终口径（2026-10-30）**：assemblies 恢复后（fna=13,502），
**Mash 2.3**（k=21、sketch=1000、d≤0.01）得 **219 个全基因组簇**；
**95% purge 与 99% purge 诊断分别只剩 train 747/915——均为过度损失
诊断、不作主方案**。最终采用 **`genome_ani99_grouped` ANI99 grouped
bootstrap（零损失）**：base random train/test/excluded = **51017/12670/0
完全不变、未删任何样本**，`group_ids`=99% 簇根、`purpose=
clustered_bootstrap`——CI 按近重复簇相关性重采样、不把每行当独立样本。
配对（B=10,000、3-seed，66 行全部 OK、22 格）：logreg **2 显著正/6 显著负/
14 不确定**（mean Δ −0.0209216）、rf **0/1/21**（+0.0041063）、xgb
**4/1/17**（+0.0157892）。**time 折同口径（零损失，57919/2745/3023
不变）**：39 OK 格 logreg **1/5/7**（mean Δ −0.0875790）、rf **2/2/9**
（+0.0313474）、xgb **2/1/10**（+0.0645338），对原 genome_id bootstrap
**11 格显著性翻转**（簇校正加宽 CI）。**原 0/17 不是完全稳健，但 ANI99 grouped 也
不支持"pLM 全面胜出"**——不改 audit_v3/原四折/原门判。

> 随机/近重复切分上嵌入无增量，但**外推区（家族外推、跨家族、时间预警）的嵌入
> 救援真实存在**，且可受控、可收割、可回放部署——整套证据链与部署边界见 **4.7**。

### 4.2 研究 B 零样本：真实但蛋白依赖的增量

| 证据 | 数字 |
|---|---|
| TEM-1 四 assay（ΔSpearman，6B−ESM2） | +0.020/+0.020/+0.056/+0.026，CI 下界全正（G3a 8/8 过） |
| KPC-2 全扫描 AUROC（37 beneficial） | 6B **0.758** > 600M 0.734 > ProSST **0.709 [0.646, 0.770]**（tied）> ESM2 0.706（勘误 prosst_untied_head_2026-11-02：旧 ProSST 0.461 [0.369, 0.551] 系随机 LM head、废止；ProSST 从"最弱/近随机"改为**居中偏上**） |
| **跨蛋白子集（12 集，含 6B）** | AMR 酶：6B 占优（MTH3 vs ESM2 +0.234、APH +0.110）；人源：反噬（HRAS 0.500→0.364→0.276）——"更大=更通用"**不成立** |
| **全库扫描（189 集，600M vs ESM2）** | **近平局、微弱偏正**：Δ 中位 +0.006（TOST 未建立等价，90%CI [−0.001,+0.011] 略越上界）、胜率 53~58%、幅域 −0.49~+0.45；human_viral 组 CI 整体偏正——子集的"人源反噬"是大方差尾部而非全库格局 |
| **定论（终版，含 6B 全库）** | **三模型全库平局**：6B vs ESM2 中位 −0.001（胜率 49%）、6B vs 600M 中位 +0.010（人类组反噬 −0.020/胜率 32%）、600M vs ESM2 中位 +0.006——12 集子集的一切戏剧化分化（6B 酶类占优/人源回退 ESM2）**均为抽样显影，全库尺度不成立**；选型只能逐 assay，不存在任何规模的普适赢家 |
| **管线外部验证** | 与 ProteinGym v1.3 官方榜单逐集对表 189/189 命中：Spearman 0.88（ESM2）/0.81（600M），中位偏差≈0.0005，65% 集 \|Δρ\|≤0.01；全库平局结论在官方口径下成立（Δ 相关 0.84、符号一致 90.5%）；官方全库均值 ESMC 0.405 = 本管线 0.405 |

**D 线封顶（2026-11-02/04）**：嵌入通道"再加结构/机制"不再产生收益——14 个边缘格
最好成绩 **4/14**（`indep_esmc-600m`，canonical 同分母）；`joint_esmc-6b` **3/14**、
**joint ProSST-tied 3/14**（与 `indep_prosst2048` 的 3 格完全一致，**未破 4/14**）、
`indep_prosst2048` **3/14**。结构/机制三臂 `indep_ambloop` 2/14、
`indep_ctxm14dms`/`indep_ambdist` 1/14——**没有新增格**（救援格全部落在 600m 已有的
四格内），xgb 全臂 **0 救援**。结论：**结构信息已被 indep 通道吸收**，追加结构 token
不产生新格。打分器融合（`results/scorer_fusion_validated/`）同向阴性：z-mean4
0.746117（Δ −0.011644 [−0.032166, +0.007051]）、rank-mean4 0.746305、logreg-stack4
0.737540、greedy 全流程 0.739722（greedy 9/10 折内层选 6B+ProSST，外折反而降）；
in-sample 的 fixed 6B+ProSST 0.762881 仅 Δ +0.005119 [−0.031677, +0.042469]，且组合
本身由 in-sample 挑选，**不构成泛化增益证据**。**G3b 多打分器维度以 6B 单打 0.7578
为准**（WT-LR 参照点 0.737176），in-sample 0.7628 不得引用为泛化结果。

### 4.3 微调经济学：五档 0/39（G4 终判）

| 档 | 翻盘 | 备注 |
|---|---|---|
| tier1 frozen-600M+head | 0/5 | 冻结主干也无一格为正 |
| tier2 LoRA-600M | 0/5 | 3/5 显著劣于基线 |
| tier3 fullFT-300M | 0/5 | 5/5 显著劣 |
| tier4 fullFT-600M | **0/5** | **5/5 全部显著劣（Δ −0.016~−0.078，CI 全负）——能力越强、伤得越重** |
| tier5 多任务序数头 | 0/19 | 13/19 显著劣（最优基线口径；全五档 31/39 显著劣）|
| **合计** | **0/39** | paired bootstrap B=10,000，presence 基线在 ft 测试人群重拟合 |

TOST 等价检验（等价界 ΔAUROC=±0.01，95% CI 保守判定）：**39 格中 0 格取得
≥+0.01 的可信增益、17 格显著劣于零增量、1 格统计等价、21 格不确定**
（不确定格点估计全部 ≤+0.002，无一接近等价界）——"0/39 翻盘"升级为正式
的等价/劣声明，排除统计功效不足的替代表释。

**旁路线关闭（2026-11-01/04）**：三条"绕过 presence 另立主线"的旁路均已收口，
**存活者只有条件路由**。① **LoRA-6B 自适应路线**：2026-11-04 决策**终止**，产物
**1/15 留档、不作推断**，G4 门判不依赖该线。② **E 线（LoRA-MLM 自监督适配）**：
E3 用 78 条 train 侧序列做 LoRA-MLM（loss 1.20 → 0.02），family 折 **4 正/6 负、
mean Δ −0.110**，pip-tazo 0.959 → **0.366**——E3/E2 自适应路线**关闭**。③ **融合**：
朴素拼接 3/16、A2 晚融合 3/10（两条判据均不成立）、A3 hard 路由 7/10（random
有 2 个 xgb 边缘回退）；仅 **A4.1（fusion_08 + zs 否决路由）** 以 fail-closed
7/10 立为 of record（详见 4.7.6）。已知边界：A4.1 下 pip-tazo/logreg 0.724 未
回升——OOF 微弱领先 +0.0089 不触发否决、测试侧 zs 有害，属 OOF-测试偏移，
**未做事后调参**。

RQ5：多任务头预测 CAZ-AVI R ∧ meropenem S 达 **18.16%±2.42pp**（3-seed
mean±std，s42-filtered/s43/s44、ddof=1，n_carrier=334；逐 seed 0.1856/0.2036/
0.1557；s42 为 joint 口径复算、非重训），同折实测 **0/46**；全库 4,957 携带者
仅 1 株（0.020%）。两个耐药维度被虚假绑定——直接采信的临床后果是把换药窗口
误判放大数百倍。（历史双 seed 口径 17.96%±3.4pp 留档 `results/ft03/rq5_final.txt`。）

G4 as-executed 口径：五档均跑 random 切分，另 ft03 genome_clonal 救援折同判
0/19；**family 折 2026-10-27 已收菜**（见下补记）；**time 折已收齐（2026-10-31：39 格 TOST 6/1/0/21/11——0 superior/6 equiv/1 inferior；配套 dedup95_purged_time 净化敏感性已完成）**——**已验收（2026-10-31）：四切分 as-executed 收口**（random 0/39、genome_clonal 救援 0/19、family 0/8/2/6/23、time 6/1/0/21/11）；TOST 为
3-seed、等价界 ±0.01（预注册 10-seed、±0.02）。

**family 折补记（2026-10-27 收菜）**：39 格×3 模型分母齐，TOST ±0.01、
B=10,000、95%CI 保守口径——equiv 0 / inferior 8 / **superior 2** /
uncertain 6 / not_eval 23（`g4_tost_summary_family.csv` sha256
`0e5ac738…ca46de`）。两格 superior 均为 E. coli ceftazidime、logreg、
n_test=275、3-seed：tier4 fullFT-600M Δ=**+0.183739** [0.112557, 0.256915]
（AUROC_ft 0.845093 / presence 0.661354）；ft03 multitask Δ=**+0.162610**
[0.084945, 0.239771]（0.823964 / 0.661354）。两格 CI 全正，是**真实的
family 外推正向证据**（非异常、非 bug），不得淡化，也**不得外推成 family
全面翻盘**。random 原 0/39 保留；**time 折已收齐（2026-10-31：39 格 TOST 6/1/0/21/11）**——
整体 = **random 全阴、
family 两格正向、time 0 superior/6 equiv/1 inferior**，**已验收（2026-10-31）：四切分 as-executed 收口**（random 0/39、genome_clonal 救援 0/19、family 0/8/2/6/23、time 6/1/0/21/11；预注册 10-seed+TOST±0.02 vs as-executed 3-seed+TOST±0.01），**禁止把"所有切分都
基线更强"写成结论**。

### 4.4 机制解释：案例研究（KPC × CAZ-AVI）

- **epistasis 实锤**：孤立 D178Y 在所有序列打分器与 ProSST 全扫描中居
  偏低侧（6B 排名 4,840/5,567；ProSST tied 排名 1,800/5,567——旧 5,215/5,567
  系随机 LM head、废止，"垫底"叙述不成立但方向不变）；组合等位 KPC-31
  （D178Y+H272Y）在 ProSST 面板仅 −0.374/42.5 分位/rank 134（勘误
  prosst_untied_head_2026-11-02：旧"+0.205 最高档"废止），KPC-3（仅 H272Y）
  −0.914/30.0 分位——KPC-31 仍高于 KPC-3，但面板"案例级判别"叙述废止；
  组合背景依赖的结论以临床文献（KPC-31 为 CAZ-AVI 逃逸等位）与 dllr 证据线
  支撑。**预警单位是等位组合，不是单突变**——该结论不变。
- 规则工具在案例药格全胜（presence logreg 0.968 vs 微调头 0.912）。
- Boltz-2：18/18 ipTM ≥0.91；D178Y 携带等位 Δ 全负但 KPC-3 对照同量级
  ——"方向相容、特异性不足"，且亲和力头对共价抑制剂 OOD。
- 打分器路线分化：序列 masked-marginal 在 DMS 金标准上单调有序（6B > 600M >
  ESM2）；结构 token 路线（ProSST）tied 口径 AUROC 0.709、居中偏上（>ESM2
  0.706、<600M 0.734、<6B 0.758），不再是"接近随机"（勘误
  prosst_untied_head_2026-11-02；旧"却在临床等位组合面板有案例级判别"随
  KPC-31 高档叙述一并废止）——两条路线测的不是同一件事，并列表述、不强行调和。

### 4.5 面向临床：预警工作流演示与设计展望

**新等位零样本分诊演示**（`results/novel_allele_triage/`）：11 个规则库外/
训练排除的新 bla 等位，按家族基线分位分级——**RED 全部命中已知耐药决定簇**：
CTX-M-178/255（同一 G239S 在 CTX-M-15/27 双背景，pctile 0.98）、KPC-31
（锚，0.92）、KPC-33（0.89）；indel 等位带低估旗标；非前瞻验证口径照守。

**ESM3 生成设计（G5 双轨结论：GO for exploratory hypothesis generation；
NO-GO for validated/adopted design）**：96 生成 → 13 过闸；
**S181T** 经独立复核存活——600M joint 复算 12/12 一致（1e-5 级）、6B 全扫
top 0.5%（28/5567，T 为 S181 位 19 替换中最优）；**结构线已翻转**：旧证据
"ESMFold2+ProSST +0.7642（面板 p97.4，高于 KPC-31）"系随机 LM head 产物、
不可复现，m3 tied 重算（`results/prosst_design_check/scores_tied.csv`，头 sha
`42146fdf9793…` 与 m4 各 tied 产物逐字一致）给出 **S181T −1.168691**——低于
WT 锚 0、在 tied 临床面板（n=233）仅 **25.8 分位/rank 174**，且为四个折叠变体
中最低；同批 W164Y −0.379262 → **+1.481731（73.4 分位，现最高）**、D175K
+0.050263 → **−1.074951（27.5 分位）**。⇒ 旧"三线独立复核"降为**两线**
（复算线 + 全扫分位线）＋文献无反证，ProSST 结构线的正向支撑**消失**
（勘误 prosst_untied_head_2026-11-02）；这反过来**强化**采纳侧 NO-GO 的立场
——S181T 的唯一"结构有益"证据本就是伪影。文献无 S181 裸替换记载（无反证）。**探索 GO**：
生成线作为低成本探索工具正式保留，可入展望节与后续候选生成（96→13 过闸、
S181T 唯一双打分器正向支撑该用途）；**采纳 NO-GO**：**多模型打分不能替代
实验**——S181T 仅为后续实验假设，**唯一湿实验验证候选（candidate, not
validated）**，不得写成已验证设计/已采纳设计/临床可用。升级 validated 须
同载体同宿主 WT 对照、构建体测序确认、CAZ-AVI/ceftazidime/meropenem MIC
至少 3 次独立生物学重复并预注册判定阈值（均未做，不虚构实验结果）。
许可按 `licenses/ESM3-open.LICENSE` 快照表述：非商用 + 衍生 "ESM" 命名 +
"Built with ESM" 标注；企业/商用需另行签约，不作无限制商用断言。
L168M 即 KPC-12 临床等位（生成重现已知等位）但文献无 CAZ-AVI 增效记载；
其余候选一票淘汰。

### 4.6 表示层边界（SAE，阴性互证）

342 个天然等位上四档 SAE 配方均未学到可解释稀疏特征（L0 超阈 5-17 倍，
cosine>0.99）；显著 latents 一致编码家族/进化支信号；KPC 有益突变仅强
稀疏档 1 个边缘显著（q=0.018，未复现）。互证：**功能级信号在零样本条件
似然里，不在表示后处理层**。

**H4：救援格的 SAE 承载归因（阴性，2026-11-04）**：对 9 个救援格做稀疏自编码器
归因——T1 主检验中 CTX-M/TEM 在全部 8 档 **0 显著**（min q = 1.0）；SHV 大面积
显著（810/3229/155/145 及 LAST 536/3060/11/0），但**限定 E. coli 内后 8 档全 0**
（min q = 1.0），基因组去重后仅剩 52/6/4/2、0/1/0/0——**物种组成假象**。family 折
仅 dict4096 出 2 列且 q_within_arm = 1.0、效应量 0.0774，命中的 latent 指向
MBL/OKP 方向。T2 探针**跨档方向翻转**（SHV cefotaxime 0.0238 vs 0.9762；family
ampicillin 0.871 vs stored 0.129）→ 无法支撑承载论断；退化档恒 0.500（管道正确性
信号）。T3 权重 × 字典中心化 R² 有 4/9 达 0.78–0.94，但**头号锚格 family pip-tazo
为负**（−2.13/−3.09）；top-10 latent 只占正贡献质量 2.5%–18.7%（dict4096
0.105–0.187 / dict32768 0.025–0.088），**高度弥散**。谱系只有名单级呼应
（CTX-M-27/14 点亮、CTX-M-15 不点亮；TEM-12/39 点亮、TEM-1/30/33 不点亮；SHV t3
全空）；去重后"近 WT 富集"不成立（n_mut ≤ 3 占比 0.587 < 全库 0.676、中位 3 vs 2）。
**四档 SAE gate 全 NOT MET，不翻案**；同配方不 transfer 到 LAST 空间（cos
0.621 / 0.258 死字典；若要扫 last-space 须按 MSE 重标 l1）。机制承载仍在条件似然
与等位谱系（4.7.2），不在表示层。

### 4.7 救援定律：从"存在"到"部署边界"的七段证据链（二波/三波/H 线收口）

**定义**（全节统一）：Δ = AUROC(嵌入臂) − AUROC(presence 臂)，同格同模型类；
**flip（翻盘）= 点估计为正**；**可信翻盘 = flip ∧ reportable（ΔCI_lo > 0）∧
训练侧非脆弱**（该格 train 阳性数不足即判 fragile，不进可信计数）。路由
**of record = A4.1**（`fusion_08` 融合 + zs OOF 否决路由）；canonical 主读数取
**win4070 canonical**，fail-closed 与 CI 过零两口径并列。嵌入臂除注明外为
ESMC-600M，主读数取 **logreg**。

#### 4.7.1 存在（二波，family 折与跨家族复现）

- 家族折 **24 格中 10 格嵌入翻盘**（logreg），跨三个菌种与多个药格；最强两格：
  pip-tazo presence 0.145 → embedding **0.959**（Δ **+0.814** [0.636, 0.973]）、
  ertapenem 0.271 → **0.753**。同折 presence 中位仅 **0.42**（Ec ampicillin 低至
  0.048）——**空间先出现在"规则弱"的位置**。
- 跨家族独立复现 **3/3**（`results/multi_family_holdout/`）：CTX-M 1 格可信翻盘
  （pip-tazo +0.544 [0.169, 0.903]）、SHV 2 格（Ec cefotaxime +0.279 [0.096,
  0.442]、ceftazidime +0.327 [0.218, 0.428]）、TEM 2 格（Ec aztreonam +0.258
  [0.122, 0.348]、pip-tazo +0.109 [0.048, 0.170]）。**格级不重合，唯一跨臂格为
  pip-tazo**；新臂 year-TVD 0.299/0.313 vs CTX-M 0.089（切分质量差已披露）。
- 时间外推的"Δ 链"（`results/early_warning/`）：**+0.814（family）→ +0.544
  （era-matched）→ +0.259 [0.190, 0.328]（预警）**；预警折 reportable **0/3**，
  两个翻盘格**均退化**（pip-tazo 1R/294S、ampicillin 228R/1S），ertapenem 预警
  train 阳性 0 → **UNAVAILABLE**。折价主因不是嵌入变弱（绝对水平 0.673 ≈
  0.631），而是 **presence 不再塌方**（0.415 vs 0.087）。**口径区分**：这是
  时代-matched 的家族互换设计（train ≤2009 纯 TEM/SHV → test 2010–2017 纯
  CTX-M），与 4.1 的 ≤2017|2018–2023 时间折不是同一折——那里 presence 已饱和
  （中位 0.975）、Δ 中位 +0.0003，两折方向不矛盾：**没有 presence 塌方就没有
  救援空间**。
- 时间维度剂量-响应（B4a.2 time-to-value）：五窗 ≤2009/11/13/15/17 的 pip-tazo
  Δ = **+0.259/+0.403/+0.575/+0.782/+0.793**；追平 era 锚 +0.544 落在 ≤2013 窗
  （插值 ≈ 2012.6）——**效应随"离测试期多远"单调释放**。

#### 4.7.2 受控（新颖性开空间，等位谱系定位置）

- 谱系解剖（`results/rescue_lineage/`）：CTX-M-27 n_mut=2/share 0.43、CTX-M-15
  n_mut=60/share 0.29（但均值贡献为负）；SHV-12 n_mut=3；TEM-30/33/40（IRT）
  n_mut=1，正贡献子集均值 ≈ **+0.59** > TEM-1 ≈ +0.31。
- **质量 ≠ 强度**：家族新颖性打开空间，决定性的是**等位谱系**（近 WT 但功能已
  变）。规律改述为：「**家族新颖性开空间、等位谱系（近 WT 但功能已变）决定兑现
  位置**」。
- **H2 v1 前瞻**（`results/rescue_law_generalization/`）：五臂仅 **1/5 复现**
  ——aac(3)-IIe（Kp × tobramycin，Δ +0.134 [0.020, 0.242]）；qnrS1 单序列 →
  常向量 **AUROC ≡ 0.500**；bla 对照三臂全 replicated（7/2/1、9/2/2、9/2/2），
  174 格中 35 可行、18 有符号。
- **H2 v2 扩检**：14 个新臂 **14/14 not_replicated**（2 臂 NOT_EVALUABLE）——
  合计 22 臂 / 可评价 20 臂 / **69 个 OK 单元格**。

#### 4.7.3 双条件（新颖 ∧ V ≥ 2：必要但不充分）

- **机制闸（必要条件）**：`n_vec_cell == 1 ⟺ AUROC_embedding == 0.500`，
  **69/69 零反例**——测试集只有一种嵌入向量时，嵌入臂在结构上不可能超过随机。
- **不充分**：阈上（V ≥ 2）可信翻盘 **6/49 = 12.2%**（Wilson CI 5.7–24.2%）；
  退化层 20 格可信翻盘 **0/20**（3 次名义翻盘的最大 ΔCI_lo 恰为 0.500，是常向量
  签名）。
- **剂量-响应只在臂级成立**：阈上（V ≥ 2，n=49）cell 级 V ↔ Δ 的
  **ρ = 0.024 [−0.259, 0.299]**（p=0.87）；**臂级**（n_vec_arm 轴）合并 20 臂
  ρ = **0.641 [0.251, 0.840]**（p=0.0023，低于 Bonferroni 阈值 0.0042），但
  **非 bla 域内同轴 17 臂 ρ = 0.236 [0.000, 0.521]**（p=0.362，与零不可区分）
  ——臂级剂量-响应由 3 个 bla 锚臂与非 bla 臂的**域间落差**驱动（域内是阶梯不是
  斜率），**不能外推为"越新颖越好"**。
- 阈值区间 **(1, 2]**；三条反例：sul1（供货 52 → n_vec 9→0）、SHV
  Kp/ceftazidime（n_vec_cell 48 → Δ −0.29）、oqxA（供货 107 → 0 个可评价 cell）。
  唯一非 bla 救援 aac(3)-IIe 的 n_vec_cell = 2（阈上最低档），且 canonical 三模型
  对账后**仅 logreg 复现**（rf −0.087、xgb +0.064，均不 replicated）——**非 bla
  的唯一救援是 logreg 特有的**。
- 特征塌缩是同一机制的另一面（H4 §2）：9 个救援格测试集只有 **3–21 个不同嵌入
  向量**（SHV 两格 100 行 → 3；family/CTX-M pip-tazo 302 行 → 11、阳性侧仅 2；
  TEM aztreonam 377 行 → 10、阳性侧 1；TEM pip-tazo 1980 行 → 21）——**救援的
  "机会"与"可辨识性"来自同一处：等位空间窄**。

#### 4.7.4 预注册确认（B4-2 盲态 + TEM 新轴）

- **B4-2 盲态确认：1/4 PASS**。family / era / SHV 三臂 **FAIL_OPPOSITE**
  （−0.0063 / −0.0057 / −0.0566，CI 全负），TEM **PASS +0.1603**；n_mut 轴
  94–95.3% 零值退化。计划与代码哈希先冻结，**零实质偏差**——这是一次诚实的
  部分失败，不是程序瑕疵。
- **TEM 新轴**（`results/prereg_confirm/tem_newaxis_report.md`，n = 5198 / 1321
  基因组 / 9 格；fail-closed 15/15 全 PASS、偏差零）：H1 presence_margin
  **β = −0.7964 [−0.9708, −0.6236]**（SIGNAL、负向、**非单调**）；H2 谱系
  one-hot（基线 broad_spectrum）**IRT +0.3367 [+0.2618, +0.4088]**、**ESBL
  +0.2231 [+0.0350, +0.4055]**、other n=3 降权；H3 n_mut PASS +0.1603
  [+0.1177, +0.2093]，但零值占 **95.3%**、仅作对照。臂级 SIGNAL（A+B）。
- 口径限制：**cell 级非独立**、基因组级重采样（与 half1 同面、不同轴）。
- H2 的 canonical 对账（`results/rf_canonical_v20261104/RECONCILE_H2H3.md`）：
  90 格仅 2 格移动（均为 rf，max 0.5269，两格 ns→ns），logreg/xgb **零漂移**、
  翻转 0，8 臂 primary + 15 条 verdict 全等；headline 格三模型逐字节相同。

#### 4.7.5 不可约（标签与协议都买不回）

- **标签买不回**（`results/irreducibility/head_start`）：把 leading 3 格的靶家族
  标签按 k 递增喂入，k=845 时 presence 仍只有 **0.348 / 0.452 / 0.100**，而对应
  三格的 embed0 线为 **0.529 / 0.753 / 0.631**——**追平点不存在**（logreg 主读数；
  leading 集 AUC 0.889（log 轴归一）、macro leading embed0 线 0.638；k=0 时
  macro presence 0.454）。
- **协议买不回**（C4）：协议模型类 leading oracle **0.609 < embed0 0.638**；
  logreg 层 0.394；full 六模型类 0.726（点估计越线，但**逐格 ΔCI 全含 0**，属
  单样本秩噪声）；fullscan 最高 0.851 同理（`coarse_pooled_fampost`；须如实披露
  `coarse_only`/`pooled_kmer`/`coarse_fampost` 有 ΔCI 不含 0 的胜出格）。
- **通道买不回**（C4.3）：家族 ID 在格级为常数（结构性惰性）；成本类为
  annotation 的最佳臂 `coarse_only` leading@k0 = **0.631（−0.007）**，再加等位
  序列上下文（`coarse_pooled`）也只到 **0.634（−0.004）**，均未过 0.638 线；
  oracle 全预算仅 `pooled_kmer` 0.737 越线（单格驱动）；正式 `gene_sequences`
  通道 macro 0.439 < 0.638（方向不变）。
- 结论：**嵌入携带的信息无法由"更多标签 / 更强协议 / 更多特征通道"复制**——
  这既是它值得部署的理由，也是它只在窄等位空间里兑现的理由。

#### 4.7.6 收割方法（of record = A4.1；三条死路）

- **方法 of record = A4.1**（`fusion_08` 融合 + zs 否决路由；
  `results/rf_canonical_v20261102/RECONCILE_REPORT.md`）。canonical win4070 终值：
  **fail-closed 7/10、CI 过零口径 10/10、剔 rf 5/6**；**family 显著回退 1、
  random 17 格 0 回退、time 39 模型格 0 回退**；Δ(route − presence) 中位
  **+0.000**。A4 对照 = **6/10（CI 9/10）**、剔 rf 4/6、family 回退 2 格——两口径
  差 = **3 个 DEFAULT_NO_OOF 结构性单类回退格**（E. coli ertapenem logreg/rf、
  meropenem rf）。
- 覆盖缺口照实披露：time 3 格、family 6 格、全表 12 格未覆盖。
- **引用纪律**：终值一律带 canonical 出处 + **fail-closed**，CI 过零口径并列
  披露；**不得只报 10/10**。
- 被否决的三条融合/路由：朴素拼接 **3/16**；A2 晚融合 **3/10**（判据 1/2 均不
  成立）；A3 hard 路由 **7/10** 但 random 有 2 个 xgb 边缘回退——故均不作 of
  record。已知边界：A4.1 下 pip-tazo/logreg 0.724 未回升（见 4.3 旁路线关闭）。

#### 4.7.7 部署边界（H3 回放：内容新颖必要非充分）

- **回放设置**：2009 年末视角——train ≤2009 = 1223 基因组（纯 TEM/SHV），test
  2010–2017 = 392 基因组（纯 CTX-M）；12,936 预警行（有 AST 4,773 / 无 AST
  8,163）；嵌入覆盖 1223/1223、392/392。
- **工件可信**：**工件 vs canonical route AUROC 15 项 max|Δ| = 0.00e+00**
  （tol 1e-9）；六档漂移探针 72 项，非跨机项 worst 5.55e-17。
- **检测力满分**：路由档 NOVEL_DETECTED 5,422 / STRUCTURAL_GAP 7,056 /
  IN_DISTRIBUTION 458；**基因级新颖命中 100%（392/392）**。
- **检测到 ≠ 该信**：logreg 6 个可评格 **4 回退/2 改进、Δ 中位 −0.2736**——旗舰
  回退 Ec/cefotaxime presence 0.868 → route **0.217**（Δ −0.651 [−0.727,
  −0.560]）；rf 2 回退/3 改进（中位 +0.0920）；xgb 2/2（−0.0222）。xgb
  reportable_trusted 排名预算 recall 0.124 / precision 0.948 / FPR 0.023
  （presence 0.106 / 0.086）。
- **部署前提**：上生产前**逐格做嵌入臂 vs presence 单臂对比**（B4a 型基线），
  按该格结果选臂；**time 型漂移检测不到**；结构缺口格**不给可信分**（分数照出、
  进清单、不进命中率聚合、不作决策依据）。
- **两个真 bug（已修、留档）**：① `t=1/7` 的 CSV 解析低 1 ULP + 严格不等式
  `novelty > t` → 17 个基因组静默切错臂（单格 AUROC 差 7.5e-2）→ 阈值改存
  `routing_params.jsonl`（repr）+ `float_precision="round_trip"`，纳入 bundle
  完整性校验；② 大量同分下固定 0.5 切割静默不报警 → 定义**排名预算**（每格每臂
  容量 `ceil(10%×n)`）+ `*_tie_frac_at_cut` 披露压线并列（route 臂 18 格中位
  0.35、完全同分 3 格）；该口径只用于同格同容量两臂对照。
- **canonical 未产出（blocked）**：三次尝试 drift 闸全过（rf 5.97e-3 同机归零），
  前两次卡在 artifact 同机复现闸（logreg lbfgs 双 basin、逐位相同），第三次主机
  失联未确证；按红线**不第四次点火**。引用须带「m4 本地代跑、rf 对 canonical B4a
  含 5.97e-3 已知跨机漂移」。

**七段一句话**：救援**存在**（外推区 10/24、跨家族 3/3）→ 可**受控**（新颖性开
空间、等位谱系定位置）→ 有**双条件**（新颖 ∧ V ≥ 2，必要不充分）→ 经**预注册
部分确认**（B4-2 1/4、TEM 新轴臂级 SIGNAL）→ **不可约**（845 标签与协议 oracle
都买不回）→ 可**收割**（A4.1 canonical fail-closed 7/10、random/time 0 回退）→
**部署须逐格验证**（新颖命中 100%，但 logreg 4/6 回退）。

**引用纪律**：本节数字一律带口径——fail-closed vs CI 过零、canonical 出处、
logreg 主读数（rf/xgb 得不出同一结论）、m4 本地代跑（H3 无 canonical）、
cell-level 非独立（H2 基因组级重采样）。**不得**把本节读作"pLM 全面胜出"或
"所有切分都基线更强"。

## 5. 讨论

**pLM 增量边界已被数据划清**：监督路线全形态无翻盘；零样本功能排序是
真实但蛋白依赖的增量。机理直觉：预训练的序列-功能耦合可迁移到"排序
变异效应"，打不过"从表型标签学判别"——因为 presence 特征已是该任务的
近似充分统计量。

**"更大=更通用"被证伪 + 全库平局**：6B 在细菌酶上放大 ESMC 优势、在人源
蛋白上单调恶化（子集）；而 189-assay 全库扫描显示 600M 与 ESM2-650M
中位差距为零、逐 assay 幅域近 0.5——文献中零样本评分结论互相矛盾的现象
有了定量解释：**异质性是常态，平局是底色，选型必须逐蛋白做**。

**对 AMR 预警实践的启示**：当前可辩护的决策链 = presence 规则（已知
等位）→ **逐格验证过的条件路由（外推区）** → **零样本功能排序（新等位，AMR 酶用
6B）** → 等位组合注释（epistasis 警示）→ 组合注释/结构证据辅助解释；**避免**监督
微调预测器与多任务 trade-off 联合预测。本项目提供了罕见的完整成本证据（五档 0/39
曲线 + 救援定律七段链）。

**救援定律的项目级含义**：项目从"pLM 有没有用"推进到"pLM 在哪一格有用、那一格
能不能部署"。三点直接改变决策方式：① **评估单位从"模型"改为"格"**——同一模型在
家族外推可把 pip-tazo 从 0.145 抬到 0.959，同一格在时间预警折回落到 **+0.259**
（该折 reportable 格 **0/3**，翻转只发生在退化格）；任何"pLM 胜/负"的总账式结论
都是口径错误。② **部署门槛是逐格
对比，不是全局指标**——H3 回放里新颖检测 100% 命中并不保证该信（logreg 4/6
回退），上生产前必须逐格补一次 presence 单臂基线。③ **"新颖"是可测的前置条件，
不是承诺**——V ≥ 2 的机制闸可用来**筛掉不可救的臂**（省算力、避免把 0.500 误读
成"没信号"），但不能用来**承诺收益**（阈上可信命中率仅 12.2%）。重申禁语：
**不得**写"pLM 全面胜出"、**不得**写"所有切分都基线更强"——本项目的正向证据
全部限定在外推区的条件性子集内。

## 6. 局限

前瞻验证窗不存在（BV-BRC 2024+ 为零），时间切分为回顾性边界模拟；
ESMC 同源物可能在预训练集（G3a 按上界解读）；CAZ-AVI 案例格 n=49，
设计内不进微调主表；ProSST G3b CI 已统一 B=10,000 并按 **tied LM head** 口径报
**0.709 [0.646, 0.770]**（勘误 prosst_untied_head_2026-11-02：旧 0.461
[0.369, 0.551] 系 checkpoint 缺头被 transformers 5.x 随机初始化、不可复现、废止）；
Boltz-2 亲和力头对共价/可水解底物 OOD；SAE 为阴性（342 样本硬约束）；
新等位分诊为工作流演示而非前瞻验证；S181T 为计算候选，未经湿实验。

救援定律一侧的局限同样要写明：① **H3 部署回放的 canonical 未产出（blocked）**——
现有终值来自 m4 本地代跑，rf 对 canonical B4a 含 5.97e-3 已知跨机漂移，第三次
点火主机失联、按红线不再重试；② **H2 v2 的 14 个新臂只在 logreg 上扩检**，
rf/xgb 的臂级结论待补，唯一非 bla 救援 aac(3)-IIe 在 rf/xgb 下不 replicated；
③ **救援格的有效设计点极少**（测试集 3–21 个不同嵌入向量），单格 Δ 的方差与
秩噪声不可忽略；④ **TEM 新轴为 cell-level、非独立**（基因组级重采样），只能作
臂级 SIGNAL；⑤ **early_warning 只覆盖单家族、单方向**的时间外推，reportable
0/3；⑥ **LoRA-6B 的 1/15 产物仅留档、不作推断**，E 线与融合线已关闭，不构成
可复现的替代路线。

## 7. 结论

AMR-pLM 以预注册门与防泄漏切分给出完整答案：**蛋白语言模型对 β-内酰胺酶
耐药预警的可辩护增量在新变异零样本功能排序，不在监督微调**（五档 0/39 证伪）。
机制上，pLM 嵌入携带丰富的家族级信息、稀薄的单点功能信息，变异功能
效应需经零样本条件似然读取且蛋白依赖；临床工作流（规则 + 零样本排序 +
组合注释 + 结构证据）已被演示，生成式设计（S181T）提供了从解释走向
设计的下一步。

第二层答案（二波/三波/H 线）：**嵌入在外推区存在可收割的条件性救援**——
家族新颖性开空间、等位谱系定位置，双条件（新颖 ∧ V ≥ 2）只作机制闸而非收益
承诺，且不可由更多标签或更强协议复制；条件路由 A4.1 以 canonical fail-closed
7/10 立为 of record，但**部署必须逐格验证**（回放中新奇检测 100% 命中、
logreg 仍 4/6 回退）。因此本项目的结论不是"pLM 胜出"，而是**在明确划定的
切分与格子上，pLM 提供了 presence 规则买不到的信息，并给出了安全的取用方法**。

## 附录 A：口径红线

1. D179Y 锚点：Ambler 179 ≡ 序列 178；KPC-3 = KPC-2 + 仅 H272Y。
2. CAZ-AVI 严格 lab-only（**Ec 107 / Kp 260 基因组，均 <300**）为设计内案例药，
   不进微调主表；旧"760 达标"与 "n=292/104" 口径均已废止。
3. BV-BRC 2024+ 为零：前瞻表述仅对 ESM2（cutoff 早于边界）。
4. Boltz-2 只报相对 Δ + ipTM。
5. ESMC 官方榜单平庸与 6B 本项目反超分开标注。
6. D179Y/Ω-loop 等位全程剔除出监督训练。
7. 阴性结果如实报告，不挑 seed、不改口径。

## 附录 B：决策门总账

| 门 | 结论 |
|---|---|
| G0' 权重许可 | PASS（biohub 全 MIT；ESM3-open 许可快照三代并存） |
| G1 数据卡 | 17 PASS / 5 CASE_ONLY |
| G2 嵌入增量 | **未过**（0/17，原切分）→ 主线切研究 B；**dedup95/ANI99 已收口（2026-10-28/30）**：等位 = `dedup95_balanced`；**全基因组最终 = `genome_ani99_grouped` ANI99 grouped bootstrap 零损失**（219 簇、22 格 logreg 2/6/14）——原 0/17 非完全稳健但不支持"pLM 全面胜出"，不改门判 |
| G3a 零样本校准 | PASS（8/8；扩面后限定蛋白语境） |
| G3b KPC-2 全扫描 | 6B 0.758；**未达完整预注册 PASS**（WT-LR 基线与 ΔCI 已跑 2026-10-31，阴性：vs WT-LR OOF 0.7372 Δ=+0.021 [−0.140, 0.167]，ΔCI_lo 全部 ≤0，`g3b_full_prereg_pass=False`——基线齐、判定不通过） |
| G4 微调经济学 | **random 五档 0/39**（2026-10-24 收官；+ ft03 genome_clonal 救援）+ **family 两格 superior**（2026-10-27；E. coli ceftazidime logreg，CI 全正；39 格 TOST 0/8/2/6/23）；**time 折已收齐（2026-10-31：39 格 TOST 6/1/0/21/11——0 superior/6 equiv/1 inferior；配套 dedup95_purged_time 净化敏感性已完成）**——整体 random 全阴、family 两格正向、time 0 superior/6 equiv/1 inferior，**已验收（2026-10-31）：四切分 as-executed 收口（random 0/39、genome_clonal 救援 0/19、family 0/8/2/6/23、time 6/1/0/21/11；预注册 10-seed + TOST ±0.02 vs as-executed 3-seed + TOST ±0.01）**（`docs/rerun_plan_2026-10-26.md`） |
| G5 生成设计 | **双轨（2026-10-26）**：**GO for exploratory hypothesis generation**（生成线作为低成本探索工具正式保留）；**NO-GO for validated/adopted design**；S181T 仅 candidate, not validated，多模型打分不替代实验 |
| SAE 可解释性 | 阴性（如实报告） |
| 案例报告 | 成稿（`docs/case_report_kpc_cazavi.md`） |

> 脚注：**H 线（二波/三波/H1–H4）不属于任何决策门**——它是 4.7 与附录 C 的独立
> 证据链，不改上表任何门判。**G3b 的多打分器维度以 6B 单打 0.7578 为准**；
> in-sample 融合 0.7628 不得引用为泛化结果。**D 线已封顶**（joint ProSST-tied
> 3/14，未破 indep 4/14）；**E 线与 LoRA-6B 已关闭/终止**（后者 1/15 留档、不作
> 推断）。

## 附录 C：救援定律证据链（七段）

| 环节 | 主产物 | 关键数字 | 口径与限制 |
|---|---|---|---|
| ① 存在 | `results/multi_family_holdout/`、`results/early_warning/` | family 折 24 格中 10 格翻盘（pip-tazo 0.145→0.959，Δ +0.814 [0.636, 0.973]）；跨家族 3/3（5 格，格级不重合）；预警折 Δ +0.259 [0.190, 0.328]、reportable 0/3 | 嵌入臂 ESMC-600M、logreg 主读数；预警折两格退化、ertapenem UNAVAILABLE |
| ② 受控 | `results/rescue_lineage/`、`results/rescue_law_generalization/` | CTX-M-27 n_mut=2/share 0.43、CTX-M-15 n_mut=60 但均值为负；IRT n_mut=1、正贡献均值 ≈+0.59；H2 v1 五臂 1/5 复现（aac(3)-IIe +0.134 [0.020, 0.242]） | 质量≠强度；家族新颖性开空间、等位谱系定位置 |
| ③ 双条件 | `results/rescue_law_generalization_v2/` | `n_vec_cell==1 ⟺ AUROC==0.500` 69/69；阈上可信翻盘 6/49 = 12.2%（Wilson 5.7–24.2%）；cell 级 ρ=0.024 [−0.259, 0.299]（n=49）；臂级 ρ=0.641 [0.251, 0.840]（p=0.0023）；非 bla 同轴 17 臂 ρ=0.236 [0.000, 0.521] | 必要条件非充分；阈值 (1, 2]；14 新臂 14/14 not_replicated；非 bla 唯一救援仅 logreg |
| ④ 预注册确认 | `results/prereg_confirm/tem_newaxis_report.md`、`RECONCILE_H2H3.md` | B4-2 1/4 PASS（family/era/SHV FAIL_OPPOSITE：−0.0063/−0.0057/−0.0566；TEM +0.1603）；TEM 新轴 H1 β=−0.7964、H2 IRT +0.3367/ESBL +0.2231、H3 +0.1603（95.3% 零值）；canonical 90 格仅 2 格移动、翻转 0 | 计划+代码 sha 先冻结、零偏差；cell-level 非独立（基因组级重采样） |
| ⑤ 不可约 | `results/irreducibility/` | head-start k=845 时 presence 仍 0.348/0.452/0.100（embed0 0.529/0.753/0.631）、追平点不存在；C4 协议 oracle 0.609 < 0.638；C4.3 `coarse_only` 0.631、`coarse_pooled` 0.634、`gene_sequences` 0.439 | full/fullscan 点估计越线但逐格 ΔCI 全含 0（单样本秩噪声），须披露 ΔCI 不含 0 的胜出格 |
| ⑥ 收割 | `results/rf_canonical_v20261102/RECONCILE_REPORT.md`、`results/router_deployment/` | A4.1 canonical **fail-closed 7/10**（CI 过零 10/10、剔 rf 5/6）；random 17 格、time 39 模型格 0 回退；Δ 中位 +0.000；A4 对照 6/10（CI 9/10） | 两口径差 = 3 个 DEFAULT_NO_OOF 单类回退格；缺口 time 3/family 6/全表 12 格；朴素拼接 3/16、A2 3/10、A3 7/10 |
| ⑦ 部署边界 | `results/router_deployment/deploy_report.md` | 工件 vs canonical route AUROC 15 项 max\|Δ\| = **0.00e+00**；新颖命中 100%（392/392）；logreg 4 回退/2 改进、中位 −0.2736（旗舰 0.868→0.217）；xgb recall 0.124/precision 0.948 | **H3 canonical blocked**（m4 本地代跑、rf 含 5.97e-3 跨机漂移）；time 型漂移检测不到；结构缺口格不给可信分 |

**附录 C 引读纪律**：本表任一数字离表引用时，必须同时带出处（canonical / m4
本地）、口径（fail-closed 或 CI 过零）、模型（logreg 主读数）与限制（cell-level
非独立、H3 无 canonical）。**不得**用本表支持"pLM 全面胜出"或"所有切分都基线
更强"。
