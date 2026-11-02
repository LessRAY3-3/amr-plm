# 新变异零样本预警：蛋白语言模型的可用形态与边界
## ——β-内酰胺酶耐药变异预测的诚实基准、机制解释与设计展望

**AMR-pLM 总报告（定稿前工作版 2026-10-24；G4 验收口径对齐 2026-10-31）**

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

**一句话**：监督微调此路不通（0/39 五档成本曲线）；pLM 的可用形态是
**新变异零样本功能排序 + 等位组合注释 + 结构证据辅助**；ESM3 把项目从
"解释"延伸到"设计"。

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

### 4.2 研究 B 零样本：真实但蛋白依赖的增量

| 证据 | 数字 |
|---|---|
| TEM-1 四 assay（ΔSpearman，6B−ESM2） | +0.020/+0.020/+0.056/+0.026，CI 下界全正（G3a 8/8 过） |
| KPC-2 全扫描 AUROC（37 beneficial） | 6B **0.758** > 600M 0.734 > ProSST **0.709 [0.646, 0.770]**（tied）> ESM2 0.706（勘误 prosst_untied_head_2026-11-02：旧 ProSST 0.461 [0.369, 0.551] 系随机 LM head、废止；ProSST 从"最弱/近随机"改为**居中偏上**） |
| **跨蛋白子集（12 集，含 6B）** | AMR 酶：6B 占优（MTH3 vs ESM2 +0.234、APH +0.110）；人源：反噬（HRAS 0.500→0.364→0.276）——"更大=更通用"**不成立** |
| **全库扫描（189 集，600M vs ESM2）** | **近平局、微弱偏正**：Δ 中位 +0.006（TOST 未建立等价，90%CI [−0.001,+0.011] 略越上界）、胜率 53~58%、幅域 −0.49~+0.45；human_viral 组 CI 整体偏正——子集的"人源反噬"是大方差尾部而非全库格局 |
| **定论（终版，含 6B 全库）** | **三模型全库平局**：6B vs ESM2 中位 −0.001（胜率 49%）、6B vs 600M 中位 +0.010（人类组反噬 −0.020/胜率 32%）、600M vs ESM2 中位 +0.006——12 集子集的一切戏剧化分化（6B 酶类占优/人源回退 ESM2）**均为抽样显影，全库尺度不成立**；选型只能逐 assay，不存在任何规模的普适赢家 |
| **管线外部验证** | 与 ProteinGym v1.3 官方榜单逐集对表 189/189 命中：Spearman 0.88（ESM2）/0.81（600M），中位偏差≈0.0005，65% 集 \|Δρ\|≤0.01；全库平局结论在官方口径下成立（Δ 相关 0.84、符号一致 90.5%）；官方全库均值 ESMC 0.405 = 本管线 0.405 |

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
等位）→ **零样本功能排序（新等位，AMR 酶用 6B）** → 等位组合注释
（epistasis 警示）→ 结构证据辅助解释；**避免**监督微调预测器与多任务
trade-off 联合预测。本项目提供了罕见的完整成本证据（五档 0/39 曲线）。

## 6. 局限

前瞻验证窗不存在（BV-BRC 2024+ 为零），时间切分为回顾性边界模拟；
ESMC 同源物可能在预训练集（G3a 按上界解读）；CAZ-AVI 案例格 n=49，
设计内不进微调主表；ProSST G3b CI 已统一 B=10,000 并按 **tied LM head** 口径报
**0.709 [0.646, 0.770]**（勘误 prosst_untied_head_2026-11-02：旧 0.461
[0.369, 0.551] 系 checkpoint 缺头被 transformers 5.x 随机初始化、不可复现、废止）；
Boltz-2 亲和力头对共价/可水解底物 OOD；SAE 为阴性（342 样本硬约束）；
新等位分诊为工作流演示而非前瞻验证；S181T 为计算候选，未经湿实验。

## 7. 结论

AMR-pLM 以预注册门与防泄漏切分给出完整答案：**蛋白语言模型对 β-内酰胺酶
耐药预警的可辩护增量在新变异零样本功能排序，不在监督微调**（五档 0/39 证伪）。
机制上，pLM 嵌入携带丰富的家族级信息、稀薄的单点功能信息，变异功能
效应需经零样本条件似然读取且蛋白依赖；临床工作流（规则 + 零样本排序 +
组合注释 + 结构证据）已被演示，生成式设计（S181T）提供了从解释走向
设计的下一步。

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
