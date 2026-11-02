# KPC × CAZ-AVI 临床案例研究：pLM 打分器、规则工具与结构证据的对照

> 阶段 7 案例报告（工作稿 2026-10-18；2026-11-02 按勘误
> `prosst_untied_head_2026-11-02`（`results/prosst_untied_erratum/erratum.md`）
> 更新全部 ProSST 叙述与数字：旧 untied 随机 LM head 值废止、正式口径 = tied）。
> 数字来源：`docs/case_report_numbers.md` 卷宗
> （全部可溯源至 results/ 与 experiments/LOG.md）；图见 `figures/fig_*.png`。
> 口径红线见附录 A，任何引用不得越过。

## 摘要

针对"携带 Ω-loop 变异（D179Y 家族）的 KPC 基因型能否被提前预警 CAZ-AVI 耐药"
这一临床问题，本研究把四个蛋白语言模型打分器（ESM2-650M、ESMC-600M/6B、
ProSST-2048）、规则工具基线（presence + 逻辑回归）与两类结构证据（Boltz-2
复合物、ESMFold2 单体）放在同一案例上对照。结论三层：（1）零样本功能打分上
ESMC-6B 最稳（KPC-2 全扫描 AUROC 0.758），但**没有任何打分器把单突变 D178Y
判为有益**——案例变异的有害性体现在**组合背景**上（KPC-31 = D178Y+H272Y 为文献
记载的 CAZ-AVI 逃逸等位；勘误 prosst_untied_head_2026-11-02：旧"ProSST 面板
+0.205 居最高档"系随机 LM head 产物，废止——tied 口径 KPC-31 仅 −0.374、
42.5 分位、rank 134/233，组合背景的解读改以 dllr/临床证据线为准，
见 `results/prosst_untied_erratum/erratum.md`）；（2）规则工具仍是全场最强：presence 基线在
CAZ-AVI 格 AUROC 0.968，五档微调 39 格严格翻盘 **0/39**；（3）多任务微调头会把
"CAZ-AVI 耐药 ∧ 碳青霉烯敏感"的 trade-off 模式**系统性高估**（预测 18.16%±2.42pp
vs 实测 0/46），临床上直接采信会出错。现阶段诚实建议：KPC 基因型预警用
presence 规则 + 等位注释已足够；pLM 的可辩护增量在**零样本功能排序**，
不在监督微调。

## 1. 临床背景与问题

KPC（Klebsiella pneumoniae carbapenemase）是肠杆菌目最难缠的碳青霉烯酶之一。
CAZ-AVI（ceftazidime-avibactam）曾是其兜底选项，而 KPC 的 Ω-loop 变异
（文献 Ambler **D179Y** ≡ 序列坐标 **D178Y**，+1 偏移已实证锚定）与 CAZ-AVI
耐药案例相关。两个极易混淆的编号口径必须先钉死（Alsenani 2022）：
**KPC-3 = KPC-2 + 仅 H272Y，不是 D179Y 型**；携带 D178Y 的案例等位是
KPC-31（D178Y+H272Y）等。

临床问题：对携带这类变异的基因组，能否（a）预警 CAZ-AVI 耐药，（b）同时
不误伤碳青霉烯敏感性的判断（trade-off 模式：CAZ-AVI R ∧ meropenem S 在
临床上意味着换药窗口，报错了就是两条人命线）。

## 2. 数据与设计一句话

研究 B（变异功能级）真值只来自 DMS/酶学/文献面板：KPC-2 定向进化 5,567 单突变
（37 beneficial，Fig.5B 口径）、TEM-1 四组 DMS（**989–4,996** 突变/集；扩面
后跨蛋白子集共 **12 集**）、BLDB/文献
879 酶目录；BV-BRC 整株药敏永不当单蛋白真值。D179Y/Ω-loop 等位按 3.6-d
**等位子集排除**出监督训练（50 等位），测试输入保留完整等位。frozen splits
+ contract 校验 + 全产物 SHA256。

## 3. 结果

### 3.1 零样本功能打分：6B 最稳，ProSST 居中偏上（勘误后）

**G3a（TEM-1 校准，ΔSpearman，6B−ESM2）**：4/4 assay 显著为正、CI 下界全正
（+0.020~+0.056）——ESMC 零样本可用性成立，且 6B > 600M。

**G3b（KPC-2 全扫描，AUROC 对 37 beneficial 排序）**：

| 打分器 | AUROC [95% CI] |
|---|---|
| ESMC-6B | **0.758 [0.669, 0.837]** |
| ESMC-600M | 0.734 [0.644, 0.816] |
| ProSST-2048 | **0.709 [0.646, 0.770]**（tied 口径；勘误 prosst_untied_head_2026-11-02：旧值 0.461 [0.369, 0.551] 系 checkpoint 缺 LM head 被 transformers 5.x 随机初始化，不可复现、废止，仅留审计痕迹；tied 值 0.709） |
| ESM2-650M | 0.706 [0.612, 0.793] |

（图 `fig_g3b_scorers.png`（已按 tied 口径重制）。四行 CI 统一 **B=10,000**（ProSST 行经
`scripts/rv01_prosst_g3b_ci.py` 重算、tied 产物
`results/g3b_kpc2/prosst_g3b_ci_B10000_tied.csv`，见附录 B）；预注册的 WT-LR 基线与
差值 CI **已跑（2026-10-31，阴性**：vs WT-LR OOF 0.7372 Δ=+0.021
[−0.140, 0.167]，ΔCI_lo≤0），G3b **仍不称完整预注册 PASS**（基线齐、
判定不通过；勘误注：tied ProSST 行对 onehot_Ω-loop 首次 ΔCI_lo>0
（+0.106 [0.003, 0.213]），但三条基线须全过才算完整 PASS，照旧不称）。）

### 3.2 案例变异的多打分器分歧——本案例的核心发现

单突变 **D178Y 在所有序列打分器与 ProSST 的全扫描中都排在偏低侧**
（6B dllr=−11.03，排名 4,840/5,567；ProSST tied dllr=−1.347，排名
1,800/5,567——勘误 prosst_untied_head_2026-11-02：旧值 −0.767、排名 5,215
系随机 LM head、废止；tied 后仍为负、仍低于中位，但"垫底"叙述废止）；
ProSST top-40 富集 0/40（tied 口径不变）。即：**没有任何一个打分器认为孤立的 D178Y 是有益突变**
（图 `fig_kpc2_scan_d178y.png`，已按 tied 口径重制）。

但在**等位组合面板**上（ProSST 对 233 个 KPC 临床等位打分），勘误
prosst_untied_head_2026-11-02 后叙述改写：旧"KPC-31（D178Y+H272Y）+0.205
居案例相关等位最高档"废止（随机 LM head 产物），**tied 口径 KPC-31
−0.374、42.5 分位、rank 134/233**，KPC-3（仅 H272Y）tied −0.914（30.0 分位）
——KPC-31 仍高于 KPC-3，但已非"最高档"，ProSST 面板的"案例级判别"叙述随之废止；
D178Y 的组合背景效应以临床文献（KPC-31 为 CAZ-AVI 逃逸等位）与 dllr 证据线为准。
单点扫描与等位面板给出互补而非矛盾的证据，案例预警必须以"等位组合"为单位解读。

Boltz-2 结构侧同向：18/18 复合物 ipTM ≥0.91；D178Y 携带等位的亲和力 Δ
全为负（KPC-31：caz_avi −0.074 / mero −0.109），**但 KPC-3（H272Y）对照同量级
（−0.125/−0.112）——Δ 并非 D178Y 特异**。按既定口径只报"方向相容、特异性不足"，
且亲和力头对共价抑制剂 OOD，不对标实验绝对值。

### 3.3 与规则工具的 PK：规则工具赢

Kp ceftazidime/avibactam 格（ft03 测试人群 n=49，18R/31S）：

| 方法 | AUROC |
|---|---|
| presence logreg（规则工具） | **0.968** |
| presence rf | 0.978 |
| ft03 多任务头（3-seed 均值） | 0.912 |
| Δ(ft03 − presence logreg) | −0.056 [−0.129, 0.000] |

案例药格上规则工具全胜；五档微调整体严格翻盘 **0/39**（tier1 冻结头 0/5、
tier2 LoRA-600M 0/5、tier3 fullFT-300M 0/5、tier4 fullFT-600M 0/5、
tier5 多任务 0/19；as-executed 为 random 折 + ft03 genome_clonal 救援，
family 已于 2026-10-27、time 已于 2026-10-31 收齐——补跑方案 `docs/rerun_plan_2026-10-26.md`，**已验收（2026-10-31）：四切分 as-executed 收口**（random 0/39、genome_clonal 救援 0/19、family 0/8/2/6/23、time 6/1/0/21/11），见附录 B）。
G2 时代"frozen 嵌入反超"的 3 格在微调后全部失守。

### 3.4 trade-off 预警：微调头系统性高估

对携带排除等位的基因组，ft03 预测 CAZ-AVI R ∧ meropenem S 的比例：
**Kp 18.16%±2.42pp**（3-seed mean±std，s42-filtered/s43/s44、ddof=1，
n_carrier=334/折；逐 seed 0.1856/0.2036/0.1557，s42 为 joint 口径复算、非重训；
历史双 seed 值 17.96%±3.4pp 留档）；而同一折实测表型 **0/46**（Ec 0/19）。
表型侧全库 4,957 携带者中该模式仅 1 株（0.020%）。多任务头把两个耐药维度
**虚假绑定**了（图 `fig_rq5_tradeoff.png`）。临床含义直接：若按微调头的
trade-off 信号调整用药，会把碳青霉烯敏感误判窗口放大数百倍。

### 3.5 结构证据汇总

ESMFold2 单体 235 结构（plDDT 0.969）为 ProSST/下游提供输入；Boltz-2 复合物
18/18（§3.2）。结构线的定位是**机制解释与优先级排序的辅助证据**，
不是独立判别器（OOD + 非突变特异双重限制，如实标注）。

## 4. 讨论

**打分器层次在案例上分化**。序列 masked-marginal 路线（6B > 600M > ESM2）
在 DMS 金标准上单调有序；结构 token 路线（ProSST）在 tied 口径下 AUROC 0.709，
**居中偏上（>ESM2 0.706、<600M 0.734、<6B 0.758）**，不再是"最弱/接近随机"
——勘误 prosst_untied_head_2026-11-02：旧"接近随机（0.461）但面板有案例级
判别（KPC-31 最高档）"两段叙述均废止（随机 LM head 产物；tied 面板 KPC-31
仅 42.5 分位）。两条路线测的不是同一件事：前者测"单突变功能扰动"，后者测
"该等位在进化/结构空间中的异常度"。案例报告的写法应是**并列表述、不强行调和**。

**epistasis 是案例预警的第一教训**。D178Y 孤立打分不为有益、案例效应落在组合
等位 KPC-31（勘误 prosst_untied_head_2026-11-02：旧佐证"组合有益（KPC-31）"
所引 ProSST 面板 +0.205 已废止，tied 仅 42.5 分位——组合背景依赖的结论改以
临床文献与 dllr 证据线支撑），
任何单突变打分器都无法独立支撑案例结论；等位面板 + 组合注释是下限要求。

**规则工具的天花板比预期高**。presence 特征 + 逻辑回归在 17 个主表药格
AUROC 0.96–0.98，案例药格 0.968。pLM 监督微调在该任务上没有任何可辩护增量
（0/39 严格翻盘 + trade-off 高估），这与 G2 阴性（frozen 嵌入 0/17）一脉相承。

**局限**（如实清单）：BV-BRC 公开库 2024+ 为零，时间叙事只有回顾性边界，
前瞻表述仅对预训练 cutoff 早于边界的 ESM2 成立；ESMC 同源物可能在预训练集，
G3a Spearman 按上界解读；CAZ-AVI 案例格 n=49 小样本，不进微调主表；
ProSST 的 G3b CI 已统一 B=10,000 且改用 tied-LM-head 口径（勘误
prosst_untied_head_2026-11-02）；Boltz-2 亲和力头对共价/可水解底物 OOD；
G3b 的 WT-LR 基线与差值 CI 已补跑（2026-10-31，阴性：Δ=+0.021 [−0.140, 0.167]，ΔCI_lo≤0，仍不称完整预注册 PASS）；RQ5 为双 seed 辅助口径。

## 5. 结论

对"KPC Ω-loop 变异 × CAZ-AVI"这一临床场景，当前可辩护的决策链是：
**presence 规则检出 KPC → 等位注释定位组合（KPC-31 型 vs KPC-3 型分清）→
零样本功能排序（6B）做机制优先级参考 → 结构证据（ipTM + Δ 方向）辅助解释**。
pLM 的增量在零样本功能排序（6B 对 DMS 金标准 0.758、对 ESM2 显著反超），
监督微调与 trade-off 联合预测在本数据上**不增反减**——这一阴性结果与
阳性零样本结果同样值得写进报告。

## 附录 A：口径红线（引用不可越过）

1. D179Y 锚点：Ambler 179 ≡ 序列 178（+1 偏移已实证）；KPC-3 = KPC-2 + 仅 H272Y。
2. CAZ-AVI 严格 lab-only 口径 = **Ec 107 / Kp 260 基因组（均 <300）**，
   **设计内案例药，不进微调主表**；禁写旧"760 达标"与 "n=292/104" 口径
   （前者是行数/非 lab-only，后者无可核实定义，均已废止）。
3. BV-BRC 2024+ 为零：时间叙事只用回顾性边界；前瞻表述仅 ESM2。
4. Boltz-2：只报相对 Δ + ipTM，"方向相容、特异性不足"。
5. ESMC 官方榜单平庸（600M 0.405 < ESM2 0.414）是全局均值；6B 在本项目
   TEM-1 面板反超是实证——两处数字都真，分开标注。
6. D179Y/Ω-loop 等位全程剔除出监督训练（allelic red line）。
7. 阴性结果如实报告，不挑 seed、不改口径。

## 附录 B：统计口径备注

- 翻盘判据：ΔCI_lo > 0；presence 基线在 ft 测试人群重拟合；grouped paired
  bootstrap B=10,000（24 号脚本）；3-seed mean ± std。G4 as-executed：五档
  只跑 random 折（+ ft03 genome_clonal 救援 0/19），family 已于 2026-10-27、
  time 已于 2026-10-31 收齐
  （补跑方案 `docs/rerun_plan_2026-10-26.md`）——**已验收（2026-10-31）：四切分 as-executed 收口**（random 0/39、genome_clonal 救援 0/19、family 0/8/2/6/23、time 6/1/0/21/11）；TOST 为 3-seed、等价界 ±0.01（预注册 10-seed ±0.02）。
- G3a 指标为 Spearman ρ（非 AUROC）。
- ProSST G3b 行 CI：**已统一 B=10,000，正式口径 = tied LM head** →
  **0.709 [0.646, 0.770]**（`scripts/rv01_prosst_g3b_ci.py`，产物
  `results/g3b_kpc2/prosst_g3b_ci_B10000_tied.csv`；勘误
  prosst_untied_head_2026-11-02：旧值 0.461 [0.369, 0.551] 系 checkpoint 缺
  LM head 被 transformers 5.x 随机初始化，不可复现、废止，仅留审计痕迹）；
  B=1000 的旧补算 [0.371, 0.557] 照旧废止。
  另：预注册 G3b 要求的 WT-LR 基线与差值 CI **已补跑（2026-10-31，阴性**：
  6B vs WT-LR OOF 0.7372 Δ=+0.021 [−0.140, 0.167]，对 one-hot 两口径
  ΔCI_lo 亦 ≤0，`g3b_full_prereg_pass=False`），故**仍不称完整 PASS**
  （基线齐、判定不通过；见 rerun_plan §4 状态注记与 LOG 2026-10-31）。
  tied ProSST 行的位点分组 ΔCI（`g3b_wtlr_delta_ci_B10000_tied.csv`）：
  vs onehot_Ω-loop Δ=+0.106 [0.003, 0.213]（**ΔCI_lo>0，首次通过**）、
  vs known-decision Δ=+0.097 [−0.006, 0.206]、vs WT-LR Δ=−0.028
  [−0.137, 0.090]（两条 CI 跨 0——旧"显著劣于 one-hot 与 WT-LR"的
  ΔCI 全负结论废止）。
- RQ5 引用值 **18.16%±2.42pp**（3-seed，s42-filtered/s43/s44、ddof=1，
  n_carrier=334/折；`results/ft03/rq5_3seed/rq5_final_3seed.txt`）。历史口径：
  17.96%±3.4pp（s43/s44 双 seed，`results/ft03/rq5_final.txt` 留档）、
  17.7±2.4%（fleet）、18.0±2.4%（ddof=0）与 s42 fleet 行（989+933 误标）
  ——除双 seed 留档外均已废止。
