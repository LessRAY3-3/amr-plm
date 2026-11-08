# 阶段 7 案例报告数字卷宗（工作稿 2026-10-18）

> **2026-11-09 单组CI勘误（优先于下文历史计数）**：grouped-time六个单组测试行的CI不可估计；logreg/rf/xgb正/负/不确定/不可估计为1/3/7/2、1/2/8/2、1/0/10/2。其余33格有8格区间判定变化，旧“11格翻转”不再作为现行统计。点估计未改，日期纠错另行报告。[勘误与工件](single_group_ci_erratum_2026-11-09.md)。


所有数字原样摘自下列来源，不重算、不编造；补算项单独标注。缺数据源的写"缺"。

> **勘误 `prosst_untied_head_2026-11-02`（2026-11-02 更新）**：本卷宗全部
> ProSST 数字的**正式口径 = tied LM head 重算产物**（`*_tied` 系列，见
> `results/prosst_untied_erratum/erratum.md`）。旧 untied 值系 checkpoint 缺
> `cls.predictions.decoder.weight`、transformers 5.x 加载时随机初始化所致，
> **不可复现、已废止**，仅按卷宗惯例保留作审计痕迹。`results/zs_rescue_prosst/*`
> （zs_12/zs_12b）本就 tied，不受影响。

来源缩写：
- **LOG** = `experiments/LOG.md`（条目日期见各节）
- **v2** = `results/g3b_kpc2/g3b_auroc_summary_v2.csv`（本卷宗配套新表；原表
  `g3b_auroc_summary.csv` 15 行 + prosst-2048 4 行。**注（勘误
  prosst_untied_head_2026-11-02）**：v2/原表内 prosst 行仍是旧 untied 值、
  **未回写重算**（erratum §9.3，正式引用以 `prosst_g3b_ci_B10000_tied.csv`
  等新产物为准））
- **G3a csv** = `results/zero_shot_tem1_calibration/g3a_spearman_summary.csv`
- **tiers** = `experiments/g4_tiers_summary.md`
- **pd3** = `results/ft_paired_delta/paired_delta_ft03_vs_presence.csv`
- **wrapup** = `results/ft03/wrapup_vs_presence.csv`、`wrapup_rq5_*`、
  `s43|s44/joint_summary_random.csv`
- **dump** = `results/ft_paired_delta/presence_preds/`（本卷宗配套补产物，见 §6 说明）
- **panel** = `results/prosst_kpc_panel/scores.csv`（旧 untied 审计痕迹）；
  **正式口径 = `results/prosst_kpc_panel/scores_tied.csv`**（勘误
  prosst_untied_head_2026-11-02）
- **dedup95 / ANI99** = `results/dedup95_balanced/`、
  `data/processed/splits_dedup95_balanced/`、`results/dedup95/`、
  `data/processed/splits_dedup95_purged/`、`results/dedup95_time/`、
  `data/processed/splits_dedup95_purged_time/`、
  `data/processed/splits_genome_ani99_grouped/`、`results/genome_ani99_grouped/`、
  `data/processed/splits_genome_ani99_grouped_time/`、
  `results/genome_ani99_grouped_time/`、
  `data/processed/genome_ani99/genome99_cluster.tsv`
  （本卷宗不直接引用其数字；**去重敏感性收口注记（2026-10-28/30，最终
  策略）**：等位正式 random 敏感性 = **`dedup95_balanced`**（15 格配对
  logreg 0 显著正/7 显著负/8 不确定）；**全基因组最终口径 =
  `genome_ani99_grouped` ANI99 grouped bootstrap 零损失**（Mash 2.3 得
  219 簇、train/test 51017/12670/0 不变、purge 仅诊断 train 747/915；
  22 格配对 logreg 2/6/14、rf 0/1/21、xgb 4/1/17；**time 折同口径
  （零损失，57919/2745/3023 不变）**：39 OK 格 logreg 1/5/7、rf 2/2/9、
  xgb 2/1/10，对原 genome_id bootstrap 11 格显著性翻转）；time balanced
  不采用
  （原 time 队列继续）；**原 random 0/17 在两个口径下都不完全稳健、但
  ANI99 grouped 不支持"pLM 全面胜出"**；**不改原 time 折/门判与本卷宗
  既有数字**，详见 LOG 2026-10-28/30）。

---

## 1. G3a：TEM-1 ProteinGym 四 assay 零样本校准

**口径更正**：G3a 的指标是 **Spearman ρ**（masked-marginal ΔLLR vs
DMS_score），不是 AUROC（LOG 2026-10-15 条目、G3a csv 均为 spearman 列）。
下表按真实口径列出。

判定：**G3a_usability_PASS**（8/8 ΔCI 下界 > −0.02；`g3a_verdict.txt`）。
判定条件为 ESMC 相对 ESM2-650M 的可用性，6B 与 600M 两组 Δ 全部 PASS。

| assay | n | ESM2-650M ρ | ESMC-600M ρ | ESMC-6B ρ | Δ(6B−ESM2) 95% CI | 判定 |
|---|---|---|---|---|---|---|
| Deng_2012 | 4996 | 0.5276 | 0.5279 | **0.5497** | +0.0222 [+0.0101, +0.0342] | PASS |
| Firnberg_2014 | 4783 | 0.7361 | 0.7399 | **0.7563** | +0.0202 [+0.0089, +0.0320] | PASS |
| Jacquier_2013 | 989 | 0.7031 | 0.7068 | **0.7587** | +0.0557 [+0.0309, +0.0827] | PASS |
| Stiffler_2015 | 4996 | 0.7305 | 0.7365 | **0.7567** | +0.0262 [+0.0149, +0.0380] | PASS |

Δ(600M−ESM2) 亦全部 PASS（+0.0003/+0.0038/+0.0038/+0.0060，CI 见 G3a csv）。
全精度值（spearman_rho，原样）：

```
Deng_2012     esm2-650m 0.5275564234966891  esmc-600m 0.5278880190455151  esmc-6b 0.5497453764263376
              Δ(6b−esm2) 0.02218895292964851 CI [0.010112940655076346, 0.03419332152117799]
Firnberg_2014 esm2-650m 0.7361202374348089  esmc-600m 0.739883387582693   esmc-6b 0.7563429193838438
              Δ(6b−esm2) 0.02022268194903487 CI [0.008877801881840886, 0.032022546094541415]
Jacquier_2013 esm2-650m 0.703074033152993   esmc-600m 0.7068491258424499  esmc-6b 0.758742940363084
              Δ(6b−esm2) 0.05566890721009099 CI [0.030933685987782032, 0.08272886387684068]
Stiffler_2015 esm2-650m 0.7304984818223332  esmc-600m 0.7364701410936557  esmc-6b 0.7566948315242649
              Δ(6b−esm2) 0.02619634970193163 CI [0.014854077940487773, 0.037976130105697475]
```

contamination_note（G3a csv 原文）：ESM2 UniRef50 2021_04；ESMC 截止
~2024-12，TEM-1/KPC 同源物可能在预训练集，Spearman 按**上界**解读。

## 2. G3b：KPC-2 全扫描四打分器 AUROC（v2 新表）

n=5,567 单突变 / 37 beneficial（金标准同上；LOG 10-15：论文摘要称 40，
Fig.5B 37 unique）。标签口径：beneficial = raw 金标
`data/raw/kpc2/kpc2_directed_evolution.csv`（37 行，仅存 win4070；由
`scripts/10_kpc2_directed_evolution.py` 从
`data/raw/kpc2/41559_2025_2804_MOESM4_ESM.xlsx` 再生）的 mutant 集合
（与 `esmc-6b__kpc2_eval_detail.csv` 的 label 列同一定义）；processed
轨迹表已改名 `data/processed/kpc2_directed_evolution_trajectory.csv`
（76 行，`mutation` = 论文 Ambler、`position_precursor` = sequential）。

**Join**：prosst 逐行按 `mutant` 字符串（如 D178Y）与
`esmc-6b__kpc2_eval_detail.csv` join，**5567/5567 全中，0 丢失**；无需
sequential_pos+wt_aa+mut_aa 组合键（已核对组合键字段 0 冲突）。
tied 重算表 `prosst-2048__kpc2_full_scan_tied.csv` 与旧表**同一 mutant 集合、
同一行序**（勘误 prosst_untied_head_2026-11-02，join 口径不变）。

| model | baseline | auroc | 95% CI | n_total | n_beneficial |
|---|---|---|---|---|---|
| esm2-650m | masked_marginal_dllr | 0.7055 | [0.6118, 0.7930] | 5567 | 37 |
| esmc-600m | masked_marginal_dllr | 0.7344 | [0.6439, 0.8163] | 5567 | 37 |
| esmc-6b | masked_marginal_dllr | **0.7578** | [0.6690, 0.8374] | 5567 | 37 |
| **prosst-2048（正式=tied）** | masked_marginal_dllr | **0.7094** | **[0.6457, 0.7698]**（B=10,000，现行口径；勘误 prosst_untied_head_2026-11-02：旧 untied 值 **0.4606 [0.3688, 0.5512]** 系随机 LM head、不可复现、废止仅留审计） | 5567 | 37 |

共享基线（四模型行值相同，v2 中照抄）：onehot_omega_loop 0.6034、
onehot_known_decision 0.6121、random_expectation 0.5。

prosst-2048 行全精度（**现行口径 = tied**，
`results/g3b_kpc2/prosst_g3b_ci_B10000_tied.csv`，
B=10,000、seed=20261015、`zs_02_g3_stats.py::g3b_auroc` 同款全量索引 bootstrap）：

```
auroc,ci_lo,ci_hi
0.7094032549728753,0.6457000307118351,0.7698489409920171
```

旧 untied 值（**已废止、不可复现，保留作审计痕迹**；
`results/g3b_kpc2/prosst_g3b_ci_B10000.csv`，勘误 prosst_untied_head_2026-11-02——
该文件曾被 tied 值误覆盖后按本节全精度文本逐字节恢复，见 erratum §8）：

```
auroc,ci_lo,ci_hi
0.4605786618444846,0.3687596375489695,0.5512025732524953
```

**补算口径备忘**：v2 表 prosst 行 CI 曾为 B=**1000** 补算（[0.3714, 0.5570]），
2026-10-26 起**废止**；四行 CI 统一 **B=10,000**（producer
`scripts/rv01_prosst_g3b_ci.py`）；**ProSST 打分本身再经勘误
prosst_untied_head_2026-11-02**：旧 untied 随机 LM head 产物全部废止，正式=tied。
行键 `masked_marginal_dllr` 沿用原表
"打分器 dllr 行"语义，ProSST 实为结构 token ΔLLR（非序列 masked-marginal），
行名只为表格可并。另：预注册 G3b 判据含的 **WT-LR 基线与差值 CI 已补跑
（2026-10-31，阴性）**：WT-LR OOF AUROC 0.7372；6B（0.7578）vs WT-LR
Δ=**+0.0206 [−0.1404, 0.1672]**，对 onehot_Ω-loop / onehot_known-decision
两口径 ΔCI_lo 亦 ≤0，`g3b_full_prereg_pass=False`——G3b **仍不称完整预注册
PASS**（基线齐、判定不通过）。prosst 行的位点分组 ΔCI tied 重算
（`results/g3b_kpc2/g3b_wtlr_delta_ci_B10000_tied.csv`，ESM 三行与旧表逐值相同、
口径未变）：vs onehot_Ω-loop Δ=**+0.106 [0.003, 0.213]（ΔCI_lo>0，首次通过）**、
vs known-decision Δ=+0.097 [−0.006, 0.206]、vs WT-LR Δ=−0.028 [−0.137, 0.090]；
旧 untied 表（对 known-decision 与 WT-LR 两条 ΔCI 全负="显著劣于"）废止。

top-40 富集（位置报告）：esm2 1/40、600m 2/40、6b 3/40（原表）；
**prosst 0/40（本卷宗补算，未入 v2 表——任务未要求该行；tied 口径仍 0/40，
勘误不改变"无有益变异召回"结论）**。

### D178Y 在各打分器全扫中的位置

| 打分器 | D178Y dllr | 排名（降序，1=最高） |
|---|---|---|
| esm2-650m | −13.15625 | 缺（未逐行算，csv 可查） |
| esmc-600m | −10.3125 | 缺（同上） |
| esmc-6b | −11.03125 | 4840/5567（本卷宗补算） |
| **prosst-2048（正式=tied）** | **−1.346552** | **1800/5567**（`prosst-2048__kpc2_full_scan_tied.csv`；勘误 prosst_untied_head_2026-11-02：旧值 −0.766667、排名 5215/5567 系随机 LM head、废止——仍为负、仍低于中位，但"垫底"叙述不成立） |

LOG 10-17 原文（历史引文，untied 口径已由勘误 prosst_untied_head_2026-11-02
废止；tied 结论方向不变——"仍不认为单 D178Y 有益"，但排名 5215 为随机头伪值）：
"D178Y dllr=−0.767，排名 5215/5567（偏低侧）——ProSST 亦
不认为单 D178Y 有益"。

## 3. 微调总判（G4 经济学）+ RQ5

**五档 0/39**（tiers + LOG 2026-10-26 勘误合并口径）：
- tier1 frozen-600M+head **0/5**
- ft01（tier2 LoRA-600M）**0/5**
- ft02（tier3 fullFT-300M 单任务）**0/5**
- tier4 fullFT-600M **0/5**
- ft03（tier5 多任务序数头）**0/19**
- 合计 **0/39 严格翻盘**（判据：ΔCI_lo>0；presence 基线在 ft 测试人群
  重拟合 + grouped paired bootstrap B=10,000）。历史 "0/34"（漏计 tier3）与
  "0/29"（tier1/4 未收时）均废止。as-executed：五档跑 random 折（+ ft03
  genome_clonal 救援 0/19）；**family 折 2026-10-27 已收菜（见下）**；
  **time 折已收齐（2026-10-31：39 格 TOST 6/1/0/21/11——0 superior/6 equiv/1 inferior；配套 dedup95_purged_time 已完成）**——**已验收（2026-10-31）：四切分 as-executed 收口**（random 0/39、genome_clonal 救援 0/19、family 0/8/2/6/23、time 6/1/0/21/11；预注册 10-seed+TOST±0.02 vs as-executed 3-seed+TOST±0.01）；
  TOST = 3-seed、±0.01（预注册 10-seed、±0.02）。

**family 折（2026-10-27 收菜）**：39 格×3 模型分母齐，TOST（±0.01，
B=10,000，95%CI 保守口径）equiv 0 / inferior 8 / **superior 2** /
uncertain 6 / not_eval 23（`g4_tost_summary_family.csv` sha256
`0e5ac738…ca46de`）。两格 superior 均 E. coli ceftazidime、logreg、
n_test=275、3-seed：tier4 fullFT-600M Δ=**+0.183739** [0.112557, 0.256915]
（AUROC_ft 0.845093 / presence 0.661354）；ft03 multitask Δ=**+0.162610**
[0.084945, 0.239771]（0.823964 / 0.661354）。CI 全正，**真实 family 外推
正向证据**（非异常）；random 0/39 保留；**time 折已收齐（2026-10-31：39 格 TOST 6/1/0/21/11）**——
整体 random 全阴、
family 两格正向、time 0 superior/6 equiv/1 inferior，**已验收（2026-10-31）：四切分 as-executed 收口**（random 0/39、genome_clonal 救援 0/19、family 0/8/2/6/23、time 6/1/0/21/11）。

**RQ5（现行 3-seed 主口径）**：
- ft03 预测 CAZ-AVI R ∧ meropenem S，携带排除等位基因组中：
  **Kp 18.16%±2.42pp**（3-seed mean±std，s42-filtered/s43/s44、ddof=1，
  n_carrier=334/fold；producer `scripts/rv02b_rq5_3seed.py` →
  `results/ft03/rq5_3seed/rq5_final_3seed.txt`）。
- 逐 seed Kp：**s42-filtered 62/334 = 0.1856**、**s43 68/334 = 0.2036**、
  **s44 52/334 = 0.1557**（过滤后逐 seed Ec 989 / Kp 933）。
- 实测表型：**Kp 0/46**，Ec 0/19（三 seed 同源断言）。
- 结论：多任务头**系统性高估**该 trade-off 模式。
- **口径说明**：s42 joint 表双头重复行按 genome 实际物种过滤
  （3844→1922，丢错头 1922 行；s43/s44 不丢行），s42 为 **joint 口径复算、
  非重训**；s43/s44 与旧 summary 回归逐位一致。历史口径：
  17.96%±3.4pp（s43/s44 双 seed，`results/ft03/rq5_final.txt` **留档不覆盖**，
  降为敏感性参考）、17.7±2.4%（fleet）、18.0±2.4%（ddof=0）均已废止；
  `wrapup_rq5_per_seed.csv` 缺 s44 行（该表不作引用源）。

## 4. ProSST-2048 临床面板关键等位（正式口径 = `panel scores_tied.csv`；
旧 `scores.csv` untied 值系随机 LM head，勘误 prosst_untied_head_2026-11-02
废止、仅留审计）

| variant | prosst_score（tied） | 分位→排名（/233） | 旧 untied 值（废止） | 备注 |
|---|---|---|---|---|
| KPC-2（WT 基线） | 0.000000 | 49.8→117 | 0.000000 | 每变体 dllr 和分，WT 构造性基线 0（两代一致） |
| KPC-31（D178Y+H272Y） | **−0.374423** | 42.5→**134** | +0.205112（72.5/rank 64） | 旧"案例正向最高档"叙述**废止**：tied 仅居 42.5 分位；仍高于 KPC-3 |
| KPC-3（仅 H272Y） | **−0.914463** | 30.0→163 | −0.068571 | 旧"≈中性"不再成立；"KPC-3 非 D179Y 型"口径本体不受影响 |
| KPC-47 | +1.630694 | 73.8→61 | +0.059315 | 对照行（tied 后上移） |
| KPC-84 | **−3.251972** | **6.4→218** | +0.435463（87.1/rank 30） | 对照行：旧"面板最高档之一"翻转至低档 |
| KPC-110 | −5.490192 | 1.7→229 | −0.276592 | 对照行 |

（具名等位新旧对照全表见 `results/prosst_untied_erratum/recheck_summary.md`。）

面板总况（LOG 10-16）：233 ok / 2 error（KPC-197/KPC-260：构建序列解析
sub 数与 summary n_variants 不符，入 error 行不硬编；tied 重算同集合）。

## 5. Boltz-2 结构侧（来源：LOG 2026-10-15 条目；`results/boltz2_kpc_case/summary.csv` 在本 checkout **缺**——目录下仅 `msa/`，下述数字全部照抄 LOG，未从 csv 复核）

- 规模：9 对象 × 2 配体设置 = **18/18 完成**；ipTM 全表 0.9163–0.9656，
  **全部 ≥0.91** 高质量；seed=42 单种子固定；affinity 越低=预测结合越弱；
  Δ = 等位 − KPC-2。
- **WT（KPC-2）**：caz_avi（binder=ceftazidime）affinity **−1.7522**，
  ipTM **0.9291**；mero（binder=meropenem）affinity **−1.3935**，ipTM **0.9556**。
- D178Y 等位 Δ（caz_avi / mero）：
  - KPC-31（D178Y+H272Y）：**−0.0736 / −0.1093**
  - KPC-110（G42R+D178Y+H272Y）：**−0.1374 / −0.0823**
  - 两等位两设置 Δ 均为负（预测结合小幅变弱）。
- KPC-3 对照（仅 H272Y，非 D178Y）：**−0.1253 / −0.1117**——与 D178Y 双突变
  同量级，**预测 Δ 并非 D178Y 特异**。
- 其余排除等位 Δ：KPC-12 +0.1762/+0.0694；KPC-115 +0.0940/+0.2912；
  KPC-125(D178A+H272Y) −0.0715/−0.0925；KPC-166 −0.0477/+0.1539；
  KPC-46 +0.0294/+0.0379。
- OOD 声明：avibactam 共价抑制剂、CAZ/MEM 可水解 β-内酰胺，亲和力头训于
  非共价配体 → 只读 WT 相对 Δ + ipTM，不对标实验绝对值。

## 6. PK 表核心数：Kp ceftazidime/avibactam（零样本/多任务头 vs 规则工具基线）

**数据源说明（异常+补产物）**：`results/ft_paired_delta/presence_preds/`
在本 checkout **原本不存在**（`scripts/24_ft_paired_delta.py` 的
`--dump-preds` 未在原跑启用）。本卷宗用同一脚本、同一 labels/splits、
seeds 42/43/44 重新 dump 到该目录（out-dir 指向 /tmp，**未触碰任何现有
文件**）；复算的 57 行 auroc_ft/auroc_presence/delta_auroc 与现有
`paired_delta_ft03_vs_presence.csv` **逐位一致（max abs diff = 0.0）**。

Kp ceftazidime/avibactam，ft03 测试人群 n_test=49（18 R / 31 S）：

| 方法 | AUROC | 来源/口径 |
|---|---|---|
| **presence logreg**（规则工具基线；ft 测试人群重拟合，3-seed 预测均值） | **0.967741935483871** | dump `ft03_klebsiella-pneumoniae_ceftazidime-avibactam_logreg.csv` 逐基因组 preds 直接 `roc_auc_score`；与 pd3 对应行一致 |
| presence rf（同口径） | 0.9775985663082436 | dump rf 行 |
| presence xgb（同口径） | 0.9525089605734767 | dump xgb 行 |
| **ft03 多任务头**（3-seed 预测均值，同人群） | **0.9121863799283154** | pd3 logreg 行 auroc_ft（各 presence 行的 auroc_ft 相同） |
| ft03 逐 seed（s42/s43/s44） | 0.9373 / 0.9229 / 0.8441 | 由 `results/ft03/s*/preds_random.csv` 复算（本卷宗补算） |
| ft03 3-seed mean±std | 0.9014±0.0502（ddof=1） | wrapup_vs_presence.csv 原样 |
| Δ(ft03 − presence logreg) | −0.0556 [−0.1293, 0.0000] | pd3 logreg 行 |
| Δ(ft03 − best presence=rf) | −0.0654 [−0.1425, −0.0051] | pd3 rf 行；tiers 判"显著劣于基线" |
| **ProSST-2048** | **N/A** | ProSST 仅做变体级零样本打分，**无基因组级训练 preds、CAZ-AVI 格无头**——不能进该格 |

对照（Ec CAZ-AVI，案例药格，设计内不进微调主表）：ft03 AUROC=1.0
（n_test=19），presence logreg 0.8333，Δ=+0.1667 [0.0000, +0.3529]——
CI_lo=0 贴线，严格判定**不算翻盘**（LOG 10-16、tiers）。

## 7. 表型侧基率（LOG 2026-10-16 条目）

- 携带者基因组（排除等位口径）**4,957** 个中，CAZ-AVI R ∧ meropenem S
  仅 **1 株（0.020%）**。
- 两药齐测的携带者 n=354 中 0.282%（即该 1/354）。

## 8. 异常与缺项汇总

1. `results/ft_paired_delta/presence_preds/` 原缺 → 本卷宗以脚本 24
   `--dump-preds` 再生（57 文件；与现有 paired_delta 逐位一致）。
2. `results/boltz2_kpc_case/summary.csv` 在本 checkout **缺**（仅 `msa/`）；
   §5 数字全部照抄 LOG 10-15，未从 csv 复核。
3. `wrapup_rq5_per_seed.csv` 缺 s44 行（该表不作引用源）；RQ5 终口径已统一为
   **18.16%±2.42pp**（3-seed，`results/ft03/rq5_3seed/rq5_final_3seed.txt`），
   双 seed 17.96%±3.4pp 留档为敏感性参考、旧 17.7±2.4% / 18.0±2.4% 废止
   （详见 §3）。
4. G3a 任务描述写"ΔAUROC"，实际口径为 **ΔSpearman**（已在 §1 更正）。
5. v2 表 prosst 行 CI 的 B=1000 补算已废止；现行统一 **B=10,000**
   （`scripts/rv01_prosst_g3b_ci.py`，见 §2）。
6. prosst-2048 未加 top40_by_dllr_enrichment 行（任务未列该行；补算值
   0/40 见 §2）。
7. **勘误 `prosst_untied_head_2026-11-02`（本卷宗 2026-11-02 更新）**：全部
   untied ProSST 数字（G3b CI、D178Y 排名、面板分数、design_check、ΔCI、
   融合、triage ProSST 分位列）系随机 LM head 产物、不可复现、废止；正式口径
   = `*_tied` 重算产物（`prosst-2048__kpc2_full_scan_tied.csv`、
   `scores_tied.csv`、`prosst_g3b_ci_B10000_tied.csv`、
   `g3b_wtlr_delta_ci_B10000_tied.csv`、`scorer_fusion_tied.csv`、
   `demo_table_tied.csv`；对照表 `results/prosst_untied_erratum/
   recheck_summary.md`）。design_check 亦已由 m3 tied 重算收口
   （`results/prosst_design_check/scores_tied.csv`，sha
   `1c60ae3599fd24e8…`，sidecar 校验 OK，头 sha
   `42146fdf9793…` 与 m4 各 tied 产物逐字一致，`supersedes` 旧 `scores.csv`
   sha `49803c2b0062…` sidecar_matches true）：**S181T +0.764249/p97.4 →
   −1.168691**（tied 临床面板 25.8 分位/rank 174/233，低于 WT 锚 0、四变体
   最低）；W164Y −0.379262 → **+1.481731**（73.4 分位，现最高）；D175K
   +0.050263 → **−1.074951**（27.5 分位）；KPC-2（WT 锚）0 → 0。⇒
   **S181T 的 ProSST"有益"信号系随机头伪影**，旧"三线复核"降为两线＋文献
   无反证，G5「candidate, not validated」立场被**强化**；`g3b_auroc_summary_v2.csv`
   的 prosst 行仍未回写（旧值保持，引用侧以 tied 产物为准）。
