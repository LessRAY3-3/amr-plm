# 已知问题与口径备忘（2026-10-26 终审后；当日深夜随代码批交付更新）

> 两轮四域只读终审（6 个审查代理）后的剩余清单。2026-10-26 两轮修复：
> ① 文档/日志/科学口径（Batch A）已收口；② 代码与工程批（Batch B–F）
> **已交付并通过各自 scoped 测试**（queue / statistical guards / pipeline /
> analysis producers / RQ5 三 seed）。下文按"本轮已修 / 今晚补跑与外部待办 /
> 刻意的口径决定 / 测试覆盖备注"分列；"高危与中危已全部修复"这类全称表述
> **不再使用**——剩余项如实列。

## 本轮已修（Batch B–F，2026-10-26 交付，scoped 测试绿）

1. **队列/自动驾驶**（B）：worker2 与 queue_m3 共用互斥锁、autopilot 单实例锁、
   mkdir fallback 记 pid 并处理死锁；done-marker 仅在 expected artifact 非空时
   生成（skip 前同样验证）；merge glob 为空或五档 delta 缺失即非零退出，禁止
   ALL DONE/终版 harvest；FAIL 清除/恢复路径入脚本帮助；harvest 模板含 commit
   字段且 H1 保持顶部（`tests/test_queue_reliability.py`）。
2. **统计与训练红线**（C）：FT 排除表**默认开启**（`--exclude-alleles` 默认
   `data/processed/study_b_d179y_exclusion.csv`，仅显式 `--no-exclusion` 关闭并
   写 provenance）；`24` 号对每 cell/split 校验实际 seed 文件集合、输出
   `n_seeds`、缺 seed fail-closed；`16` 号 n<2 时 std=NaN 并记状态/n_seeds、
   bootstrap 记录有效重复数、ECE 检查概率范围；`25` 号 SAE **pooled family×latent
   BH 已替代跨家族 min-q**（全局计数待产物再生，见下）；ablation 漂移 >1e-3
   abort；`27` 号 inner join 分母 fail-closed（`tests/test_statistical_guards.py`）。
3. **数据链与代码正确性**（D）：`05` 号 tmp/claim 带 owner/pid、stale steal 不删
   新 claim；14/15 默认输出对齐 `audit_v3` 与 `data/processed/splits`；Ω-loop
   注释覆盖 fail/report 且不误伤 0-variant reference；**KPC-2 轨迹表改名
   `data/processed/kpc2_directed_evolution_trajectory.csv`**（raw 37 行金标
   `data/raw/kpc2/kpc2_directed_evolution.csv` 路径不变，manifest 更新留痕）；
   zs_01/02 默认 REPO 改 `__file__` 相对；`embed_02 --labels ''` 真禁用；
   `30` 任意 N/A cell 传播 `ungradable`（`tests/test_pipeline_reproducibility.py`）。
4. **CI、测试卫生与本地推送门**（E）：CI 钉 **biopython==1.88 + requests==2.34.2**
   （`test_08` 六条**真跑**）；pre-push 缺 `.venv-ci`/`.venv` 硬失败；
   `test_ci_hygiene` 补 importlib whitelist 反向校验与 rule-6 回归。
5. **不可复现 headline 的 producer 恢复**（F，部分完成）：
   - **cross-split producer**（`experiments/rebuild_cross_split_unified.py`）：
     **已独立复现 21 格合并与 4 个 Spearman**（合并/家族折/时间折/OOV——不是
     早前口径的 2 个），值与 LOG 2026-10-24「跨切分统一检验」条一致。
   - **8-seed producer**（`experiments/rebuild_seed_stability.py`）：**已复算
     10/10/9**（与 `family_seed_stability.md` 一致）；sidecar 已按"有就用"从
     win4070 取回（**未重跑**；seed8 CSV 双机 sha256 一致
     `84db46e6cd041f83ec77bda425c92db54af1d8de027529a6d359448a99f65f8a`），
     rebuild **exit 0** → **P0a 已收口**（`results/embed_baseline/
     seed_stability_rebuild.csv` + `.json`，24 cells，lost=Ec ertapenem-rf /
     gained=Ec ceftazidime-rf；见 runbook §2 与 LOG 2026-10-26 P0a 条目）。
   - **RQ5 三 seed**（`scripts/rv02b_rq5_3seed.py`）：**已完成**——18.16%±2.42pp
     为现行 3-seed 主口径（详见 LOG 2026-10-26 RQ5 条目）。
   - `tests/test_analysis_reproduction.py` 覆盖 rebuild producers 合成路径。
6. **kmer_baseline 38 列 schema 再生（2026-10-27，m4air）**：canonical 已切
   `results/kmer_baseline/metrics.csv` + `.json`（**132×38**，sha256 CSV
   `ec0a3933…06220` / JSON `27690eea…e51b1`）；旧 30 列完整保留
   `results/kmer_baseline_legacy30/`（132×30，未删除）。验证：split/species/
   drug/model 键集合一致、非数值列精确一致、旧数值字段 1e-6 内一致（唯一
   非浮点噪声差为 random Kp ceftazidime RF：auprc_mean 差 8.22e-08、
   auprc_std 差 1.37e-07）；全行 n_seeds=3 / seed_status=OK / provenance
   seeds 42,43,44 / n_boot=10000，`auroc_ci_n_boot_valid` **6296–10000**
   （有效重复透明记录，不得写全部 10000 有效）；
   `test_embed_baseline.py::test_presence_metrics_header_if_present`
   legacy skip → **真实 1 passed**，canonical 与 20 号可逐列拼接（结果文件由
   主 agent force-add；详见 LOG 2026-10-27 条目）。

## 今晚补跑 / 外部待办（未关闭；方案见 `docs/rerun_plan_2026-10-26.md`）

1. **P1：G4 family/time 五档补跑**（**family 已派发运行中；time 未启动**；
   数日完工）：24 号 10 个 fold keys、`experiments/g4_tost_fold.py`、
   `ft_queue_fold_lib.sh` + 四套 fold 队列（family/time × win4070/m3）已随
   commit **`4a7a9f9`** 入库推送（GitHub CI run **40353116635** 绿），两机
   fast-forward 后 family 队列 dry-run 通过（rc0、stderr 空），按 nohup 启动：
   win4070 `ft_queue_family.sh` **2026-10-26 23:54 CST**（queue PID 5070，
   当时 ft03_s42 PID 5098，输出 `results/ft03_family` 等独立树）、m3
   `ft_queue_m3_family.sh` **23:55 CST**（queue PID 27671，当时 tier1 Kp
   meropenem s42）——PID 仅为本次启动时点记录、非长期保证。两队列 inputs OK；
   g4_tost_fold QC = 39 cell×3 models，非 OK 不丢分母且不评 TOST。**time 折
   未启动、family 未完成**；39 格×折 fail-closed 验收保留；**收齐并验收前
   不得声称实验已完成或四切分已补齐**。G4 10-seed±0.02 预注册口径不在本轮
   扩大（runbook 只跑 family/time）。
2. **P0c：G3b WT-LR 基线 + 差值 CI**（需前置：代码今夜派、判定前需确认 WT-LR
   口径）：未执行前 G3b **不得称完整预注册 PASS**。
3. **SAE pooled-BH 全局显著计数**（**已迁 m3 缓存复用方案运行中，计数未出**）：
   代码已随 commit **`4a7a9f9`** 同步。win4070 三轮留证停止（G4 ft03 全程
   未受影响）：① 默认 device 4 路与 ft03 争 GPU 四档 CUDA OOM
   （`logs/sae_pooledbh_oom_20261026/`、`results/sae_pooledbh_oom_20261026/`）；
   ② CPU 单线程 4 路仅 4/24 核、约 2.5 min 优化停止
   （`logs/sae_pooledbh_cpu1_20261027/`、`results/sae_pooledbh_cpu1_partial_20261027/`）；
   ③ 4 路×4 线程约 30 min 各档仅 ~11–14%、主动停止去重
   （`logs/sae_pooledbh_win_cpu4_partial_20261027/`、
   `results/sae_pooledbh_win_cpu4_partial_20261027/`）。**现行（m3）**：四档
   weights+embedding 已传 m3（约 511 MB），`esmc600m_allele_L18.npz` sha256
   `cd96bb49…fb71d7b` 双机一致、其余输入 hash 一致、meta 均 layer18；利用
   `mutant_emb_tem1_L18.npz` / `mutant_emb_kpc2_L18.npz` **字典无关可复用**，
   先单跑 dict4096（PID 29160，12 线程）建共享缓存（约 1.5 min 到
   384/4997），driver PID 29219 **fail-closed** 检查
   `latent_annotations.csv`+两 cache 非空后复制到其余 3 档并以 4 线程/档
   并发（PID 均为时点记录、非长期保证）；输出 m3 `results/sae_pooledbh/<dict>`；
   **尚未完成，不得写 pooled 计数**。旧跨家族 min-q 计数（q=0.018 1 个
   边缘命中）降为历史。
4. **29 summary_full producer 仍阻塞**（不应盲派）：`summary_full.csv` 的
   group 列分组词表/成员自相矛盾（9HIV1/9INFA 被标 `enzyme_microbe`，与
   `zs_05_full_pgym.py` VIRAL_ORG 规则冲突；产物词表与代码词表不同）——
   须先取得**权威 assay→group 映射**（ProteinGym reference file + UniProt
   taxonomy 双源一致），**绝不猜分组**；在此之前**不能称已修**，29 分组结论
   不得引用。
5. **G2 rules 工具基线未跑**（不应盲派；外部实验）：RGI/AMRFinderPlus rules
   线无同切分评测；G2 判定（0/17 未过）是在 presence-logreg/rf/xgb +
   pooled_kmer 对照下成立的。需 CARD/RGI 生产环境 + drug-class 映射签核
   （runbook §8.2）。
6. **95% 近重复去重未执行**（不应盲派；waiver 之上的敏感性实验）：MMseqs2 95%
   linclust 从未跑；frozen splits 以未去重标签行冻结。补做只进新目录、不追溯
   改结论（runbook §8.1；去重单元口径待用户确认）。
7. **嵌套 ft01 结果树（`amr-plm/results/ft01/`，gitignored、未跟踪）**：
   疑似跑错 cwd 的残留树，可能是唯一实验产物——**保留不删**；待人工核对内容
   是否与 `results/ft01` / `results/ft_paired_delta` 重复后归档或删除。
8. **`12` 号全量 main() 需在装有 amrfinder+DB 的机器复跑一次交叉验证**
   （报告段已等价重生成）。
9. **文献年份口径**：KPC-2 定向进化集（Dabos et al.，doi:10.1038/s41559-025-
   02804-6）正式卷期年以出版社元数据为准（仓库证据指向 2025，历史文档见 2026
   写法）；不猜、引用带 DOI。
## 后续研究引子（非当前待办）

- **G5 S181T 体外表型**：当前无湿实验条件，**非当前待办**、不列入今晚/近期
  任务；仅留开放引子——**若未来有实验合作，可在同载体同宿主 WT 对照下评估
  KPC-2 S181T 的相关药物表型**（CAZ-AVI / ceftazidime / meropenem），详见
  `docs/rerun_plan_2026-10-26.md` §11「G5 S181T 后续研究引子（当前不执行）」。
  S181T 仅 `candidate, not validated`；G5 探索 GO 不变，validated/adopted
  不升级。

## 刻意的口径决定（非缺陷）

1. **Ω-loop 排除窗口 = sequential 163–182**（KPC +1 锚定口径的保守超集）：
   多剔不少剔、红线本体（D179Y）恒在窗内；跨家族偏移（TEM +2）使非 KPC
   家族窗内等位可能落在 Ambler Ω-loop 之外——已在 `docs/methodology.md`
   实现口径节声明。
2. **AUPRC 无正类时返回 NaN**（`16_kmer_baseline.py`，docstring 声明）；
   sklearn 返回 0.0——对表时注意。
3. **Boltz `affinity_median` 列**实为单次预测值（单 invocation 单值），
   非多样本中位数；结果已发布不改 schema，列语义以 LOG 对应条目为准。
4. **ESM3 `joint_dllr` 为双前向口径**（mut 背景 + WT 背景），与 zs_01
   单前向 masked-marginal 不可直接比（provenance 已注明）。
5. **G5 双轨结论（2026-10-26）**：**GO for exploratory hypothesis
   generation；NO-GO for validated/adopted design**——ESM3 生成线作为低成本
   探索工具正式保留（可入展望/后续候选生成）；S181T 仅 `candidate, not
   validated`，多模型打分不能替代实验。升级 validated 须同载体同宿主 WT
   对照、测序确认、CAZ-AVI/ceftazidime/meropenem MIC ≥3 次独立生物学重复
   + 预注册判定阈值（均未做，不虚构实验结果）。许可按
   `licenses/ESM3-open.LICENSE` 快照表述（非商用 + "ESM" 命名 + "Built with
   ESM" 标注；企业/商用另行签约，不作无限制商用断言）。
6. **time 机制脚本的 MWU 用 method="auto"**（ties 校正）：regenerate 后
   两个 p 值比历史 LOG 引用的 exact 版更显著（0.018→<0.001 等），方向
   一致、统计上更正确；LOG 历史条目保留原值作为时点记录。
7. **pairing 估计自 2026-10-26 起为 confirmed_laboratory 口径**（旧口径
   含预测行、上界虚高 5-10%）；历史门判（G1.5 GO）不受影响，记录于
   `data/README.md`。
8. **genome_clonal 正名 = MLST ST-clone split**（artifact key 不改）：不是
   40% identity 隔离；1,523 个 UNMAPPED 基因组按独立单例组（保守稀释）。
9. **主标签 = reported SIR**（`mic_policy=disabled`）：占位折点未参与最终
   标签，CLSI/EUCAST 从未签核版本、不引用版本号。
10. **KPC 轨迹表编号制**：`mutation` = 论文 Ambler（如 D179Y）、
   `position_precursor` = sequential（如 178）；raw 金标/site/wt 三件仅存
   win4070，manifest 旧行保留为权威（不在本机重算 raw 金标 hash）。

## 遗留小事（可不动）

- `experiments/time_mechanism_oov.py` §4 "R 等位 top" 第 6 位在
  `('OXA-181',10)`/`('SFO-1',10)` 间随 set 哈希序翻转——纯展示顺序，
  加一个排序键即可，无科学影响。

## 测试覆盖备注

**新增测试组（Batch B–F + P1 队列前置，均已绿）**：`test_queue_reliability.py`
（queue/autopilot shell 端到端，14 项）、`test_statistical_guards.py`（统计红线，
26 项）、`test_pipeline_reproducibility.py`（数据链，12 项）、
`test_analysis_reproduction.py`（rebuild producers，17 项）、
`test_rq5_three_seed.py`（RQ5 三 seed CLI，8 项）+ **fold 队列专项 45 项**。
完整门（2026-10-26，测试新增后）：ruff 通过、`.venv-ci` **433 passed / 7 skipped
/ 1 deselected**、`.venv` **438 passed / 2 skipped / 1 deselected**。

**仍无测试的关键脚本（完整清单，已剔除本轮补上覆盖的脚本）**：
03/04/05（数据获取，逻辑薄且已过抽查）、09_bldb_scrape（抓取，缓存可重建）、
17_v4_rejudgment（重判留痕）、`rv0x` 一次性图件/汇总（rv03/rv05/rv06/rv07；
rv01/rv02/rv02b 已有产物级校验）、`embed_02_genome_pool` 之外的
`embed_02_*` 变体（ablation/lofo/ctxm 池化脚本，被 embed_baseline 间接覆盖；
`embed_02_genome_pool` 已由 `test_pipeline_reproducibility` 直接覆盖）、
`embed_03_*` / `fusion_0*` / `zs_03/04/05` /
`zs_novel_allele_multimut` / `27_design_check_prosst` / `imipenem_era_fig.py` /
`family_mechanism_oov.py`（分析脚本，结果有 LOG 条目但无单测）。更系统的获取链
测试属未来加固。

**验证层级（勿夸大）**：`.venv-ci`（CI 一致性，biopython1.88+requests2.34.2，
test_08 真跑）/ `.venv`（全量，torch 2.14.1 真跑；ProSST smoke 因 biotite×NumPy2
ABI 显式 skip）/ `.venv-prosst`（numpy 1.26.4，ProSST smoke 真实 1 passed）。
