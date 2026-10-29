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
   BH 已替代跨家族 min-q**（全局计数已于 2026-10-27 再生，见上第 7 条）；
   ablation 漂移 >1e-3 abort；`27` 号 inner join 分母 fail-closed
   （`tests/test_statistical_guards.py`）。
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
7. **SAE pooled-BH 全局显著计数再生（2026-10-27，m3→m4air）**：四档完成并
   取回 m4，q_pooled 校验通过。全局显著 latent 唯一计数（`q_pooled<0.05`
   去重）：dict4096=**993**（per-family q 显著 test rows 5162）、
   dict32768=**3099**（14171）、dict1024_l1x5=**230**（1284）、
   dict1024_l1x15=**218**（1204）。产物 `results/sae_pooledbh/<dict>/
   latent_annotations.csv` + `latent_top_activating.csv`（+sha sidecar，
   共 16 文件，主 agent force-add；mutant caches 不入库）。**四档原 gate
   全未过的科学结论不变**——显著关联数量≠gate 通过、≠临床解释；旧跨家族
   min-q（q=0.018 1 个边缘命中）仅留历史（runbook §6、LOG 2026-10-27）。
8. **远端原始对照 / provenance JSON（2026-10-27 关闭）**：win4070/m3 恢复后，
   SAE 四档与 family 五档 delta 的**原始 metrics/preds 已取回并对照**、
   24 生成的 provenance JSON 已取回——本地复核条目（LOG 2026-10-27 本地
   复核）的"待恢复"边界**关闭**；SAE 显著计数与 family delta 行数/状态
   不变。39 格 family TOST 已出（见下 P1 项）；time 其后已启动（见 P1
   项 time 段）。
9. **95% 去重敏感性已收口（2026-10-28，m4air；最终策略）**：仓库内
   `third_party/mmseqs-18-8cc5c` 对 354 allele 聚 **74 个 95% 簇**
   （cluster sha `3f59a844…fdf4c5`）；审计：random **31 跨侧簇**、test
   genomes 携带共享簇 **1937/2701=71.71%**（**是"携带共享 95% 等位簇的
   基因组"，不是 71.71% 近重复基因组**）、genome_clonal 34 簇、time 20 簇、
   family 0 簇。**最终策略：`dedup95_balanced` = 正式 random 敏感性**——
   确定性 128 起点爬山优化，train/test/excluded=51017/12670/0 与 base 相同、
   test fraction 0.198942、train 覆盖 100%、共享簇=0、16 verified_split 通过；
   15 格可评估（3-seed、B=10,000）：logreg **0 显著正/7 显著负/8 不确定**
   （mean Δ −0.118098）、rf 3/3/9（−0.091563）、xgb 2/5/8（−0.104428），
   presence logreg 均值 0.751417 / embedding 0.633319。**结构限制**：73%
   开发行在一个 9540 基因组巨簇内，E. coli/Kp cefpodoxime、Kp CAZ-AVI
   test=0——**不能称全 17 格完整验证**。**`dedup95_purged`（16 格）与
   `dedup95_purged_time`（9 格）降为极端压力测试**，不再是引用主口径。
   **time balanced 不采用**（修复 excluded 不回流后仍 1839 test、Kp
   CAZ-AVI test=0、per-cell 巨偏差；仅诊断不入库），**原 time 队列继续**。
   **原 random 0/17 在 balanced 下也不是完全稳健，引用需谨慎**；**不改
   audit_v3/原四折/原门判**，原预注册历史不改（LOG 2026-10-28 三条）。

## 今晚补跑 / 外部待办（未关闭；方案见 `docs/rerun_plan_2026-10-26.md`）

1. **P1：G4 family/time 五档补跑**（**family 已完成并独立验证；time 双工
   运行中**）：**family 收口（2026-10-27）**——五档 delta + 原始 metrics +
   provenance **全 PASS**；**39 格×3 模型分母齐**；`g4_tost_summary_family.csv`
   （sha256 `0e5ac738…ca46de`）TOST ±0.01、B=10,000、95%CI 保守口径：
   equiv **0** / inferior **8** / superior **2** / uncertain **6** /
   not_eval **23**（16 evaluable / 23 not_evaluable）。两格 superior 均
   **E. coli ceftazidime、logreg、n_test=275、3-seed、CI 全正**——tier4
   fullFT-600M Δ=**+0.183739** [0.112557, 0.256915]（AUROC_ft 0.845093 /
   presence 0.661354）、ft03 multitask Δ=**+0.162610** [0.084945, 0.239771]
   （0.823964 / 0.661354）——**真实 family 外推正向证据，非异常**，不得
   淡化、不得写成 bug，也**不得外推成 family 全面翻盘**。行数：ft01/ft02/
   tier1/tier4 各 **15 行**（6 OK + 6 NO_DATA + 3 SCT）、ft03 **57 行**
   （24 OK + 27 SCT + 6 UNAVAILABLE_TRAIN）；远端原始 metrics/provenance
   **已取回并对照**。random 原 0/39 strict flip 保留；整体 **random 全阴、
   family 两格正向**，**不得称四切分完整验证**（time 收口前），**禁止把
   "所有切分都基线更强"写成结论**。结果由主 agent force-add（tier1/tier4
   delta+json+sha、五档 merged metrics/preds+sha、
   `g4_tost_summary_family.csv`+sha）。
   **time 启动（2026-10-27 20:32–20:33 CST）→ m3 双工切换（23:28 CST）**：
   两机同步 `a285af5`、time dry-run rc0/stderr 空——win4070 queue PID
   **17598**（首 job `ft03_time` s42 PID 17626）+ watcher PID **17799**
   （PPID 1，结束自动 merge 并用 24 算 ft01/02/03_time，日志
   `logs/ft_queue_time_{resume, watch}.log`、`logs/ft0{1,2,3}_time_delta.log`）
   ——**win 队列不变**。m3 实测串行负载 ~0.45（win4070 GPU=100%、
   4.45/8.19 GiB 不叠加）后切双工：新增 `experiments/ft_worker_m3_time.sh`
   （`aa8920a`）+ SKIP_JOBS 在飞交接（`331bdfc`）+ 异步 rc 原子 rename /
   fork 前 skip 竞态修复（`75e0be3`），双层门 483/488、CI run 40530654007
   绿、专项 27 tests、flake 加压 12/12；**只 kill 旧 parent 56489/旧
   watcher 56562**，在跑 s42（PID 56518，epoch 26/30）**未中断**，新
   worker PID **63007** SKIP_JOBS 精确排除该 s42、双路起 s43/s44（无重复
   训练），load ~0.45→~1.26——**尚无 wall-time 对比，不得宣称 1.4x**
   （1.4x 仅为历史 tier4 双工证据）。新 watcher PID **63529**（PPID 1）：
   等 s42 自然完成 → 核对 metrics 非空 → 补 done marker → 必要时重跑
   merge → 自动 24 计算 `ft_tier1_time`/`ft_tier4_time`。输入齐全、无其他
   训练并发、SAE 已完成；PID 时点记录。**time 五档仍未完成、不启动其他
   实验，无 time 实验结果**；39 格 time 总验收待两机五档 delta 收齐后由
   m4 执行 `experiments/g4_tost_fold.py --fold time`；time 目录/ckpt 独立、
   不覆盖 random/family。
   **time 净化敏感性已完成（2026-10-28，非待办）**：`dedup95_purged_time`
   （base=time，test 2745 行逐元素不变，train 57919→16241 行，共享簇=0；
   time 审计 20 跨侧簇、403/529=76.18% test genomes 携带共享簇）已实跑原/
   净化 presence、净化 embedding、净化 paired（3-seed、B=10,000）——**9 格
   可评估**：净化配对 logreg 3 显著正/5 显著负/1 不确定、rf 4/5/0、
   xgb 0/1/8（原 time 对照 logreg 1/1/11、rf 3/1/9、xgb 2/0/11，**正向格
   并非完全一致**）；presence logreg 绝对均值原 0.944335→净化 0.717021。
   **配套敏感性，不改 audit_v3/原 time 折/当前队列/原门判**；原 time 绝对
   指标需谨慎解释；后续原 time 收菜后只对代表性微调格做净化对照、不盲目
   全五档重跑；**family 两格 superior 不受影响**（LOG 2026-10-28
   dedup95_purged_time 条）。**time balanced 不采用**（修复 excluded 不
   回流后仍 1839 test、Kp CAZ-AVI test=0、per-cell 巨偏差，仅诊断不入库；
   见"本轮已修"第 9 条最终策略）。
2. **P0c：G3b WT-LR 基线 + 差值 CI**（需前置：代码今夜派、判定前需确认 WT-LR
   口径）：未执行前 G3b **不得称完整预注册 PASS**。
3. **29 summary_full producer 仍阻塞**（不应盲派）：`summary_full.csv` 的
   group 列分组词表/成员自相矛盾（9HIV1/9INFA 被标 `enzyme_microbe`，与
   `zs_05_full_pgym.py` VIRAL_ORG 规则冲突；产物词表与代码词表不同）——
   须先取得**权威 assay→group 映射**（ProteinGym reference file + UniProt
   taxonomy 双源一致），**绝不猜分组**；在此之前**不能称已修**，29 分组结论
   不得引用。
4. **G2 rules 工具基线未跑**（不应盲派；外部实验）：RGI/AMRFinderPlus rules
   线无同切分评测；G2 判定（0/17 未过）是在 presence-logreg/rf/xgb +
   pooled_kmer 对照下成立的。需 CARD/RGI 生产环境 + drug-class 映射签核
   （runbook §8.2）。
5. **嵌套 ft01 结果树（`amr-plm/results/ft01/`，gitignored、未跟踪）**：
   疑似跑错 cwd 的残留树，可能是唯一实验产物——**保留不删**；待人工核对内容
   是否与 `results/ft01` / `results/ft_paired_delta` 重复后归档或删除。
6. **`12` 号全量 main() 需在装有 amrfinder+DB 的机器复跑一次交叉验证**
   （报告段已等价重生成）。
7. **文献年份口径**：KPC-2 定向进化集（Dabos et al.，doi:10.1038/s41559-025-
   02804-6）正式卷期年以出版社元数据为准（仓库证据指向 2025，历史文档见 2026
   写法）；不猜、引用带 DOI。
8. **全基因组最小损失去重：下载完成，预检已修，聚类待远端恢复后续跑
   （2026-10-29）**：等位簇 dedup95/balanced/purged 只作敏感性/压力测试
   （有巨簇与覆盖损失；**共享 95% 等位 ≠ 全基因组近重复**，74 个等位簇
   不能当全基因组重复）。更严谨最小损失方案 = **`genome_dedup95_purged`**
   （runbook §8.1c）。**下载完成**：win4070
   `logs/genome_dedup95_download.log` 于 **2026-10-29 02:24:43 CST** 记录
   `DONE: ok=13502 failed=0 skipped=0 elapsed=372.2 min`——**fna=13,502**、
   约 **67 GiB**；manifest **22,866** latest-ok 为**原始下载超集**，
   **labels 13,502 = 工作集**（预检按 labels 子集验收、manifest 超集允许、
   missing none）。**预检两次 fail-closed 均非数据缺失、已修**：① 误要求
   manifest unique-ok=13502 → 改 labels 子集验收（**`63a2db0`**）；
   ② manifest/fna IDs 未排序 → 显式 C sort（**`a5f26a7`**）。
   `15_make_splits.py` 新分支 `genome_dedup95_purged`（member/rep 即
   genome_id、base test/excluded 逐元素不变、最小 purge、fail-closed、
   与等位口径 `dedup95_purged` 不可混用）。**全基因组聚类尚未启动——
   不得写成已完成**。**当前 m4 无法连接 m3/win4070，不能远程续跑**；
   本机代码/测试已收尾。**远端恢复后按序**：`git pull --ff-only origin
   main` → `bash experiments/genome_dedup95_prepare.sh --dry-run`（先确认
   labels=fna=13502、manifest 超集允许、missing none）→
   `nice -n 10 bash experiments/genome_dedup95_prepare.sh --with-split`；
   之后审实际 purge 比例，比例合理才跑 presence/embedding 对照。
   CI/pre-push 提交状态由主 agent 处理——**不得声称 `a5f26a7` 已推送**。
   time 队列已知时点记录（**2026-10-29 06:40**：win4070 23/33、m3 16/30
   jobs，**非当前实时**）。family/time 队列继续；等位敏感性保留但不作
   全基因组结论（LOG 2026-10-28/29）。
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
