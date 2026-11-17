# Reproduction Guide（复现文档）

## 2026-11-18 专用环境版本快照核对

本机未跟踪的`requirements-prosst-m4.lock.txt`有68个精确版本条目，逐项与
`.venv-prosst`的包metadata比对全部一致，无缺失、额外包或规范化名称重复。
实际平台为macOS 27.0.1 arm64、Python 3.12.14，与文件注释一致。
68个distribution均未声明direct_url metadata；这不证明下载源、wheel身份或供应链完整。

这是当前安装版本盘点，没有导入重依赖、执行模型、安装依赖或在新环境重建。
版本文件不包含wheel哈希；外部源码checkout、模型权重及缓存是另行核查的对象。
文件注释中的历史smoke通过不升级成本轮实测，专用smoke本轮仍未复跑。
因此该文件继续作为本地版本快照保留，不能称为已验证的跨平台或干净安装锁文件。
本地回执：`results/dedicated_environment_lock_review_20261118/receipt.json`及
`origin_metadata_summary.json`；快照SHA为
`b555f3d6b70065c6baa2642bb9c8f52245ec59644469201bd0c2a6aaf686c54f`。

> 本页保留历史运行入口；各阶段现行范围以日期更正和对应回执为准。
> 尚未完成从干净依赖安装到全部现行结果的端到端复现认证。
> GitHub 仅包含已审阅并跟踪的文件，多数 results、权重、原始数据及部分派生输入在本地。
> 本地路径或 SHA 不代表文件已发布，也不代表每份产物都有独立 sidecar。

2026-11-18 的 CI 修复已在隔离 Git 源码副本上通过双环境非 slow 检查，
但复用了本机依赖环境；这不验证本页全部命令、历史模型环境或科学结论。
现行研究范围见[后续执行方案](next_execution_plan_2026-11-15.md)，
待提交文件的处理原则见[提交边界核查](workspace_submission_review_2026-11-18.md)。

## 2026-11-18 已发布命令入口的静态范围

对提交`12bee0b`的本页、README及FT03汇总图说明，检查shell代码围栏内明确的
Python/bash/sh脚本入口：21次引用、18个不同入口均已跟踪，无本地独有或缺失入口。
其中3次命令含占位符/可选参数模板标记，不能原样视为可运行命令。
本次没有执行这些命令，也未认证参数、传递导入、数据依赖或历史模型流程。
行内文字、无脚本路径的命令不在本次扫描范围；结果不等于全部复现依赖已发布。
来源快照及本地回执在`results/published_entrypoints_review_20261118/`。

## 0. 环境与权重

- Python 3.12 + conda env `amr`；依赖链见 `docs/setup_m4air.md` /
  `docs/setup_m3max.md` / `docs/setup_win4070.md`（三机分工：m4air 编排 /
  m3max CPU+MPS / win4070 CUDA）。
- 模型权重（biohub，MIT）：ESMC-300M/600M/6B、ESMFold2 → HuggingFace
  `biohub/*`；ProSST-2048（snapshot `e94ffee7`）；ESM3-open（HuggingFace
  **`EvolutionaryScale/esm3-sm-open-v1`**，非商用许可）。
  许可快照在 `licenses/`。
- **ProSST-2048 复现硬要求（勘误 `prosst_untied_head_2026-11-02`）**：该
  checkpoint **不含** `cls.predictions.decoder.weight`，transformers **5.x** 会把
  LM 头**随机初始化**（4.x 会自动应用声明的 tie）——任何 ProSST 打分都必须走
  `scripts/23_prosst_score.py` 的显式 tie 路径（默认 **fail-closed**：检测到未
  tie 的随机头且未传 `--allow-untied-head` 即拒绝打分，退码 2/3），并在
  provenance 记录头 sha。tied 头 sha 恒为
  `42146fdf979351985c7f111b6d546b871e46b2f783f91aac8f91c7e3c1482b72`
  （= word-embedding 权重 sha），5.20.0 与 4.57.6 两代环境收敛到同一 sha 与同一
  探针 ΔLLR。自检：`python scripts/23_prosst_score.py --self-check-head`。
  引用 ProSST 数字一律用 `*_tied` 产物（`results/prosst_untied_erratum/erratum.md`）。
- 自检：`python scripts/<n>.py --help` + 双层测试门（见 §5）。

## 1. 数据（约 1 天，m3max 为主）

1. BV-BRC AST 下载与清洗 → `scripts/03_bvbrc_pull.py`（388,106 行；
   来源三级分类 `scripts/amr_contract.py`）
2. 组装下载 + AMRFinderPlus calling → `scripts/04_download_assemblies.py` +
   `scripts/05_amrfinder_call.py`（102,625 行变异表）
3. Ambler 编号映射 → `scripts/08_ambler_map.py`；BLDB 抓取 →
   `scripts/09_bldb_scrape.py`
4. DMS/面板：KPC-2 定向进化 → `scripts/10_kpc2_directed_evolution.py`；
   CTX-M-14 DMS → `scripts/11_ctxm14_dms.py`；染色体 catalog →
   `scripts/12_chromosomal_task.py`；临床变异面板 →
   `scripts/13_clinical_variant_panel.py`
5. 标签构建（v4：confirmed-only genome × drug → `data/processed/audit_v3/`）+
   D179Y/Ω-loop 排除表 → `scripts/14_build_labels.py`；v4 重判 →
   `scripts/17_v4_rejudgment.py`
6. MLST 克隆 → `scripts/18_fetch_mlst.py`；克隆 QC → `scripts/19_clone_qc.py`
7. frozen splits（四级，contract 校验）→ `scripts/15_make_splits.py` →
   `data/processed/splits/`（已入库，校验和契约在 `*.json`）
8. ProteinGym 归一化（TEM-1 + 扩面 8 集）→ `scripts/zs_01_masked_marginal.py`
   / `zs_03_ext_zero_shot.py`（raw 溯源 `data/raw/proteingym*`）

原始文件不入库（`data/raw/sha256sums.txt` force-add）；splits 四件套入库。

## 2. 研究 A（菌株级）

```bash
# presence 基线（random+clonal+family+time 四切分）
python scripts/16_kmer_baseline.py --feature-mode presence --splits random,genome_clonal,family,time
# 嵌入 vs presence paired delta（含 family/time 折）
python scripts/21_g2_paired_delta.py --splits random,genome_clonal,family,time
```

## 3. 历史模型实验入口

以下历史块混合了零样本基准、G4监督适配和其它探索入口。**G4五档的监督对象是
菌株药敏标签，不是独立的变异功能实验真值**；不能因旧标题或目录位置把两者合并。
旧队列入口的存在不表示适用于当前纠错输入，现行采用范围须依对应日期的验收回执。

```bash
# 零样本打分（四打分器；G3a TEM-1 / G3b KPC-2 全扫）
python scripts/zs_01_masked_marginal.py            # ESMC/ESM2
python scripts/23_prosst_score.py                  # ProSST-2048（+ --scan-kpc2；默认显式 tie LM 头、未 tie 即 fail-closed 拒绝打分）
# 全库扫描（189 assay 三模型）
python scripts/zs_05_full_pgym.py all --model esmc-600m
python scripts/zs_05_full_pgym.py score --model esmc-6b --device mps   # 6B 需 ≥13GB 显存
# 微调五档（队列驱动，marker 断点续传）
bash experiments/ft_queue.sh        # win4070：ft03 + ft01 + ft02
bash experiments/ft_queue_m3.sh     # m3max：tier1 + tier4（worker2 双工版见 ft_worker2.sh）
# 严格判定（presence 重拟合 + grouped paired bootstrap B=10,000）
python scripts/24_ft_paired_delta.py --family {ft01,ft02,ft03,ft_tier1,ft_tier4,ft03_clonal} [--splits genome_clonal]
python scripts/28_g4_tost.py        # TOST 等价检验
# SAE / ESM3 / 分诊工具
python scripts/25_sae.py {extract,train,analyze}
python scripts/26_esm3_design.py
python scripts/30_triage_recipe.py --calls <amrfinder.csv> --model best
```

## 4. 结构线

```bash
python scripts/22_structures_kpc_panel.py    # ESMFold2 ×235（m3max MPS）
python scripts/21_boltz_kpc_case.py          # Boltz-2 复合物 18/18
python scripts/23_prosst_score.py            # ProSST 面板打分（tied LM head，勘误 2026-11-02）
python scripts/27_design_check_prosst.py --phase score --out-suffix _tied --legacy-token-cache \
    --supersedes results/prosst_design_check/scores.csv   # G5 design_check（m3max；已回传收口）
```

**主图重制**（`figures/` 全部五图；`fig_s181t` / `fig_g3b_scorers` /
`fig_kpc2_scan_d178y` 三张的 ProSST 数据源**只读 `*_tied` 产物**，勘误
`prosst_untied_head_2026-11-02`；`fig_g3b_scorers` 与 `fig_kpc2_scan_d178y`
在 2026-11-02 前**没有生成器**，现由 `rv05_figures.py` 承接，图注附新旧 sha）：

```bash
.venv/bin/python scripts/rv05_figures.py                 # 全部五图
.venv/bin/python scripts/rv05_figures.py --figs fig_s181t fig_g3b_scorers \
    fig_kpc2_scan_d178y                                  # 只重制三张 ProSST 相关图
```

## 5. 质量门（任何 push 前）

```bash
.venv-ci/bin/ruff check scripts experiments tests
.venv-ci/bin/pytest -q -m "not slow"     # 第 1 层：CI 一致性（轻量钉版、无 torch）
.venv/bin/pytest -q -m "not slow"        # 第 2 层：全量套件真实覆盖
```

**两层是本地 pre-push 门**（m4 的 `git/hooks/pre-push` 自动双层拦截；m3/win4070
push 前手动跑同样命令）。**GitHub Actions CI 只跑一层**：ruff + `pytest -m
"not slow"`（钉版轻依赖含 biopython==1.88 / requests==2.34.2，`test_08` 6 条
真跑；无 torch）——CI 绿 ≠ 本地全层绿，反向亦然。测试数量随源码、依赖和本地产物变化；slow marker 已注册。
本地第 2 层 `.venv` 已装 torch 2.14.1（torch 测试真跑）；ProSST smoke 因
biotite 与 NumPy2 ABI 冲突在主套件**显式 skip**，需在 `.venv-prosst`
（numpy 1.26.4）跑同一测试验证（历史记录为 1 passed；11月18日本轮未复跑）——**三层验证口径**
（`.venv-ci` / `.venv` / `.venv-prosst`），单层不作全量宣称。

### 选择性提交后的源码隔离检查

先逐项审阅并创建本地提交，再检查该提交：

```bash
.venv-ci/bin/python scripts/check_committed_source.py --ref HEAD --out results/committed_source_check_NEW
```

工具先将ref解析为固定commit，在临时Git副本中运行轻环境ruff、轻环境非slow测试、
开发环境非slow测试；复用仓库的两套依赖环境，源码取自该commit。工作树中的暂存、
未暂存、未跟踪文件及被忽略的本地产物不会带入副本。它不会重装依赖，因此专用环境、
慢测试和科学结果验收仍需各自记录。

输出目录必须是新路径。`receipt.json`保存commit、每项命令、退出码和日志SHA；
首项失败后停止后续检查，失败日志保留，临时副本清理。执行期间的新提交不改变已解析的身份，
推送前应核对回执commit与待推源码。工具不修改原仓库index、已有hook或远端，也不执行push。
GitHub CI仍须在推送后单独确认。

## 6. 历史产物索引（当前采用范围须另核）

| 结果 | 路径 |
|---|---|
| G4 五档历史总表 | `experiments/g4_tiers_summary.md` |
| 微调逐格判定 | `results/ft_paired_delta/paired_delta_*_vs_presence.csv` |
| RQ5 历史三 seed 口径 | `results/ft03/rq5_3seed/rq5_final_3seed.txt`（历史双 seed `results/ft03/rq5_final.txt`） |
| 2026-10-26 补跑/补证 runbook | `docs/rerun_plan_2026-10-26.md` |
| 全库零样本 | `results/zero_shot_full_pgym/summary_full.csv` + `summary_6b_merged.csv` |
| 家族折深挖 | `results/embed_baseline/`（family/time/LOFO/消融/机制） |
| 案例卷宗 | `docs/case_report_numbers.md` |
| ProSST tied 口径产物与勘误 | `results/prosst_untied_erratum/erratum.md`（唯一事实源）；tied 产物 `results/g3b_kpc2/prosst-2048__kpc2_full_scan_tied.csv`、`results/prosst_kpc_panel/scores_tied.csv`、`results/g3b_kpc2/prosst_g3b_ci_B10000_tied.csv`、`results/g3b_kpc2/g3b_wtlr_delta_ci_B10000_tied.csv`、`results/g3b_kpc2/scorer_fusion_tied.csv`、`results/novel_allele_triage/demo_table_tied.csv`（旧同名文件仅为审计留档，禁止引用） |
| 实验日志 | `experiments/LOG.md`（newest-first，机器署名） |
