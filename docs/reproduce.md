# Reproduction Guide（复现文档）

> 目标：从干净机器到全部 headline 数字的最短路径。脚本按阶段编号，
> 全部 CLI 自带 --help；每个产物带 sha256 sidecar（`results/**.sha256`）。

## 0. 环境与权重

- Python 3.12 + conda env `amr`；依赖链见 `docs/setup_m4air.md` /
  `docs/setup_m3max.md` / `docs/setup_win4070.md`（三机分工：m4air 编排 /
  m3max CPU+MPS / win4070 CUDA）。
- 模型权重（biohub，MIT）：ESMC-300M/600M/6B、ESMFold2 → HuggingFace
  `biohub/*`；ProSST-2048（snapshot `e94ffee7`）；ESM3-open（`biohub/esm3-sm-open-v1`）。
  许可快照在 `licenses/`。
- 自检：`python scripts/<n>.py --help` + 双层测试门（见 §5）。

## 1. 数据（约 1 天，m3max 为主）

1. BV-BRC AST 下载与清洗 → `scripts/11_*`–`13_*`（审计链见 `docs/literature_audit.md`）
2. AMRFinderPlus calling → `scripts/15_*`（102,625 行变异表）
3. MLST 克隆 → `scripts/18_*`；标签协调 + 排除表 → `scripts/14_*`
4. frozen splits（四级，contract 校验）→ `data/processed/splits/`（已入库，
   校验和契约在 `*.json`）
5. DMS/面板三件套（ProteinGym/BLDB/KPC 定向进化）→ `data/raw/proteingym*` +
   `scripts/13_clinical_variant_panel.py`

原始文件不入库（`data/raw/sha256sums.txt` force-add）；splits 四件套入库。

## 2. 研究 A（菌株级）

```bash
# presence 基线（random+clonal+family+time 四切分）
python scripts/16_kmer_baseline.py --feature-mode presence --splits random,genome_clonal,family,time
# 嵌入 vs presence paired delta（含 family/time 折）
python scripts/21_g2_paired_delta.py --splits random,genome_clonal,family,time
```

## 3. 研究 B（变异功能级）

```bash
# 零样本打分（四打分器；G3a TEM-1 / G3b KPC-2 全扫）
python scripts/zs_01_masked_marginal.py            # ESMC/ESM2
python scripts/23_prosst_score.py                  # ProSST-2048（+ --scan-kpc2）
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
python scripts/23_prosst_score.py            # ProSST 面板打分
```

## 5. 质量门（任何 push 前）

```bash
.venv-ci/bin/ruff check scripts experiments tests
.venv-ci/bin/pytest -q -m "not slow"     # CI 一致性层
.venv/bin/pytest -q -m "not slow"        # 全量层
```

CI（GitHub Actions）同跑两层；~260 测试，slow marker 已注册。

## 6. 关键产物索引

| 结果 | 路径 |
|---|---|
| G4 五档终版总表 | `experiments/g4_tiers_summary.md` |
| 微调逐格判定 | `results/ft_paired_delta/paired_delta_*_vs_presence.csv` |
| 全库零样本 | `results/zero_shot_full_pgym/summary_full.csv` + `summary_6b_merged.csv` |
| 家族折深挖 | `results/embed_baseline/`（family/time/LOFO/消融/机制） |
| 案例卷宗 | `docs/case_report_numbers.md` |
| 实验日志 | `experiments/LOG.md`（newest-first，机器署名） |
