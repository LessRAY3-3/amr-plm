# structures_kpc_panel — ESMFold2 批量结构终态报告

- 日期：2026-10-16（m3，M3 Max / MPS bf16）
- 脚本：`scripts/22_structures_kpc_panel.py`（面板构建 + ESMFold2 折叠）、
  `scripts/23_prosst_score.py --check`（下游 ProSST 依赖自查）
- 输入：`data/processed/clinical_variant_panel.csv`（KPC 范围、numbering 锚点与
  quarantine 规则见 script 22 docstring）
- 状态：**计算已收官**（无 pending/failed；折叠进程已退出）

## summary.csv 终态

| 指标 | 值 |
| --- | --- |
| constructs 总数（summary 行数） | 239 |
| `status=ok`（有 PDB 落盘） | **235** |
| `status=quarantined` | 4 |
| `status=pending` / `failed` | 0 / 0 |
| 磁盘 PDB 文件数 | 235（`ls *.pdb` 核对一致） |
| plDDT（per-construct `plddt_mean`）**中位数** | **0.9685** |
| plDDT mean / min / max（n=235） | 0.9619 / 0.8947 / 0.9732 |
| seq_len 范围（ok） | 280–312 aa |
| 每 construct 突变数范围（ok） | 0–5（0 = WT 基线 KPC-2） |

重算方式：`pandas.read_csv('summary.csv')` + `status.value_counts()` +
`plddt_mean.median()`（m3 conda `amr` 环境）。

### 4 个 quarantined constructs（summary 级，均无 PDB）

均为**面板构建期**排除，非折叠失败：

- `KPC-2_KPC-3` — `dedup_duplicate`（与 KPC-33 序列完全相同；KPC-3 实为
  KPC-2+H272Y，面板内已有等价 construct）
- `KPC-2__C-ter_292VNGQQ296_deleted` — `wt_assert_failed`（BLDB C 端删除注释，
  seq_pos=291 ref=NGQ expected=VNGQQ，锚点断言失败）
- `KPC-2__E276A` / `KPC-2__E276D` — `wt_assert_failed`（BLDB 注释
  seq_pos=275 ref=A expected=E，锚点断言失败）

## quarantine.csv（注释级，构建期）

55 行 / 44 个 unique variant 标签；原因分布：

| reason | 行数 | 含义 |
| --- | --- | --- |
| `ambler_indel_anchor_unreliable` | 47 | Ambler indel 锚点不可被 08 锚点（seq=Ambler−1）可靠换算（NCBI-vs-Hobson 经验偏移 −1..−4）；不应用、不做分段偏移硬编码 |
| `cross_check_wt_assert_failed` | 4 | Hobson 交叉校验 WT 断言失败；construct 仍以 NCBI protein diff（ground truth）构建 |
| `wt_assert_failed` | 3 | BLDB 单行注释锚点断言失败，整个 construct 隔离 |
| `dedup_duplicate` | 1 | KPC-2_KPC-3 ≡ KPC-33 |

注：注释级 quarantine ≠ construct 级。44 个标签中 22 个（如 KPC-117、KPC-51、
KPC-64…）仍有其它可应用注释，construct 正常折叠出 PDB；只有上面 4 个
construct 在 summary 中标记 `quarantined`。

## foldseek 可用性结论

- `which foldseek`：**不在 PATH**（m3 conda `amr` 环境与系统均无）。
- `python scripts/23_prosst_score.py --check` 自查：`foldseek: blocked:foldseek_missing`，
  `score_ready: false`（结构侧 235 个 PDB 已就绪，仅缺 foldseek 二进制）。
- 安装建议（**未执行**，待批准后手动安装）：

  ```bash
  ~/miniforge3/bin/conda install -n amr -c bioconda -c conda-forge foldseek -y
  ```

- ProSST-2048 权重**已缓存**：`~/.cache/huggingface/hub/models--AI4Protein--ProSST-2048/snapshots/e94ffee7846d7f55c1bf5efa8ec7372a336ac4b8`
  （447M；m3 无直连 huggingface.co 路由，权重由 m4air 预拉入 HF cache）。
  许可证落档：`licenses/AI4Protein-ProSST-2048.LICENSE`。
- 下一步（装好 foldseek 后）：`python scripts/23_prosst_score.py --structures results/structures_kpc_panel`。

## 产物入库

- 已入库（commit `105fe12` / `968583e`）：`scripts/22_structures_kpc_panel.py`、
  `scripts/23_prosst_score.py`、`tests/test_structures_kpc_panel.py`、
  `licenses/AI4Protein-ProSST-2048.LICENSE`、LOG 条目。
- 本报告与 `summary.csv`（239 行 + 表头，23.8 KB；`results/` 整体 gitignore，
  force-add）随收官 commit 入库。
- 本地保留不入库：235 个 PDB（目录合计约 41 MB）、`quarantine.csv`、
  `variants.fasta`；后两者与 `summary.csv`/`report.md` 的 sha256 记入
  `data/raw/sha256sums.txt` 追加块。
- lint/test 终态：`ruff check .` clean；`ruff format --check` 对本任务三文件 clean
  （仓库其余文件有既有 format 债，不在本任务范围）；
  `pytest -q -m "not slow"` **185 passed, 2 skipped**。
