# 已知问题清单（2026-10-25 终审留档）

> 四域只读终审的**低危**汇总。高危与中危已在终审当日修复；此处留档的低项
> 均不改变任何已发布数字的结论方向，复现/使用前知悉即可。

## 实验脚本（一次性产物冻结，重跑前需同步）

- `experiments/family_mechanism_oov.py`、`experiments/time_mechanism_oov.py`：
  结论段数字为当时快照的硬编码，数据更新后需从计算表重新格式化（rho/p 已动态）。
  Spearman 的 NaN 掩码两脚本不一致（time 版有 mask，family 版无）；MWU 在
  ties 多时应使用 method="auto" 而非 exact。
- `scripts/25_sae.py`：TEM-1 分数源 glob 兜底可能换模型文件（当前数据无此情况）；
  meta 的 loss/mse/l1 是最后一个 minibatch 值而非 epoch 均值。
- `scripts/26_esm3_design.py`：`joint_dllr` 为双前向（mut 背景 + WT 背景）口径，
  与 zs_01 的单前向 masked-marginal 不可直接比（provenance 已注明）。
- `scripts/27_design_check_prosst.py`：--muts 只接受单突变 token。

## 队列/守护（人工操作时注意）

- `experiments/ft_queue*.sh` 无 flock 单实例锁——不要并发启动两个驱动。
- `experiments/m3_autopilot.sh` 自动 push 前不跑双层门（按 AGENTS 属手动规约；
  harvest 只 add docs 两文件，风险可接受）。
- 任务日志 `>` 截断会覆盖上次 FAIL 现场（FAIL 旗标文件 `logs/autopilot/FAIL_FLAG`
  才是权威留证）。

## 数据工程链

- `scripts/11/13` 的 raw 文件 sha256 未程序化入 `data/raw/sha256sums.txt`
  （当前条目为人工补录；规则 4 的程序化保障待补）。
- `scripts/11_ctxm14_dms.py`：CAZ 偏差"recorded, not fatal"与 docstring 的
  "必须复现 Eq.1"表述不符（行为是后者宽）。
- `scripts/17b_embed_alleles.py`：来源标注按 BLDB 键存在性而非实际供序列源，
  极少数兜底场景溯源记错（from_bldb/from_amrprot 计数）。
- `scripts/12_chromosomal_task.py`：POINTX/16S 构造未校验翻译后 ref aa
  （靠 amrfinder 间接暴露）；一处列位硬编码 rec[3]。
- `scripts/14_build_labels.py`：aggregate_labels 对组内未解析行不否决（留痕不阻断）。
- `scripts/15_make_splits.py`：mmseqs2_40 分支未覆盖基因组静默进 excluded
  （该 split 自述 diagnostic）。
- sequential→Ambler 偏移跨家族不同（TEM +2 / KPC +1），Ω-loop 排除窗口
  （seq 163–182）是 KPC 锚定口径的保守超集——非 KPC 家族窗内等位可能出环。
  口径已在 `docs/methodology.md` 实现口径节声明，红线本体（D179Y）不受影响。

## ProSST / 结构

- `scripts/23_prosst_score.py`：token 缓存键不含量化器版本/PDB sha
  （换权重或重折叠需手动清 `results/prosst_kpc_panel/3di_cache/`）；
  `--force` 对 panel 路径无效。
- `scripts/22_structures_kpc_panel.py`：NCBI 构造体部分行隔离时其余行照 fold
  （可能产出缺突变蛋白）；两个名字段未 sanitize 即作文件名（当前数据安全）。

## 测试

- `tests/test_ft_paired_delta.py` 的路径形态断言较弱（or 分支恒真）。
- `tests/test_skeleton.py` 为占位测试（可删未删）。
- `tests/test_ci_hygiene.py` 不扫 conftest.py / 嵌套模块级 import / 脚本侧
  顶层重依赖（规则 4 无自动检查）。
- 覆盖盲区（无测试的关键脚本）：03/04/05/09/10（数据获取）、11/12/13/17_v4
  （数据工程）、20/21/28/29（统计产出）、rv0x 图件、embed_0x/fusion_0x 家族、
  ft_03_eval_ckpt、zs_03/04/05、26/27、zs_novel。

## 口径备忘

- `16_kmer_baseline.py` 的 AUPRC 在无正类时返回 NaN（docstring 声明）；
  sklearn 返回 0.0——对表时注意。
- AP/AUPRC 无单类防御约定与 sklearn 不同（见 16 的 docstring）。
- `scripts/21_boltz_kpc_case.py` 的 `affinity_median` 列实为单次预测值
  （boltz-2 单 invocation 只输出单个 affinity_pred_value，非多样本中位数）；
  结果已发布不改 schema，列语义以 `experiments/LOG.md` 对应条目为准。
