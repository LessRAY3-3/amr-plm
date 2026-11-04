# gyrA 位点级新颖性检验（fq 域）——盲态两半 + 预注册判定

- 日期：2026-11-04　执行机：**localhost（本机 hostname 未设置；按三机分工署名 m3max）**（macOS-27.0-arm64-arm-64bit；Python 3.12.15）
- 计划（冻结）：`results/gyra_site_novelty/prereg_gyra_site_novelty.md` sha256 `82da5c8bc4b31fbaa35a193a340678954beae42c6c5cdbe37e318e6588c56bfa`
- 脚本：`experiments/gyra_site_novelty_eval.py` sha256 `57927aa7ea170ab788a7fadf67bcd83cfbc89f12c6979b269f1a9716046852df`（计划内嵌值，运行前已校验一致）
- 数据面：fq 可提取标签行（genome_id × drug），`half0=CONFIRM/FIT`、`half1=HOLD`（`sha256(genome_id)` 末字节 %2，B4-1/B4-2 同公式）；**cell-level 非独立（基因组重复出现在多药格）、genome-level resample**。
- 红线：未 git commit/push；未改 `tests/test_ci_hygiene.py` 白名单；未覆盖任何既有产物；未写 `experiments/LOG.md`（LOG 在收尾后单独写入）。

## 0. 一句话结论

**NOT_ESTIMABLE（空轴，不是 null）**：fq 可提取标签面内的 gyrA 调用是 catalog 限定的——参考半（CONFIRM）只见 2 个位置、9 种替换；novel-site 在 HOLD 半的 carrier 基因组 = 0，novel-substitution = 0（门槛 ≥20）。因此**本次检验没有可用的位点级新颖性支撑**：既不能称「无耐药信号」，也不能称「presence 淹没」，更不能外推为「新颖位点突变不带耐药信息」。presence 基线本身在 HOLD 半仍是可读的（见表 §4）。

## 1. 冻结锚点与 fail-closed 自洽

| check | expected | actual | pass |
|---|---|---|---|
| labels_rows | 6934 | 6934 | PASS |
| labels_genomes | 4613 | 4613 | PASS |
| labels_R | 5233 | 5233 | PASS |
| labels_S | 1701 | 1701 | PASS |
| half0_rows | 3443 | 3443 | PASS |
| half1_rows | 3491 | 3491 | PASS |
| half0_genomes | 2277 | 2277 | PASS |
| half1_genomes | 2336 | 2336 | PASS |
| gyra_labeled_rows | 4582 | 4582 | PASS |
| gyra_labeled_genomes | 2867 | 2867 | PASS |
| gyra_labeled_tokens | 9 | 9 | PASS |
| gyra_labeled_positions | [83, 87] | [83, 87] | PASS |
| gyrA_inventory_rows | 17715 | 17715 | PASS |
| gyrA_parsed_rows | 17714 | 17714 | PASS |
| gyrA_dedup_consistent | 17714 | 17714 | PASS |
| inventory_fq_rows_positive | >0 | 62196 | PASS |
| presence_tokens_fq_positive | >0 | 16314 | PASS |
| hold_rows_positive | >0 | 3491 | PASS |
| fit_rows_positive | >0 | 2632 | PASS |

锚点任一 FAIL 即在写产物前 abort；本次全部 PASS。判定面 HOLD 3491 行 / 2336 基因组；拟合面 2632 行。

## 2. gyrA 调用支持度普查（轴是否存在）

| label_surface | ref | half | novelty class | events | carrier genomes | carrier rows |
|---|---|---|---|---|---|---|
| extractable(primary) | V1 | half0 | n_novel_site | 0 | 0 | 0 |
| extractable(primary) | V1 | half0 | n_novel_subst_seen_site | 0 | 0 | 0 |
| extractable(primary) | V1 | half0 | n_seen_subst | 2279 | 1418 | 2373 |
| extractable(primary) | V1 | half1 | n_novel_site | 0 | 0 | 0 |
| extractable(primary) | V1 | half1 | n_novel_subst_seen_site | 0 | 0 | 0 |
| extractable(primary) | V1 | half1 | n_seen_subst | 2303 | 1449 | 2372 |
| extractable(primary) | V2 | half0 | n_novel_site | 0 | 0 | 0 |
| extractable(primary) | V2 | half0 | n_novel_subst_seen_site | 3 | 3 | 3 |
| extractable(primary) | V2 | half0 | n_seen_subst | 2276 | 1418 | 2373 |
| extractable(primary) | V2 | half1 | n_novel_site | 0 | 0 | 0 |
| extractable(primary) | V2 | half1 | n_novel_subst_seen_site | 0 | 0 | 0 |
| extractable(primary) | V2 | half1 | n_seen_subst | 2303 | 1449 | 2372 |
| broad(sensitivity) | V1 | half0 | n_novel_site | 1 | 1 | 2 |
| broad(sensitivity) | V1 | half0 | n_novel_subst_seen_site | 30 | 30 | 31 |
| broad(sensitivity) | V1 | half0 | n_seen_subst | 3683 | 2225 | 3379 |
| broad(sensitivity) | V1 | half1 | n_novel_site | 3 | 3 | 3 |
| broad(sensitivity) | V1 | half1 | n_novel_subst_seen_site | 20 | 20 | 20 |
| broad(sensitivity) | V1 | half1 | n_seen_subst | 3832 | 2328 | 3478 |
| broad(sensitivity) | V2 | half0 | n_novel_site | 1 | 1 | 2 |
| broad(sensitivity) | V2 | half0 | n_novel_subst_seen_site | 35 | 35 | 36 |
| broad(sensitivity) | V2 | half0 | n_seen_subst | 3678 | 2223 | 3377 |
| broad(sensitivity) | V2 | half1 | n_novel_site | 3 | 3 | 3 |
| broad(sensitivity) | V2 | half1 | n_novel_subst_seen_site | 20 | 20 | 20 |
| broad(sensitivity) | V2 | half1 | n_seen_subst | 3832 | 2328 | 3478 |

## 3. gyrA 替换 token 普查（species × half）

half0/half1 genomes 列为**该 token 在该 species 内**的基因组数（不跨 species 复用）；V1/V2 列为该 token 是否在参考词表内。

| token | site | species | n_genomes | n_rows | R rate | half0 genomes | half1 genomes | V1 | V2 |
|---|---|---|---|---|---|---|---|---|---|
| gyrA_S83I | 83 | Klebsiella pneumoniae | 1763 | 1763 | 0.996 | 892 | 871 | yes | yes |
| gyrA_D87N | 87 | Klebsiella pneumoniae | 879 | 879 | 0.995 | 457 | 422 | yes | yes |
| gyrA_S83L | 83 | Escherichia coli | 549 | 549 | 0.987 | 279 | 270 | yes | yes |
| gyrA_D87N | 87 | Escherichia coli | 513 | 513 | 0.990 | 259 | 254 | yes | yes |
| gyrA_S83F | 83 | Klebsiella pneumoniae | 414 | 414 | 0.988 | 191 | 223 | yes | yes |
| gyrA_D87A | 87 | Klebsiella pneumoniae | 267 | 267 | 0.993 | 115 | 152 | yes | yes |
| gyrA_S83Y | 83 | Klebsiella pneumoniae | 113 | 113 | 0.965 | 44 | 69 | yes | yes |
| gyrA_D87G | 87 | Klebsiella pneumoniae | 44 | 44 | 0.955 | 19 | 25 | yes | yes |
| gyrA_D87Y | 87 | Klebsiella pneumoniae | 29 | 29 | 1.000 | 13 | 16 | yes | yes |
| gyrA_D87Y | 87 | Escherichia coli | 5 | 5 | 1.000 | 5 | 0 | yes | yes |
| gyrA_S83V | 83 | Escherichia coli | 3 | 3 | 1.000 | 3 | 0 | yes | no |
| gyrA_S83L | 83 | Klebsiella pneumoniae | 2 | 2 | 1.000 | 1 | 1 | yes | yes |
| gyrA_D87G | 87 | Escherichia coli | 1 | 1 | 0.000 | 1 | 0 | yes | yes |

## 4. presence 基线（HOLD 半，logreg 3-seed）

| cell | n_eval | n_R | n_S | A AUROC mean±std | C AUROC mean±std |
|---|---|---|---|---|---|
| Escherichia coli · ciprofloxacin | 332 | 270 | 62 | 0.9882±0.0000 | 0.9882±0.0000 |
| Escherichia coli · levofloxacin | 69 | 54 | 15 | 0.9593±0.0000 | 0.9593±0.0000 |
| Escherichia coli · nalidixic acid | 40 | 31 | 9 | 0.9785±0.0000 | 0.9785±0.0000 |
| Klebsiella pneumoniae · ciprofloxacin | 1979 | 1396 | 583 | 0.9840±0.0000 | 0.9840±0.0000 |
| Klebsiella pneumoniae · levofloxacin | 1033 | 837 | 196 | 0.9849±0.0000 | 0.9849±0.0000 |
| Klebsiella pneumoniae · nalidixic acid | 38 | 33 | 5 | 0.9879±0.0000 | 0.9879±0.0000 |

presence macro AUROC（logreg seed 42）= +0.9805；rf（V1×fq×A，3-seed）macro = +0.9710。

注 1：C 列（novel-site 计数）在 fit 面与 HOLD 面均恒为 0，该列不携带任何信号；但因多一列全零特征，logreg 的 LBFGS 数值路径会移动约 1e-6～1e-5，故 A 与 C 的逐格 AUROC 只在 **1e-5 量级内**一致、macro Δ 在 1e-6 量级（精确值见 §5 表）——并非逐位相同，也不是「C 臂没跑」或「C 有效应」。

注 2（外部对照，口径不同，不可混用）：父任务转述的 fq presence AUROC「0.91–0.98」与本面实测 macro +0.9805 相符；但同仓既有 rescue v2 的 fq 臂（`aac(6')-Ib-cr5`，era-matched 单基因救援，n_test=435/77）只有 2 个可估格，presence AUROC = 0.723（Escherichia coli|ciprofloxacin）与 0.333（Escherichia coli|levofloxacin），见 `results/rescue_law_generalization_v2/cross_domain_replication_v2.csv`。两者 train/test 构造与基因特征不同，并列而不等同。

## 5. 预注册对照（HOLD 半，paired grouped bootstrap B=10,000，seed=42）

| ref | scope | contrast | carriers_hold | fit_nonzero | Δ | 95% CI | valid boots | verdict | role |
|---|---|---|---|---|---|---|---|---|---|
| V1 | fq | B_minus_A | 0 | 0.0000 | -2.76e-06 | [-9.87e-06,+2.44e-06] | 9921 | FAIL_NULL_DEGENERATE | secondary |
| V1 | fq | C_minus_A | 0 | 0.0000 | -2.76e-06 | [-9.87e-06,+2.44e-06] | 9921 | FAIL_NULL_DEGENERATE | primary |
| V1 | fq | D_minus_A | 1449 | 0.6873 | +0.0045 | [+2.40e-04,+0.0141] | 9921 | SIGNAL | descriptive |
| V1 | fq | E_minus_A | 1449 | 0.6873 | +0.0045 | [+2.40e-04,+0.0141] | 9921 | SIGNAL | descriptive |
| V1 | global | B_minus_A | 0 | 0.0000 | -7.42e-06 | [-2.08e-05,+1.04e-07] | 9921 | FAIL_NULL_DEGENERATE | secondary |
| V1 | global | C_minus_A | 0 | 0.0000 | -7.42e-06 | [-2.08e-05,+1.04e-07] | 9921 | FAIL_NULL_DEGENERATE | primary |
| V1 | global | D_minus_A | 1449 | 0.6873 | +0.0052 | [+0.0009,+0.0130] | 9921 | SIGNAL | descriptive |
| V1 | global | E_minus_A | 1449 | 0.6873 | +0.0052 | [+0.0009,+0.0130] | 9921 | SIGNAL | descriptive |
| V2 | fq | B_minus_A | 0 | 0.0011 | -2.76e-06 | [-9.87e-06,+2.44e-06] | 9921 | FAIL_NULL_DEGENERATE | secondary |
| V2 | fq | C_minus_A | 0 | 0.0000 | -2.76e-06 | [-9.87e-06,+2.44e-06] | 9921 | FAIL_NULL_DEGENERATE | primary |
| V2 | fq | D_minus_A | 1449 | 0.6873 | +0.0045 | [+2.40e-04,+0.0141] | 9921 | SIGNAL | descriptive |
| V2 | fq | E_minus_A | 1449 | 0.6873 | +0.0045 | [+2.40e-04,+0.0141] | 9921 | SIGNAL | descriptive |
| V2 | global | B_minus_A | 0 | 0.0011 | +1.92e-04 | [-9.26e-05,+0.0008] | 9921 | FAIL_NULL_DEGENERATE | secondary |
| V2 | global | C_minus_A | 0 | 0.0000 | -7.42e-06 | [-2.08e-05,+1.04e-07] | 9921 | FAIL_NULL_DEGENERATE | primary |
| V2 | global | D_minus_A | 1449 | 0.6873 | +0.0052 | [+0.0009,+0.0130] | 9921 | SIGNAL | descriptive |
| V2 | global | E_minus_A | 1449 | 0.6873 | +0.0049 | [+0.0007,+0.0127] | 9921 | SIGNAL | descriptive |

`valid boots` = 该配置下点估计与 CI 均可算的 bootstrap 重复数（格缺类或 AUROC 未定义即丢）。`carriers_hold` = HOLD 半携带该特征（值 > 0）的基因组数；`fit_nonzero` = 拟合面该列非零行占比。`<20` 或 `<5%` 即 `FAIL_NULL_DEGENERATE`（空轴），与「CI 含 0 的统计 null」是两回事。

## 6. 剂量-形式：计数 vs log2 MIC（描述性，非门）

预注册的 novel-site / novel-substitution 计数 vs MIC 秩相关（V1/V2 × hold/all × pooled+6 格 共 56 行）：每行 carrier 基因组数只取 0/1（最大 1），全部不满足 ≥20 → **NOT_ESTIMABLE_SPARSE**，因此本轴不可估、不给点估计（逐行明细见 `dose_response.csv`）。

可估的**非预注册**对照（`n_gyrA_mut` 计数 vs log2 MIC；V1，hold 口径；仅描述性）：

| scope | n_rows | carriers | Spearman ρ | p | status |
|---|---|---|---|---|---|
| pooled | 2289 | 1010 | +0.456 | 6.43e-118 | OK |
| Escherichia coli · ciprofloxacin | 176 | 146 | +0.709 | 3.63e-28 | OK |
| Escherichia coli · levofloxacin | 65 | 53 | +0.728 | 6.32e-12 | OK |
| Klebsiella pneumoniae · ciprofloxacin | 1116 | 862 | +0.342 | 5.63e-32 | OK |
| Klebsiella pneumoniae · levofloxacin | 929 | 719 | +0.468 | 1.24e-51 | OK |

`n_seen_subst` 在本面（V1 参考）与 `n_gyrA_mut` 逐行同值——所有 gyrA 替换都是已见替换（基因组可携带多个 gyrA 替换，本面最多 4 个），故不重复列；V2 与 all 口径同见 CSV。

## 7. 臂级判定（V1 × fq 主判定配置；其余三组见 §5）

| contrast | verdict | 读数 |
|---|---|---|
| B_minus_A | FAIL_NULL_DEGENERATE | carriers_hold=0 < 20 |
| C_minus_A | FAIL_NULL_DEGENERATE | carriers_hold=0 < 20 |
| D_minus_A | SIGNAL | CI_lo > 0 |
| E_minus_A | SIGNAL | CI_lo > 0 |

冻结模板解读（计划 §10）：

「本语料的 fq gyrA 调用是 catalog 限定的：参考半只见 2 个位置、9 种替换；novel-site 事件在 hold 半为 0，novel-substitution 为 0（参考外的替换只出现在 confirm 半）。因此位点级新颖性轴在该语料中无支撑，检验不可估——不称『无信号』，不称『presence 淹没』，也不外推为『新颖位点突变不带耐药信号』。」

对照臂（描述性，不入主门）：D−A（突变负荷）与 E−A（已见替换）见 §5 表；C−D 的「新颖性超出负荷」问在本数据面无定义域（C 列恒 0）。

## 8. 限制

1. gyrA 调用来自 AMRFinder POINTX，**只报 catalog 内突变**；「位点级新颖性」在本语料里指的是「catalog 内位点在参考半未出现」，不是序列层面的任意非同义替换。要做真正的序列级位点新颖性，需要从 assembly 重新比对 gyrA CDS 并自行 call 变异。
2. 可提取 fq 标签面以 Klebsiella pneumoniae 为主，R:S 类别不平衡使 AUROC 的格间可比性受限；macro 为无权平均，小格与大格等权。
3. cell-level 非独立（同一基因组在多药格重复出现）；推断只用 genome-level grouped resample，不作独立样本检验。
4. 计划 §2 的 census 数字在冻结前已可见（结构属性，非结局）；本报告所有 结局-特征关联均在冻结后首次计算。
5. xgb 未运行（执行机无 xgboost），rf 仅描述性；判定只认 logreg。
6. 剂量-形式（§6）为描述性；novel-site 计数 vs MIC 因 0 carrier 不可估，报告不提供该轴的点估计。

## 9. 产物与哈希

| file | sha256 |
|---|---|
| `arm_cells.csv` | `0708c8a6d550cbdd50ad60227d7c519ae4a892a5904d93dd7d64b2b92e09b0d2` |
| `arm_verdicts.csv` | `01ff80320d4bb3d139417dc6d6e53789e9be9f97a0d735b686fef2f89a8e2e42` |
| `dose_response.csv` | `dc21014e7257b646ac34f5f62582de52de931c3a9912d332eef7485c1fc3d637` |
| `dose_response_stats.json` | `7c6aea9270ed5f5742b09da7dc609969c3c8e7c92d504dacc6baf7ae012b73ae` |
| `gyra_token_census.csv` | `84512ad3afeb3819d2e70ad032311edaf41f4999ae5957e839a4909bb75743e9` |
| `novelty_census.csv` | `1dfd0c243bbe62d30522d294d5a26a066b19250a3cc4ee4377e216a087b9c6ee` |
| `paired_delta_cells.csv` | `f9d92cae92fd53ae2c507feff2e1e62f5e6221695b5f5e091e92162a8ab0e755` |
| `paired_delta_macro.csv` | `e0912494c68ec41fd4c932138c5f5402ff75a1ddce5b4518b751c3c5d4d53eff` |

*图 `fig_novelty_support.png` / `fig_presence_auroc.png` 由 `--mode figures` 在同一批 CSV 上另行渲染（执行机无 matplotlib，渲染机见 deviations §3），其 sha256 见同名 sidecar。*

*报告由脚本按冻结模板生成；表值全部来自同次运行的 CSV/JSON 产物。*
