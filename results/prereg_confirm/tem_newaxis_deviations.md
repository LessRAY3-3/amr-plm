# B4b.2b TEM 新轴确认跑 — 偏差清单（对照冻结计划）

计划文件：`results/prereg_confirm/prereg_tem_newaxis.md`（假设/判据/排除/数据面落盘后未改；唯一改动 = 确认前按修订规则填入脚本 sha256）。本清单由 `experiments/rescue_tem_newaxis_eval.py` 在确认跑完成后自动生成，逐项对照；**哪怕零偏差也列出**。

| # | 计划条款 | 执行实况 | 偏差 |
|---|---|---|---|
| 1 | §头 + §5 代码 sha256 占位（确认前把 `PENDING_CODE_SHA256` 替换为当轮脚本实值，并记入「修订记录」） | 脚本 sha256 `8d3382381f9a1a5d4ad3dd53553d0c72cd1d231d2b982c72face2c1fcd91935e` 已内嵌于计划文本，确认前校验通过（计划文本仍含占位符=True） | 无（属计划自身允许的修订①；确认跑后计划与脚本零改动） |
| 2 | §2 分析单元与数据面（`family_era_matched_tem` × `status==OK` × `model==logreg` × `half==1`；结局 `rescue_contrib`；协变量格内去均值） | 实际 5198 行、9 格、logreg 主模型；`cell = species|drug` 格内去均值（复用 B4-1 原语） | 无 |
| 3 | §3.1 轴 A 估计与推断（格内去均值 OLS 斜率；分层 bootstrap B=10,000、seed=42；双侧 SIGNAL/FAIL_NULL；退化规则 IQR=0 且非零占比<5%） | β=-0.7964 CI=[-0.9708,-0.6236]、n_boot_valid=10000、IQR=0.2031、非零占比=1.000 → 判定 SIGNAL（方向 negative） | 无 |
| 4 | §3.2 轴 B 编码（AMRFinder `allele_name` 文本 + B4b.2a `classify_functional` 同函数；优先级 IRT>ESBL>other>broad_spectrum；基线 broad_spectrum；`none` = 无有标签 TEM 等位） | 直接 import B4b.2a `classify_functional`/`strip_bla`；39 个有标签 TEM 等位、9480 个基因组有映射、21 个 half1 基因组无映射→`none`（行不剔除）；等位名冲突 0（有冲突即 fail-closed 中止） | 无 |
| 5 | §3.2 轴 B 判据（one-hot 格内去均值 OLS 系数向量 + 同 bootstrap；任一类 CI 不含 0 → 联合 SIGNAL；n_genomes<10 → `degenerate_small_n` 不计入否证但照实列出；不做多重比较校正） | 合格类 3/4；驱动类=['IRT', 'ESBL']；degenerate_small_n=['other']；联合判定=SIGNAL；无校正（照计划声明） | 无（`n_genomes` 口径取 half1 上去重基因组数，`n_rows` = 格×基因组行数，两者同表输出——计划只写 n_genomes，此为实现口径说明，非判据改动） |
| 6 | §3.3 臂级总判定（A 或 B 至少一条 SIGNAL → SIGNAL；两条均 FAIL_NULL → FAIL_NULL；不可估降权说明不静默丢弃） | SIGNAL（信号轴=A_presence_margin+B_tem_lineage_onehot，退化轴=none） | 无 |
| 7 | §4 排除规则（只评存储 status==OK 格；NaN 轴按轴 mask（不填零、不插补）；谱系编码失败归 `none`；half0 不进 verdict；仅 TEM 臂） | 面 = 存储 OK 格；H1/H3/次轴 NaN 在各自 fit 内 mask（mean_n_mut 在 half1 上 NaN 5120 行入拟合、78 行被 mask）；half0 只作描述切片且明确标 `secondary_descriptive`；未扩臂 | 无 |
| 8 | §4.6 不改既有数字（只写 `results/prereg_confirm/tem_newaxis_*` 新文件，不覆盖 B4-2 产物） | 全部产物为新建文件（B4-2 与各输入文件 sha256 未变，见 provenance） | 无 |
| 9 | §4.7 fail-closed（headline 门 + TEM 格 mean(rescue_contrib)==存储 delta_auroc(tol 1e-6) + 计划内嵌当前脚本 sha256 + half1 行数>0 且两轴编码非全空；任一失败 abort） | 15/15 检查 PASS（含 B4-2 同款 headline 锚、贡献列重算锚、half 列一致锚） | 无 |
| 10 | §4.8 禁止事项（不 git commit/push；不写 LOG.md；不动 test_ci_hygiene 白名单；不 ssh 远端；rf/xgb 标 pending_canonical_win4070） | 未执行任何 git 写操作；未写 LOG.md；测试走 subprocess `--self-check`；本机执行未 ssh；rf/xgb 标 `pending_canonical_win4070` | 无 |
| 11 | §5 产物清单（confirmation_fits / class_effects / arm_verdict / per_genome / report / deviations / provenance（全部 `tem_newaxis_` 前缀 + sha256 sidecar）） | 七件产物全部落盘并带 sidecar（文件名见 provenance.products） | 无 |
| 12 | §6 解读模板（SIGNAL / FAIL_NULL / degenerate_small_n / 方向为负 四套冻结措辞） | 报告 §5 按实际判定选用对应措辞，方向照实写 | 无 |

## 判定结果（非偏差，附此备查）

- H1 轴 A：**SIGNAL**（方向 negative），β=-0.7964 CI=[-0.9708,-0.6236]
- H2 轴 B：**SIGNAL**（驱动类 ['IRT', 'ESBL']；degenerate_small_n ['other']）
- H3 mean_n_mut（对照）：PASS，β=+0.1603 CI=[+0.1177,+0.2093]（median=+0.0000，零值占比=95.3%）
- 臂级：**SIGNAL**（信号轴 A_presence_margin+B_tem_lineage_onehot）

偏差计数：0 条（零偏差）。
预注册纪律：判据/排除/数据面在揭盲后零改动；本清单自动生成后未人工改写判定文本；脚本与计划在确认跑之后不再修改。

