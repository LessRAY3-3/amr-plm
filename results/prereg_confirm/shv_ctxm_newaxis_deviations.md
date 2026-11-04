# B4b.2c SHV/CTX-M 新轴确认跑 — 偏差清单（对照冻结计划，2026-11-05）

计划文件：`results/prereg_confirm/prereg_shv_ctxm_newaxis.md`（假设/判据/排除/数据面落盘后未改；唯一改动 = 确认前按修订规则填入脚本 sha256）。本清单由 `experiments/rescue_shv_ctxm_newaxis_eval.py` 在确认跑完成后自动生成，逐项对照；**哪怕零偏差也列出**。

| # | 计划条款 | 执行实况 | 偏差 |
|---|---|---|---|
| 1 | §头 + §5 代码 sha256 占位（确认前把 `PENDING_CODE_SHA256` 替换为当轮脚本实值，并记入「修订记录」） | 脚本 sha256 `d7a49bdfb49175c49883bd3e2264a378a57df9b3d92acee3cbec32a00885bfdf` 已内嵌于计划文本，确认前校验通过（计划文本仍含占位符=True） | 无（属计划自身允许的修订①；确认跑后计划与脚本零改动） |
| 2 | §2/§3 分析单元与数据面（两臂 × `status==OK` × `model==logreg` × `half==1`；结局 `rescue_contrib`；协变量格内去均值） | SHV 1067 行 / 9 格；CTX-M 644 行 / 7 格；`cell = species|drug` 格内去均值（复用 B4-1 原语） | 无 |
| 3 | §3.1 轴 A 估计与推断（格内去均值 OLS 斜率；分层 bootstrap B=10,000、seed=42；双侧 SIGNAL/FAIL_NULL；退化规则 IQR=0 且非零占比<5%） | SHV β=-0.1414 CI=[-0.4592,+0.1563] → FAIL_NULL（na）；CTX-M β=+0.8599 CI=[+0.2138,+1.5077] → SIGNAL（positive） | 无 |
| 4 | §3.2 轴 B（SHV）编码（`allele_name` 文本 + B4b.2a `classify_functional`；优先级 IRT>ESBL>other>broad_spectrum；基线 broad_spectrum；`none` = 无有标签 SHV 等位；IRT 小样本预注册降权） | 直接 import B4b.2a 解析器；79 个有标签 SHV 等位在面上、9273 个基因组有映射；等位名冲突 0（有冲突即 fail-closed 中止） | 无 |
| 5 | §3.2 轴 B（SHV）判据（one-hot 格内去均值 OLS 系数向量 + 同 bootstrap；任一类 CI 不含 0 → 联合 SIGNAL；n_genomes<10 → `degenerate_small_n` 不计入否证但照实列出） | 合格类 3/4；驱动类=['none']；degenerate_small_n=['IRT']；判定=SIGNAL | 无（`n_genomes` 取 half1 去重基因组数，`n_rows` = 格×基因组行数，两者同表输出——计划只写 n_genomes，属实现口径说明，非判据改动） |
| 6 | §2.3/§3.3 轴 B′（CTX-M 群结构，预注册降级）（原型相似度归群、基线 CTX-M-1、`in_verdict=False`、`gate_role=descriptive_downgraded_at_prereg`、不得写成确认轴） | 原型相似度法（阈值 0.50）；类 CI 不含 0 的类=['CTX-M-9']；`in_verdict=False`；驱动类结论一律不给判定句 | 无 |
| 7 | §2.4/§3.4 轴 A（CTX-M 支撑门）（同 §3.1 判据、supporting_gate；不进普适门；方向与 SHV 相反须照实写明） | CTX-M A = SIGNAL（positive）；SHV A = FAIL_NULL（na）；**方向不一致——异质性已照实写在报告 §5** | 无 |
| 8 | §3.4 外推等级（SHV A+B 决定 L_FAMILY / L_PARTIAL_A / L_PARTIAL_B / L_TEM_ONLY / L_DEGENERATE；CTX-M 不进普适门） | L_PARTIAL_B（仅 B（功能类谱系侧）SIGNAL） | 无 |
| 9 | §4 排除规则（只评 status==OK 格；NaN 轴按轴 mask；谱系编码失败归 none/unassigned；half0 不进 verdict；仅 SHV/CTX-M 两臂） | 面 = 存储 OK 格；H1/H3/次轴 NaN 在各自 fit 内 mask；half0 未输出（`--with-half0` 未启用）；未扩臂 | 无 |
| 10 | §7 动机注（非判据）（SHV `allele_name` 分级计数：broad 8248、ESBL 1019、IRT 25、无分级文本 426（全 inventory 行口径）） | 判定执行侧的类计数取**有标签等位**行口径：SHV {'IRT': 25, 'ESBL': 1019, 'broad_spectrum': 8248, 'other': 184}——差额来自 426 中含裸家族调用 `blaSHV`（711 行）与未入 `bla_variant_labels` 的行；**§7 属动机注、不进任何判据** | 无（§7 明确写为非判据；计数口径差已在本清单说明） |
| 11 | §4.6 不改既有数字（只写 `results/prereg_confirm/shv_ctxm_newaxis_*` 新文件） | 全部产物为新建文件（B4-2 / B4b.2b 与各输入文件 sha256 未变，见 provenance） | 无 |
| 12 | §4.7 fail-closed（headline 门 + 两臂 OK 格数（9/7）+ 每格复现锚 + 贡献列重算锚 + half 列一致 + 计划内嵌当前脚本 sha256 + 两臂 half1 非空） | 22/22 检查 PASS | 无 |
| 13 | §4.8 禁止事项（不 git commit/push；不动 test_ci_hygiene；不 ssh 远端；rf/xgb 不跑；不得把 CTX-M 群结构写成确认轴） | 未执行任何 git 写操作；未写 LOG.md；测试走 subprocess；本机执行未 ssh；rf/xgb 未跑；CTX-M 群结构全链标 descriptive | 无 |
| 14 | §5 产物清单（confirmation_fits / class_effects / arm_verdict / extrapolation / per_genome / report / deviations / provenance（全部前缀 + sidecar）） | 八件产物全部落盘并带 sidecar（文件名见 provenance.products） | 无 |
| 15 | §6 解读模板（L_* 五套冻结措辞 + degenerate_small_n 降权 + CTX-M 支撑措辞） | 报告 §5 按实际等级选用对应措辞，方向照实写 | 无 |

## 判定结果（非偏差，附此备查）

- SHV A：**FAIL_NULL**（na），β=-0.1414 CI=[-0.4592,+0.1563]
- SHV B：**SIGNAL**（positive；驱动类 ['none']；degenerate_small_n ['IRT']）
- CTX-M A：**SIGNAL**（positive），β=+0.8599 CI=[+0.2138,+1.5077]
- CTX-M B′：SIGNAL（descriptive，不进判定）
- 外推等级：**L_PARTIAL_B**

偏差计数：0 条（零偏差）。
预注册纪律：判据/排除/数据面在揭盲后零改动；本清单自动生成后未人工改写判定文本；脚本与计划在确认跑之后不再修改。

