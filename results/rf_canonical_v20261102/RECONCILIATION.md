# rf canonical 统一补跑 · 对账报告（win4070，2026-11-02）

> **本文是 16:02Z 的中程叙述（agent 257），已被 `RECONCILE_REPORT.md` 取代为最终主对账报告**：七路终态、lane C 同机锚点链、判据翻转清单、A4/A4.1 双口径终值与 of-record 建议以 `RECONCILE_REPORT.md` 为准；机器可读读数仍在 `reconcile_summary.json` / `RECONCILIATION_tables.md` / `diff_*` / `verdict_flips_*`。本文保留作过程记录，未改写其内容。

> **状态：16:02Z 定稿（五路定局 + 两路在跑）**。已定局 **5 路**：B4a、B4a.2、**D4** 已到齐并完成
> 对账；B4b、C4 **已判定为结构性受阻**（fail-closed 锚，非等待问题，见 §4/§4.3）。
> **A4（`fusion_07`）仍在 win4070 上跑**：12:03:17Z 起，family 段 5,365 s、random 段 8,458 s
> 已出（15:53:41Z，实测 **3.23× m4**），剩 time/genome_clonal/era 三段 → 预计 **19:50Z 前后落地**；
> **A4.1 排在 A4 之后**（`--a4-paired` 指向 4070 的 canonical A4），预计 **11-03 03:00Z**。
> 两者到齐后由 `logs/rf_canonical_20261102/tools/deliver.sh` 回传 + `reconcile.py`/`report_md.py`
> 重算 + `annotate.py` 改标（deliver 已内置第 3 步；幂等，可反复跑）。**已装不依赖会话的自动收菜
> 守护 `deliver_watch.sh`**，所以本会话不等菜；收尾动作见 §6 第 7 条机械化清单。
> **注意 A4 有一项结构性风险，与是否落地无关，见 §3.2。**
> **逐格数字与表格在 `RECONCILIATION_tables.md`、`diff_*.csv`、`reconcile_summary.json`，
> 本文件不重复抄数，只给判读。**
> 机器状态查询：`results/rf_canonical_v20261102/CANONICAL_PROGRESS.md`；
> 接力说明：`RELAY_NOTES.md`。

## 0. 结论

**已定局（与 A4/A4.1/D4 无关，可先行引用）**

1. **跨机漂移有明确的分层**：同一批 canonical 复跑里，xgb 逐位一致（0/110 格动）、
   logreg 只动末位（≤1.3e-03）、**rf 是唯一大幅漂移的模型类**（B4a/B4a.2 合计 12 格，
   max|Δ|=0.219）。这不再是推测，是同一输入、同一种子、同一代码下的正向证据（§2.1）。
2. **判据级影响只有一处**：B4a.2 的 `≤2015 / E. coli / ceftazidime / rf` 由 sig+ 变 ns，
   并把 ≤2015 档 rf 的 `median_delta` 从 +0.071 推到 −0.020、`n_flips 4→3`；
   以及 Ec/ampicillin rf 的 family 级可用时点锚点后移 **0.74 年**（2015.71→2016.46）。
   md 的「一句话结论」两版逐字相同 → **叙事结论未翻，只是 rf 的读数要改用 canonical 值**。
3. **B4b 与 C4 的 canonical 复跑结构性做不到，不是等得不够久**：两路的 fail-closed 复现锚
   比的是 **m4 产的参照表**，容差 1e-06 / 1e-09，而 logreg 在「冻结嵌入 + 小测试集」的格上
   跨机就有 1e-03 量级的偏差（C4 实测 9.66e-04；B4b 实测 6.67e-03 = 恰好 234/35,064 对
   比较翻转）。两机 BLAS/线程数不同 → 近平分的严格不等号取向不同。B4b/C4 均**未写出任何文件**
   （快照与 m4 本地原目录都完好）。我没有动任何 tol、没有绕过任何闸（§4、§4.3）。
4. **rf 的「同机也不可复现」**：B4b 在 m4 上自比对自己 stored 的 rf 值就有 5 格不过
   （max 0.264）→ rf 的不可复现是跨 run 的。故「canonical」对 rf 只能读作「产自 rf 的
   canonical 机」，不等于「稳定读数」；要稳定得固定线程/归约（§4.1 第 7、8 点）。
5. **口径不一致是这次暴露的真问题**：同项目里 B4b 用 1e-06、C4 用 1e-09（脚本自己写着
   「same box」）、zs_09 用 1e-03、D 系列正文用「max|Δ| ≤ 5e-4」当一致。跨机复核要成立，
   需要主 agent 定一个统一口径（建议：以「判据不翻 + 计数列不翻」为准，绝对差阈值放宽到
   1e-03 并注明），而不是由我改脚本。
6. **`experiments/LOG.md:23` 的「A4 family 救援保持 8/10」与现存产物不符**，且已定性为
   口径差（CI 过零 8/10 vs 产物自报 5/10 fail-closed），或更早一次被覆盖的跑的残留（§3.1）。
   我不写 LOG，建议由主 agent 勘误。

7. **D4 已落地并判读完毕：14/14 达成，但「不能突破 4/14」的原结论**不翻**（§5.2）。**
   rf 在 4070 上过了 1e-3 质量闸（`presence 24/24, embedding 24/24`）→ 五方案
   `n_rescued/14` 从 `0/1/0/3/2` 变 `1/2/1/4/3`；但**每个方案都只 +1，且这 1 格是同一格**
   （`ceftazidime / rf`，五个方案同时补活）→ 它是「任何 zs 先验都能救」的格，
   不携带方案间判别信息，排序一格未动。最好仍是 `indep_esmc-600m` = **4/14**，与 D2
   canonical 持平而未突破。另外本路 `paired_delta.csv` 共有 520 行数值位移
   **恰为 0.0**（位级一致），是全批次最干净的一路。

**of-record 建议（方向已定，数值待 A4/A4.1 canonical 落地后填）**

1. **判据 1 终值取 fail-closed 口径**，CI 过零口径作披露值并列写出。理由：判据定义在脚本里明写
   「ROUTE_FAILED / DEFAULT_NO_OOF 按丢失计」，口径应当与预注册定义一致，而不是与更宽松的复算一致。
   → 引用值：A4 **5/10**（披露 CI 口径 8/10）、A4.1 **7/10**（披露 10/10）。
   `experiments/LOG.md` 若沿用 8/10，须同时写明它是 CI 过零口径（我不写 LOG，建议主 agent 勘误）。
2. **方法 of record 倾向 A4.1（zs 否决器）**：两口径下都不输 A4，且**剔 rf 后仍是 5/6 > A4 的 4/6**
   → 增益不是 rf 带来的假象。canonical 落地后需复核这一点是否仍成立（A4 的 canonical 与 m4 不同版，
   §3.1；A4.1 的 canonical 读的是 canonical A4，两路在 4070 内部自洽）。
3. **rf 读数一律以 canonical 为准并披露 m4 旧值**；两处必须改引 canonical 的：
   B4a.2 的 Ec/ampicillin rf 时点锚点（2015.71→**2016.46**）与 ≤2015 档 rf `median_delta`
   **符号翻转**（+0.071→−0.020，`n_flips 4→3`）。
4. **D4 结论按 canonical 14/14 重述**为「换信息源**不能**突破 4/14」（§5.2），并修掉两个引用坑
   （手写 §4 表分母 10 vs 自动表 14；`mean Δ_OK` 标签在脚本里硬编码）。
5. **B4b / C4 报「canonical 受阻」**，由主 agent 二选一（维持 m4 版 + 记限制；或统一复现口径
   1e-03 + 「判据不翻」后重跑；或先在 4070 复现 `era_matched` / `multi_family_holdout` 锚表）。
   同一选择会决定 A4 的 era 腿要不要一起重跑（§3.2）。
6. **seed 45-49 收窄两格 CI：不可执行，不是遗漏**（脚本硬门 `seeds must stay (42,43,44)`；
   决定权在主 agent，命令已备 `RELAY_NOTES.md` §4.1）。

数值缺口只剩 A4/A4.1 的 canonical 列，已交给 `deliver_watch.sh` 自动收菜 + §6 第 7 条机械化清单。

## 1. 前提（已核，勿复查）

| 项 | 结论 |
|---|---|
| 代码 | win4070 `~/amr-plm` = `git pull --ff-only origin main` 到 **3805f0f**，工作树干净；pull 前 10 个「已入库但本地未跟踪」脚本逐一 sha 比对，9 个逐字节相同，仅 `scripts/zs_09_rescue_scheme_eval.py` 为旧版（已备份 `~/amr-plm-prepull-backup-20261102/`） |
| 输入 | labels / splits family / era / `allele_dllr_esmc-6b.csv` / `needed_alleles.csv` / zs_rescue D1 参照 / `embed_baseline/paired_delta_vs_presence_family.csv` / 5 张结构分数表：两机 **sha256 逐字节相同**；唯缺 5 个 gitignored 的 `splits_early_warning_curve/le*/**  npz`，已从 m4 rsync 并用入库 `.npz.sha256` 验签全通过 |
| 环境 | python 3.12，numpy 2.5.3 / pandas 3.0.6 / scipy 1.18.1 / sklearn 1.9.1 / xgboost 3.4.1，与 m4 `.venv` 同版 |
| 闸门 | 7 个脚本 `--self-check` 在 win4070 全 `SELF-CHECK OK`；A4 冒烟（family×ampicillin×rf，61 s rc=0）证明 fail-closed 质量闸在 4070 通过 |
| D4 前置 | `zs_10` 三张分数表在 4070 重算与既有表**逐字节相同** → 分数与机器无关，D4 只需重跑 `zs_09`（证据留在 win4070 `logs/rf_canonical_20261102/D4_input_bytecheck/`） |
| 代码（复跑中再核） | 14:33Z 复查 win4070：HEAD 仍是 **3805f0f**、`git status --porcelain` 无 tracked 改动、四个已用脚本 sha 与 m4 逐一相同（fusion_07 `04803043428e`、fusion_08 `4224da6d25e2`、zs_09 `82ca997bc137`、early_warning_curve_eval `80acc2431d25`）。同时确认该机上有**另一个并发工作者**（9 个 untracked 文件，含 12:00Z 后新建的 `scripts/35_extract_gene_sequences.py`），这也是 4070 全程 `load average 34–39` 的来源；它没有改动任何 tracked 文件，故不影响本批 canonical 的代码前提 |
| 输入（复跑中再核） | 14:38Z 再比 8 个关键输入两机 sha 前缀：labels `38a5a4f6ea59`、features npz `83d7d9c21e05`、研究 A 参照 `8b6c30ddaf94`、zs 分数表 `2f9b1528665e`/`454ac75a14b9`/`e33792cfb620`/`74f19e0aca46`/`b52b25623d29` — **全部仍逐字节相同**（A4/D4/A4.1 运行期间输入未被改动）。A4 另外引用的四张参照表（`embed_baseline/paired_delta_vs_presence_time.csv 3c804faeada4`、`fusion_v2/paired_delta.csv ebc1d6213aae`、`stacking_v2/paired_delta.csv 99a83bb23007`、`gated_routing/paired_delta.csv 1bc03d6c51f3`）与 kmer 闸输入 `kmer_baseline/metrics.csv ec0a39334ec1` 也两机逐字节相同 → A4 不会因缺文件在收尾阶段崩 |
| 原位覆盖 | B4b/C4 脚本无 `--out-dir`，跑前已把 4070 上的 m4 本地副本快照到 `~/rf_canonical_snapshots/20261102/`（`reproduction_gates.csv` sha `cb49a8014ed5b695` 与 m4 本地记录一致，快照有效）；回传到 m4 时落 `results/*_canonical/`，不覆盖 m4 本地原目录 |

## 2. 七路差异摘要

判读规则：`diff_*` 只列**动过的数值格**；`verdict_flips_*` 只列显著性类别（sig+/sig-/ns）
翻转的格。行数不一致或键集不重合记为 `rowset_issues`（非零即需人工看）。

| 路 | 产物 | 对账状态 | 判读 |
|---|---|---|---|
| A4 | `results/gated_routing_v2_canonical/` | **仍在 4070 跑**（16:00Z：family 5,365 s + random 8,458 s 已出，剩 time/genome_clonal/era；实测倍率 3.23× m4 → 预计 19:50Z 落地） | 判读留空，落地后按 §6 第 7 条补。**落地前必须知道的一件事：era 那条闸是压线状态（0.97×tol），A4 有真失败概率，见 §3.2** |
| A4.1 | `results/gated_routing_v3_canonical/` | **排队中**（lane A 排在 A4 之后，`--a4-paired` 指向 canonical A4；预计 11-03 03:00Z） | 同上；若 A4 FAILED 则 A4.1 = `BLOCKED_DEPENDENCY`，**不许**拿 m4 本地 A4 顶 `--a4-paired`（§6 第 4 条） |
| B4a | `results/early_warning_canonical/` | **已到齐** | 66 格同键集，**2 格数值动**（全部是 Ec/ceftazidime 的 rf 与 logreg），max\|Δ\|=0.0077，**零显著性翻转**；`era_quality.csv` 零差异。**判据与结论未变**；动的格恰是 m4 侧本就标注「rf 不稳定」的那一格，且 logreg 同格也动 ~0.0009 → 说明跨机差异不只来自 rf 随机性，而是 bootstrap/RNG 层面的末位漂移 |
| B4a.2 | `results/early_warning_curve_canonical/` | **已到齐** | 四表合计 **19 格 / 57 数值 / 1 处显著性翻转**（`rowset_issues=0`）。按表拆：`paired_delta_curve.csv` 330 格同键集中 **10 格动**（39 数值，max\|Δ\|=0.219，翻转在这张表）；`arm_summary.csv` 4 格（`n_flips 4→3`、`n_reportable_flips 2→1` 等**计数列**，所以全路 max\|Δ\|=1.0 是计数而非量级）；`time_to_value.csv` 5 格（max\|Δ\|=0.744 = 年份锚点位移）；`curve_by_tier.csv` **零差异**。详见 §2.1 |
| B4b | `results/rescue_dose_response_canonical/` | **canonical 受阻**（步骤 `B4B` rc=1，未产出任何文件） | m4 本地 `reproduction_gates.csv` 94/99 PASS，5 个 FAIL 格**全是 rf**（tol 1e-06），最大漂移 Ec/ceftazidime 0.26365。4070 复跑在同一个闸上以**另一个模型**失败：33 个 logreg 硬闸里恰好 1 个不过（Ec/cefotaxime × TEM era 臂，Δ=6.67e-03），脚本 fail-closed 退出。这是本次最重要的发现，见 §4 |
| C4 | `results/irreducibility_canonical/` | **canonical 受阻**（步骤 `C4` rc=1，47.5 min，**未写任何文件**） | 死因不是 rf：k=0 复现锚（`REPRO_TOL = 1e-9`）里 **presence 位级一致（8.3e-17）、embedding 差 9.66e-04** → fail-closed「aborting without writing」。锚比的是 `era_matched/paired_delta_era_matched.csv`（m4 产物），同机容差跨机必炸，见 §4.3 |
| D4 | `results/zs_rescue_struct_canonical/` | **已到齐**（D4 步 rc=0，60 min） | **七路里最干净的一路：共有键逐位一致。** m4 那份 520 行（只有 logreg/xgb）与 canonical 前 520 行按 7 列键合并后 **max\|Δ\| = 0**（不是「小于某个 tol」，是 0.0）→ 差异**全部**是 canonical 多出的 rf 260 行（`rowset_issues=260` 即此，属预期的覆盖扩展，不是异常）。`zs_09` 的 1e-3 质量闸在 4070 上 **presence 24/24、embedding 24/24 全过，rf 也过**（证实 §4.3：闸的参照 `embed_baseline/…_vs_presence_family.csv` 本就是 4070 产物）。`profile_cells.csv` 另有 24 处 `NaN<->num`（rf 格的 `presence_margin` 与 5 个方案 Δ 从缺值变有值）+ 7 个真数值动（5 个 `rescue__*` 0→1 是 rf 格被补活的计数，另 2 个是 1e-9/1e-16 量级的求和顺序噪声）；`profile_strata.csv` 15 格 / 43 数值动、**max\|Δ\|=2 全在分层表的 n_low/n_high 计数列**——原因是 rf 的 4 格进入中位数二分，把 9/5 分成 7/7，属**分母构成变化**而非读数漂移。**零显著性翻转**。判读见 §5.2 |

## 2.1 B4a.2 的 `≤2015 / E. coli / ceftazidime / rf` 翻转（本次唯一判据级差异）

| | m4 本地代跑 | win4070 canonical |
|---|---|---|
| 嵌入臂 AUROC（点估计） | 0.879 | **0.675** |
| Δ(embedding − presence) | +0.235 | **+0.031** |
| ΔCI_lo | **+0.150（sig+ 翻盘）** | **−0.069（ns，不再显著）** |

连带读数（同一格引起的下游变化）：

- `arm_summary.csv` ≤2015 档 rf：可评/翻转/可报翻转 `8/4/2` → **`8/3/1`**，Δ 中位
  **+0.071 → −0.020（符号翻转）**；
- `time_to_value.csv` Ec/ampicillin rf `family_level_interp_cap` 2015.71 → 2016.46
  （晚 0.74 年），Ec/pip-tazo rf `delta_max` 0.621 → 0.578；
- md 叙述里唯一实质变化：≤2015 档 rf 摘要行；另一处「沿窗非单调」的 rf 回落幅度
  −0.847 → −0.799。logreg/xgb 的全部读数只动第 3 位小数以内，
  **md 的「一句话结论」（logreg pip-tazo 曲线）两版逐字相同**。

**成因判定**：不是输入换版本。两机 provenance 记录的 `features.sha256` =
`83d7d9c2…`、`features.cache_sha256` = `d1d95971…`、5 个 split npz sha、labels/inventory/
family/era 参照 sha **全部逐字节相同**，种子同样 (42,43,44)。所以这是**同输入同种子下的
跨机模型级不确定性**（点估计都动，说明差异发生在训练/求值而不是 bootstrap）。机制只是
假设、未证明：sklearn 树模型的并行归约与 BLAS 求和顺序随核数变化（4070 24 核 vs m4 10 核），
名次型 AUROC 在这种「test 侧阳性极稀」的格上会被微小打分扰动放大。

**漂移按模型分层**（已到的 B4a + B4a.2 六张表合并，110 格 xgb、110 格 logreg、110 格 rf 的曲线表 +
66 格的 B4a 表）：

| 模型 | 动过的格 | 最大 \|Δ\|（点估计类） | 判据翻转 |
|---|---|---|---|
| **xgb** | **0** | 0（逐位一致） | 0 |
| logreg | 8 | 1.3e-03 | 0 |
| **rf** | 12 | **0.219** | **1** |

→ 「rf 是唯一跨机不可复现的模型类」这次有了正向证据（xgb 在同表同规模下逐位一致），
不再只是推测。

**下游两张表的实际影响**（`diff_B4a_2_time_to_value_csv`、`diff_B4a_2_arm_summary_csv`）：

- `time_to_value`：唯一有叙事量级的位移是 **Ec/ampicillin × rf 的
  `family_level_interp_cap` 2015.713 → 2016.457（锚点后移 0.74 年）**；其余 4 格都在
  ≤0.07 年 / ≤6e-03 的抖动里（含 Ec/ceftazidime × logreg 锚点 −0.033 年）。
  也就是说「ampicillin 的 family 级可用时点」这个结论**在 canonical 下往后挪了近 3/4 年**，
  引用时必须改用 canonical 值并注明 m4 旧值。
- `arm_summary`：≤2015 档 rf 的 `n_flips 4→3`、`n_reportable_flips 2→1`、
  `median_delta +0.0709→−0.0199`（符号翻转即由 §2.1 那一格造成）；
  2011/2009 档 rf `max_delta` 各动 0.048/0.003；logreg 只有 2015 档 `min_delta` 动 −3.6e-04。
- `curve_by_tier`：**零差异** → 分层结论未动。



## 3. A4 / A4.1 判据统一口径（本报告主结论之一）

两套口径的差别**只在 `DEFAULT_NO_OOF`（路由回退到嵌入臂）的 R 格怎么计**：

- **fail-closed 口径**（脚本 md 自报口径，`fusion_07` 判据 1 定义行明写
  「ROUTE_FAILED / DEFAULT_NO_OOF 按丢失计」）；
- **CI 过零口径**（只看 `route ΔCI_lo>0`，把回退臂自己产生的增量也记给路由）。

m4 本地代跑侧的两套读数（`reconcile.py` 复算，已与脚本自报对齐）：

| 路 | 口径 | fail-closed | CI 过零 | R 格数 | canonical（4070） |
|---|---|---|---|---|---|
| A4 | 含 rf（全模型） | **5/10** | **8/10** | 10 | RUNNING，预计 11-02 19:50Z |
| A4 | 剔 rf（logreg+xgb） | 4/6 | 5/6 | 6 | 同上 |
| A4.1 | 含 rf（全模型） | **7/10** | 10/10 | 10 | 排队中，预计 11-03 03:00Z |
| A4.1 | 剔 rf（logreg+xgb） | 5/6 | 6/6 | 6 | 同上 |

**这张表的身份要写清楚**：前五列全部是 **m4 本地代跑**的读数（`reconcile.py` 复算，已与脚本自报
对齐）。canonical 列**目前是空的，且不是「暂时没填的 0」**——A4/A4.1 是本批唯一还没有 canonical
判据读数的两路，且它们的 canonical 化还各带一个结构性前提（A4：era 闸压线，§3.2；A4 脚本版本
与 m4 不同版，§3.1）。因此**在 canonical 落地之前，任何 A4/A4.1 的对外引用都应带
「m4 本地代跑」限定词**。

**已定论：`experiments/LOG.md:23` 的「A4 family 救援保持 8/10」不是另一个数据，而是 CI 过零
口径**（同段「12 声明式回退中 3 个仍保持救援」即差的那 3 格：Ec/ertapenem/logreg、
Ec/ertapenem/rf、Ec/meropenem/rf，见 `reconcile_summary.json` →
`A4:m4_local.all_models.fallback_credit_cells`）。A4 的产物 md 自报 5/10，A4.1 的表内引 A4
也是 5/10——两者一致；8/10 在任何现存产物文件里都不存在，只在 LOG 条目里。

canonical 到齐后：终值填本节，of-record 口径建议按「判据定义怎么写就怎么判」给
（即 fail-closed 为终值、CI 过零作披露值），并说明 A4.1 相对 A4 的增益是否仍在
剔 rf 口径下成立。

### 3.1 A4 这一路的比对不是纯跨机比对（必须先说明）

七路里只有 A4 的脚本在 m4 跑完之后又被改过：

| 路 | 产物记录的 `script_sha256` | 现版（3805f0f，两机一致） | 结论 |
|---|---|---|---|
| **A4** | `c3a68cdf…` | `04803043…` | **不同版** |
| A4.1 / B4b | `4224da6d…` / `abf3aee9…` | 同 | **同版**（可直接归因于机器） |
| B4a / B4a.2 / C4 / D4 | provenance 不记脚本 sha | — | **无法直接判定**；只能间接推：脚本在两机逐字节一致（§1），且 B4a/B4a.2 的结果形态（行数、列名、键集）与 m4 完全对齐、差异都在漂移量级内 |

旧版文本不可恢复：`git log` 显示 `fusion_07` 只有一个提交（3805f0f），
dangling blob 与全对象库都扫不到 `c3a68cdf`，4070 的 pull 前备份里只有 `zs_09`。
现版文件与 `scripts/__pycache__/fusion_07_….pyc` 记录的同尺寸（69175 B）文本一致，
所以那次改动是**改后尺寸不变的小改**，性质无法逐行确认。

另一个线索：`logs/fusion_07_a4.log` 末行是「1320 rows …  elapsed 7376s」（日志止于
11:35:23），而产物 `paired_delta.csv` 只有 **330 行**（5 split × 66），md/provenance 的
mtime 是 11:38——即产物很可能是一次 `--resume` 复用检查点的重写输出，而不是那份日志对应的
同一次跑。

**对判读的影响**：A4 的 canonical 与 m4 本地之差 = 代码版本差 + 机器差，两者不可分解；
所以 A4 这一路**以 canonical 为准**，m4 本地值只作历史参照，差异表只用于界定影响范围。
判据口径的比较（A4 vs A4.1）则在 canonical 机内部自洽：A4.1 的 `--a4-paired` 指向
canonical A4，两边同为 3805f0f + win4070。
量级基准：跨机漂移本身已由 B4a/B4a.2 测得（rf 最大 0.219、logreg ≤1.3e-3、xgb 逐位一致），
A4 差异表里超出该包络的格即可归因于代码版本，而不是机器。

同理，**A4.1 的 m4↔canonical 差异也是两部分**：本机机器差（fusion_08 脚本 sha 与现版一致
`4224da6d…`，可比）+ 上游输入差（m4 版 A4.1 读的是 m4 版 A4 的 `paired_delta.csv`，
canonical 版读的是 canonical A4）。因此 A4.1 差异表里超包络的格优先归因于上游 A4，
而不是 fusion_08 本身。

### 3.2 A4 自己的 fail-closed 闸是「压线」状态，落地前先看清（**结构性风险，不是等待问题**）

A4 在五个 split 跑完后有一组复现闸（`scripts/fusion_07_three_way_routing.py:1317`–`1333`，
`GATE_TOL = 1e-3` 在 `:130`），闸体 `scripts/fusion_06_gated_routing.py:748`–`801`。
四条参照里有一条比的是 **m4 产的表**：

| 闸 | 参照文件 | 参照产地 | 已实测的跨机偏差 |
|---|---|---|---|
| `presence_kmer_random_clonal` | `results/kmer_baseline/metrics.csv` | 两机逐字节相同（`ec0a39334ec1`），产地为 4070（10-27 产物） | logreg presence 位级/末位级 |
| `presence/embedding_family` | `results/embed_baseline/paired_delta_vs_presence_family.csv` | **4070**（10-24 11:30 产物） | 同机 → 极小 |
| `presence/embedding_time` | `results/embed_baseline/paired_delta_vs_presence_time.csv` | **4070**（两机相同 `3c804faeada4`） | 同机 → 极小 |
| `presence/embedding_era` | `results/era_matched/paired_delta_era_matched.csv` | **m4**（mtime 11-01 15:42，4070 上那份是我 11:51:43Z rsync 过去的） | **C4 在同一条参照上实测 logreg embedding 差 9.66e-04** |

`era` 那条是 **0.97 × tol**：过，但是侥幸而不是稳健（闸只比 logreg 的 presence/embedding 臂，
不比 rf）。两个方向的先例都在：B4b 在 era 臂的同一格（Ec/cefotaxime/TEM）上 logreg 动了
6.67e-03（那是 `multi_family_holdout` 参照、tol 1e-06），C4 在 `era_matched` 参照上动了
9.66e-04（tol 1e-09）。**所以 A4 有真失败概率**，失败也只可能失败在 `era` 这一条上。

后果链是确定的：A4 FAILED → lane A 的 `run_step` 返回非零 → `block_step A41`
（A4.1 记 `BLOCKED_DEPENDENCY`，**不会**拿 m4 本地 A4 顶 `--a4-paired`，laneA.sh 与 §6 第 4 条
都是这么写的）。

**这条风险对 A4.1 同样成立，而且与 A4 相关**（15:45Z 补核）：`fusion_08` 用的是**同一组参照默认值**
（`DEFAULT_GATE_ERA = results/era_matched/paired_delta_era_matched.csv` 在 `scripts/fusion_08_zs_veto_routing.py:106`，
`GATE_TOL = 1e-3` 在 `:122`；fusion_07 对应 `:115` / `:130`），闸体同样是 `fusion_06:772`。
由于闸只比 **logreg 的 presence/embedding 臂**，A4 与 A4.1 的 era 腿比的是**同一条臂在同一个参照上的同一个量**
→ 两路的成败高度相关：**A4 过 → A4.1 大概率也过；A4 败 → A4.1 会被 `block_step` 挡下根本不跑**。
所以「等 A4 落地」不只是拿它的读数，也是在替 A4.1 做一次预演。

此时正确做法**不是**换参照或放宽 tol（那是改闸），而是二选一：
(i) 先在 4070 复现 `era_matched` 这张参照表（它自己也是评测产物，复现后 A4/B4b/C4 三条
的锚就同产地了），再重跑 A4/A4.1/B4b/C4；(ii) 承认这四条（A4.1、B4b、C4 加上 A4 的 era 腿）
在本协议下没有 canonical 读数，of-record 用 m4 版并写明限制。这两条都要主 agent 定，
我没有替它选。

**8/10 的来源：两个候选解释，都无法证实**。（i）口径解释：现存产物上复算
5 + 3 个 `DEFAULT_NO_OOF` 回退格 = 8，所以 8/10 可能只是把回退格记功给路由的另一种口径；
（ii）**更可能**的解释：`logs/fusion_07_a4.log` 那次跑（1320 行、elapsed 7376 s、日志止于
11:35:23）与磁盘上的产物（330 行、mtime 11:38）**不是同一次跑**——产物是之后一次改写，
更早那版的 summary 已被覆盖，LOG 的 8/10 很可能就是抄自被覆盖的那一版。
两种解释下，现存产物都只能复算出 5/10（fail-closed）与 8/10（回退记功），
所以**终值按现行脚本定义报 fail-closed 那一列**，8/10 作为披露值并注「不可由现存产物直接支持」。


## 4. B4b：canonical 复跑被 fail-closed 复现闸挡下（这是结论，不是遗漏）

### 4.1 事实链

1. 4070 步骤 `B4B`（12:39:58Z → 13:10:36Z，30.6 min，rc=1）日志只有两行：
   `[gate] headlines OK (8 checks)` → `reproduction gate FAILED (logreg): 1 [...]`。
2. 失败的那一个闸：`family_era_matched_tem / Escherichia coli / cefotaxime / logreg`，
   `mean_contrib = −0.27777777777777785`，`stored_delta = −0.27110426648414326`，
   `abs_diff = 6.6735112936346e-03`；阈值是 `REPRO_TOL = 1e-06`
   （`experiments/rescue_dose_response_eval.py:67`）。
3. 闸的语义（`experiments/rescue_dose_response_eval.py:690`–`718`）：把逐基因组贡献的均值
   （按构造应等于该格的 `delta_auroc`）与**已存参照**
   `results/multi_family_holdout/paired_delta_multi_family.csv` 对比；只有 `PRIMARY_MODEL =
   logreg` 不过才 `raise SystemExit`，rf/xgb 不过只记成软差异。4070 因此在写出任何产物之前退出。
   `len(failed) == 1` 是全部 33 个 logreg 硬闸里的 1 个。
4. **不是漏同步**：脚本消费的全部输入两机逐字节相同——labels `38a5a4f6ea59`、
   inventory `0b8a4f4b9a09`、features npz `83d7d9c21e05`、`bla_variant_labels.csv
   a3de01d34017`、`allele_seqs.fa 27fcb06edfa0`、四臂 split npz 与 stored csv（含
   `paired_delta_multi_family.csv 99f60ac9c554`）；仓库同为 `3805f0f` 且工作树干净，
   脚本与它 `load_script` 进来的依赖脚本都是同一份。
5. 差的性质（可验算）：该格 `n_test_R = 18`、`n_test_S = 1948` → 配对比较
   `18 × 1948 = 35,064` 对。`abs_diff × 35,064 = 234.000000000003`；
   `stored_delta × 35,064 = −9506`、4070 重算 `× 35,064 = −9740`，三者都是精确整数。
   → 两机之差**不是末位浮点抖动**，而是**恰好 234 对比较的严格不等号取向不同**
   （占 0.667% 的对）。AUROC 差这个统计量对「近平分」是断变的：BLAS 与线程数不同
   （m4 = Apple M4 10 核；4070 = 24 核，跑时 load 37）足以把近平分推到另一侧。
6. 与本次其他路的观测一致：B4a 动的 2 格里也含 logreg（Ec/ceftazidime，≈9e-04），
   B4a.2 里 logreg 动 8 格 ≤1.3e-03。所以**logreg 跨机并非逐位可复现**，只是幅度小；
   本格 6.7e-03 之所以致命，是「1e-06 硬闸 × 断变统计量」的组合。
7. rf 侧还有个更硬的事实：m4 那 5 个 FAIL 是**同机重跑**对比自身 stored 值仍不过
   （max 0.2636）→ rf 的不可复现是跨 run 的，不只是跨机（机制只是假设：
   joblib/loky 自适应 worker 数改变并行归约顺序，未证实）。xgb 在 m4 自比对 max 1.1e-16
   → 逐位确定。漂移分层因此是 **xgb 确定 / logreg 近确定（本格例外）/ rf 跨 run 不确定**。
8. 观测条件（决定「canonical」该怎么读）：本次在 4070 上跑时 `load average 36–39`
   （24 核、6 个登录用户，A4/C4/D4 同时挤在机上），即 canonical 机本身处于**超订**状态。
   结合第 7 点，对 rf 而言「canonical」只能读作「产自 rf 的 canonical 机」，**不能**读作
   「跨 run 位级稳定的读数」；要稳定读数得固定线程/归约（`OMP_NUM_THREADS`、`n_jobs=1`
   一类），那是改执行口径，我没有动。此点须进 §0 的 of-record 建议。

### 4.2 边界与影响

- **B4b 没有 canonical 产物。** 我没有放宽 `REPRO_TOL`、没有改闸、没有用 `--models`
  绕开 logreg 硬闸（那会改预注册语义）。重跑同输入同代码只会得到同一失败，故未重试。
- 4070 上 `results/rescue_dose_response/` 未被半成品污染：目录 mtime 仍是 11:51Z 同步时刻，
  两机同名文件 24 个全部逐字节相同（sha 前缀一一比对），4070 只少 `per_genome_scores.csv`
  及其 `.sha256`——那是该步骤的**输出**（体量大，同步时未带），不是输入。快照在
  `~/rf_canonical_snapshots/20261102/`。
- B4b 的 of-record 状态只能二选一（**须主 agent 决定**）：(a) 维持 m4 那版为唯一 B4b
  产物，其 `canonical_status` 保持 `pending_canonical_win4070`，并把「4070 复跑触发
  logreg 硬闸失败」写成已知限制；(b) 明确把复现闸口径从「绝对差 ≤ 1e-06」改成「配对
  翻转对数 ≤ 阈值」再重跑——这是改语义，必须先改脚本并留痕。
- 连带影响可控：`irreducibility_eval.py`（C4）的输入清单里没有 `results/rescue_dose_response`
  （已 grep 全量 `REPO / "..."` 路径），所以 B4b 受阻不污染 C4；D4 的闸是 `--gate-tol 1e-3`，
  比 B4b 宽三个量级，两路可照常产出 canonical 数值。
- 顺带记录：4070 的 `results/kmer_baseline/` 与 m4 有 3 个文件内容不同
  （`kmer_recon_vs_presence_random.csv`、`metrics_kmer_recon_random.csv`、`recon_stats.json`）
  且少 2 个文件，属两机各自历史遗留；C4 只读其中 `reconstructed_allele_seqs.fa`
  （两机相同 `690ab33d7e6a`），其余不是本次任何步骤的输入。

m4 本地那 5 个 rf FAIL 格的逐格对照见 `RECONCILIATION_tables.md` §3。

### 4.3 B4b 与 C4 同因：锚参照的**产地**决定这一路能不能在 4070 上跑出来

C4 也在同一个位置 fail-closed 退出（`experiments/irreducibility_eval.py:143`
`REPRO_TOL = 1e-9`，闸在 `:1064`–`1070`），日志：

```
k=0 reproduction FAILED: {"n_ok_cells_compared": 21,
 "max_abs_diff_presence": 8.326672684688674e-17,
 "max_abs_diff_embedding": 0.0009661286656058587,
 "n_train_mismatches": 0, "tolerance": 1e-09, "ok": false} — aborting without writing
```

把它和 §4.1 合起来看，根因不是 rf，而是**「锚参照产自哪台机」**：

| 路 | 复现锚比的参照表 | 参照产地（证据） | 锚容差 | 4070 上能否通过 |
|---|---|---|---|---|
| B4b | `results/multi_family_holdout/paired_delta_multi_family.csv` | **m4**（4070 原本没有；我 11:51:43Z 才从 m4 拷去，4070 侧 mtime = 拷贝时刻） | 1e-06（logreg 硬） | **不能**（实测 6.67e-03） |
| C4 | `results/era_matched/paired_delta_era_matched.csv`、`results/head_start/curves.csv` | **m4**（同上，11:51:43Z 拷入） | 1e-09 | **不能**（实测 9.66e-04） |
| D4 | `results/embed_baseline/paired_delta_vs_presence_family.csv`（研究 A canonical） | **win4070 本机**（4070 侧 mtime 2026-10-24T03:25:46，早于我所有同步；且 `results/zs_rescue/provenance.json` 记 `"machine": "lessray-JiguangX-Series-GM6AQ7C"` = 4070 主机名） | 1e-03 | **应能通过**（同机复现） |
| B4a / B4a.2 / A4 / A4.1 | 无数值复现锚（只有标签/输入 sha 自洽） | — | — | 能（落地并带跨机漂移） |

产地证据（mtime，两机对比）：m4 侧三个 m4 参照分别是
`era_matched/paired_delta_era_matched.csv` 2026-11-01T15:42:00、
`multi_family_holdout/paired_delta_multi_family.csv` 2026-11-01T19:43:05、
`head_start/curves.csv` 2026-11-01T22:07:18；它们在 4070 侧的 mtime 一律是
2026-11-02T11:51:43Z（我 rsync 的时刻，且 4070 之前没有这些文件）。
研究 A 参照 `embed_baseline/paired_delta_vs_presence_family.csv` 在 4070 侧 mtime
2026-10-24T03:25:46、在 m4 侧 2026-10-24T11:30:34（晚 8 小时）→ 产地方向明确是 4070 → m4。
两机该文件 sha 前缀相同（`8b6c30ddaf94`）。

三点结论：

1. **logreg 在「冻结 embedding + 小测试集」的格上跨机不是位级可复现**，实测偏差
   9.5e-04（B4a）、1.3e-03（B4a.2）、9.7e-04（C4 的 k=0 锚）、6.7e-03（B4b，等于 234 对
   比较翻转）。presence 侧本次位级一致（8.3e-17），说明漂移集中在 embedding 打分/排序路径。
   机制仍是假设：两机 BLAS/线程数不同（m4 = Apple M4 10 核；4070 = 24 核）导致近平分的
   严格不等号取向不同。
2. 这两个脚本自己的文档就写了锚是**同机**检验——`experiments/irreducibility_eval.py:57`
   原文「must reproduce results/head_start/curves.csv within 1e-9 **(same box)**」。
   把参照从 m4 拷到 4070 去「跨机复现」，用法上就超出了锚的设计前提；1e-09/1e-06 也不是
   为跨机准备的。项目别处（`zs_09` 的 1e-03、D2/D4 的「max |Δ| ≤ 5e-4」）已经默认容忍
   ~1e-3 量级 → **口径不一致，这是要主 agent 定的事**，我没有动任何 tol。
3. 因此「rf 的 canonical 复核」这件事，在 B4b/C4 这两路上**结构性做不到**：不是等得够久
   或算力够的问题，而是这两路的 fail-closed 锚要求跨机位级一致。能给出 canonical rf 数值的
   只有无数值锚的路线（A4/A4.1/B4a/B4a.2）与锚在本机的路线（D4）。
4. 反过来看 A4/A4.1 为什么**有机会**过闸（等它们落地后核实）：`fusion_07` 的复现闸
   `presence_embedding_gate_paired`（`scripts/fusion_06_gated_routing.py:772`–`801`）只比 **logreg** 的
   presence/embedding 两条臂，且 `GATE_TOL = 1e-3`（`scripts/fusion_07_three_way_routing.py:130`）
   ——比 B4b 的 1e-06、C4 的 1e-09 宽三到六个量级。它比的两张参照里，family/time 是
   `embed_baseline/paired_delta_vs_presence_*.csv`（**4070 本机产物**）→ 同机复现应位级通过；
   只有 era 用 `era_matched/paired_delta_era_matched.csv`（**m4 产物**），而 C4 实测这条参照上
   embedding 侧最大偏差正是 **9.66e-04 = 0.97 × tol** → **压线通过，属侥幸而非稳健**。
   若 A4 落地时 era 闸仍过，则 `paired_delta.csv` 的 schema 与 m4 可逐格对齐（当前代码写出的
   `paired_delta.csv` 是 `frame[feature_set=="route"]` 的 33 列宽表，与 m4 那份 330 行同构；
   日志里的「264 rows/split」是内部长表与检查点，不是交付表，见 `scripts/fusion_07:1347`–`1359`）。

## 5. C4 协议天花板 / D4 14/14

逐格对照见 `RECONCILIATION_tables.md` §4/§5；本节只写判读。

### 5.1 C4：m4 侧基线（canonical 到齐后逐项判是否成立）

`results/irreducibility/oracle_summary.csv` 的三行 macro（gap 约定 = `embed0 − ceiling`，
**正 = 天花板低于嵌入读数**，即「连乐观择优的协议上界都追不平 embed0」）：

| scope | embed0_logreg | ceiling_protocol | 驱动模型 | gap_protocol | ceiling_full | gap_embed0_minus_ceiling |
|---|---|---|---|---|---|---|
| macro_all | 0.453659 | 0.747855 | logreg;rf;xgb | −0.294196 | 0.815971 | −0.362312 |
| **macro_leading_logreg** | **0.637808** | **0.608685** | **rf** | **+0.029123** | 0.726377 | −0.088569 |
| macro_leading_xgb | 0.409982 | 0.696810 | logreg;rf;xgb | −0.286828 | 0.772223 | −0.362241 |

**唯一的正 gap 落在 `macro_leading_logreg`，而它的天花板由 rf 驱动**——rf 恰是本次已证实
唯一跨 run 都不确定的模型（§4.1 第 7 点、B4a/B4a.2 全部漂移都在 rf）。+0.029123 这个数
本身也在 `--gate-tol` 之外没有保护。所以 canonical 必须逐项确认：

1. `gap_protocol` 在 canonical 下是否仍 > 0（若转负，「协议天花板低于 embed0」这条**不成立**，
   不可约性叙事要改）；
2. `ceiling_protocol_model` 是否仍等于 rf（若换模型，说明该读数只是 rf 抖动的产物）；
3. `ablation_channels.csv` / `channel_fullscan.csv` 里 rf 行的 Δ 与 logreg/xgb 行是否逐位复现
   （xgb 预期逐位一致，logreg 预期只动 ~1e-3 量级，rf 预期动 1e-2 以上）；
4. 附带口径提醒：`ceiling_logreg`（只用 logreg 择优的天花板）= 0.394123，远低于 embed0
   → 与第 1 条合起来读，「追不平」并不依赖协议天花板。

### 5.2 D4：14/14 口径（canonical 已到齐，判读结论**不变**）

**判据点逐条回答（这三个是任务指定的观察点）**

1. **rf 是否过 `zs_09` 的 1e-3 质量闸：过。** 4070 日志 `logs/rf_canonical_20261102/D4.log`
   = `[gate] presence 24/24, embedding 24/24`，且 D1 一致性闸 `[d1-gate] 14 edge cells
   within 1e-06`（m4 那次只能给 10 格）。原因即 §4.3：两张锚表
   （研究 A `embed_baseline/paired_delta_vs_presence_family.csv`、D1
   `results/zs_rescue/paired_delta.csv`）的 provenance `machine` 都是
   `lessray-JiguangX-Series-GM6AQ7C` → 同机比同机，1e-3 / 1e-6 都过。
   m4 侧当初 rf 根本没进 `--models`（偏差 aztreonam 0.047 / cefotaxime 0.183 /
   ceftazidime 0.264，见 `results/zs_rescue/cross_machine_rf_probe.csv`，
   跑则 fail-closed 必断）→ **m4 那 10 格是「rf 缺评」，不是「rf 评了但不好」**。
2. **五个方案的 `n_rescued/14` 是否从 `3/2/1/0/0` 上升：上升，但每个方案都只 +1。**
   canonical = `indep_ambdist 1 / indep_ambloop 2 / indep_ctxm14dms 1 /
   indep_esmc-600m 4 / joint_esmc-6b 3`，脚本自动表（14 分母）= `0/1/0/3/2` → `1/2/1/4/3`。
   **这 +1 不是五个独立增益，是同一个格被补齐**：`diff_D4_profile_cells_csv` 显示动掉的
   `rescue__*` 全部落在 `ceftazidime / rf` 一行（五个方案各 0→1），而 rf 的另外三个边缘格
   （aztreonam / cefotaxime / ceftriaxone）在五个方案下**都是 ·**（不显著）。
3. **是否突破 D2 的 4/14：没有。** canonical 最好仍是 `indep_esmc-600m` = **4/14**，与 D2
   canonical（同一 14 格分母、三模型齐跑）**持平**；D1 基线 `joint_esmc-6b` 3/14 也持平。
   → **m4 手写说明 §4 的结论「换信息源（结构邻域注释 / 跨家族 DMS 实验先验）在本 family 折
   不能突破 4/14」在 canonical 14/14 口径下继续成立**，而且现在是被同分母直接对表证实的：
   新臂 `ambloop 2` 与 `ambdist/ctxm14dms 各 1` 相对 D2 基线 `esmc-600m 4` 的排序**未变**。

**为什么「不能突破」的结论没有因 rf 补齐而翻**：rf 补齐的那一格 `ceftazidime/rf` 是
**所有五个方案同时**补活的（Δ 从 −0.242 抬到 +0.257 ~ +0.304，CI_lo 全 > 0）——即它是
一个「任何 zs 先验都能救」的格，不携带**方案间判别信息**。所以五路同加 1 分，
相对次序一格未动。真正区分方案的读数（`indep_esmc-600m` 独家救活的
`ceftazidime/logreg` +0.176、`meropenem/logreg` +0.585，以及 `ambloop` 独家救活的
`aztreonam/logreg` +0.275）都在 logreg 腿上，两机逐位一致。

**差异分层（与 §0 第 1 点互相印证）**

- `paired_delta.csv`：**共有键 520 行数值位移恰为 0.0**（不是「小于容差」，是逐位相等）
  → 本路 logreg/xgb 跨机位级一致，是全批次最干净的一路。差异**只**是 canonical 多出的
  rf 260 行（`rowset_issues=260`，预期，见上）。
- `profile_cells.csv`（14 行同键集）：5 个真数值动 = `ceftazidime/rf` 的五个 `rescue__*`
  0→1；2 个是 `presence_margin` 末位浮点（1.3e-09 / 2.8e-16，求和顺序）；
  **24 处 `NaN<->num`** = 4 个 rf 格的 `presence_margin` 与 5 个方案 Δ 由缺值变有值
  （m4 未跑 rf 的直接后果）。
- `profile_strata.csv`（35 行同键集，15 格 / 43 数值动，max|Δ|=2）：动的全是**分层计数的
  分母构成**，不是读数漂移——`presence_margin` 的二分从 `9 low / 5 high` 变 `7 / 7`
  （rf 四格进入中位数），`n_rescued_*` 相应挪 1。`status` 列两版**完全一致**
  （OK 15 / DEGENERATE 20），`mean_seqdist`/`mean_wt_identity`/`mean_n_alleles`/`mean_n_oov`
  四个恒定特征照旧 DEGENERATE。分层表本身是描述性、不作显著性声明（md 原文如此）。
- **零显著性翻转**（三张表 `verdict_flips=0`）。

**引用时必须知道的两个坑**

- m4 手写说明 `results/zs_rescue_struct/zs_rescue_struct.md` §4 的表分母是**实评 10 格**
  （`3/2/1/0/0`）且 `mean Δ_OK(16)`；canonical 自动表分母是 **14** 且 `mean Δ_OK(24)`。
  两张表**不可混引**。canonical 落地后应引用自动表（14/14 口径），手写那份保留原文
  + 状态指针（脚本不会重生成它，见 §6 第 6 条）。
- 自动表里 `mean Δ_edge` 一列整体从 −0.132/−0.098/−0.130/+0.002/−0.015 抬到
  −0.078/−0.051/−0.074/+0.017/+0.005，**是 rf 四格补进均值的结果**（分母 10→14），
  不是任何既有格变好。引用「结构臂 mean Δ_edge 为负」这条时，canonical 值仍是负的，
  结论方向不变。

## 6. 遗留

1. **多 seed（45-49）收窄 ampicillin/xgb 与 pip-tazo/rf 两格 CI：未跑，且不是忘了。**
   `fusion_07_three_way_routing.py:1218` 与 `fusion_08_zs_veto_routing.py:1391` 是硬门：
   `seeds must stay (42, 43, 44) (pre-registered contract)`，`n_boot` 同钉 10000。
   加 seed = 改预注册口径，须主 agent 决定；决定后命令见 `RELAY_NOTES.md` §4.1。
2. D4 的 ProSST 臂不在本次范围（属 m3 的 LoRA/ProSST 长跑，未碰）。
3. CSV 内的 `canonical_status` **数据列**未改写（那是脚本输出的数据，改了会与脚本不可复现
   一致）；canonical 状态以目录级 provenance + 各 md 顶部状态块为准。残留标签清单见
   `annotate.py` dry-run 报告。
   **两处 `pending_canonical_win4070` 是故意留着的，不是漏改**：
   `results/zs_rescue_prosst/`（rf 臂根本没跑，属 m3 的 ProSST 长跑范围）与
   `results/rescue_lineage/`（B4b.2 谱系目录，不在本次七路清单内，且它的上游 B4b 已受阻）。
   `annotate.py` 的 `TARGETS` 只列七路目录，所以这两处不会被触碰——这是设计而不是一次失败。
4. 若 A4 FAILED，A4.1 会是 `BLOCKED_DEPENDENCY`（fail-closed），此时**不要**用 m4 本地 A4
   顶替 `--a4-paired`。
5. **B4b 无 canonical 产物**（§4）：of-record 走向须主 agent 二选一（维持 m4 版 + 记限制，
   或改闸口径后重跑）。我未重跑、未放宽 tol。
6. D4 的手写研究说明 `results/zs_rescue_struct/zs_rescue_struct.md` 是 m4 侧人工产物，
   脚本不会重生成它 → canonical 目录里没有对应物。14/14 口径以 canonical
   `zs_rescue_eval.md` 的自动表为准；那份手写说明保留 m4 原文（含 10/14 与 rf NA 的叙述），
   只加指针，不改写。

7. **A4 / A4.1 落地后的机械化收尾清单（交给下一个接手者，15:50Z 写）**

   `wait_and_deliver.sh`（或直接手跑 `deliver.sh`）会把机械部分全做完：回传（只对
   `status=DONE` 的步）、`reconcile.py` 双口径复算、`report_md.py` 重写
   `RECONCILIATION_tables.md` 的 §2 判据表与 R 名单变化、`annotate.py --apply` 改标签并重签
   sidecar。**它不做的只有本文件（`RECONCILIATION.md`）的叙述部分**，需要人工补三处：

   ```bash
   cd "/Users/lessray/Desktop/kimi code/amr-plm"
   bash logs/rf_canonical_20261102/tools/deliver.sh    # 幂等
   # 读数：A4 / A4.1 各两口径 + 差异总量
   .venv/bin/python - <<'PY'
   import json
   s = json.load(open("results/rf_canonical_v20261102/reconcile_summary.json"))
   for t in ("A4", "A4.1"):
       for k in (f"{t}:m4_local", f"{t}:canonical"):
           if k not in s: print(k, "未到齐"); continue
           for sub in ("all_models", "logreg_xgb_only"):
               r = s[k][sub]
               print(k, sub, "fail-closed", r["rescue_rate"], "| CI口径",
                     r["rescue_rate_ci_convention"], "| reg f/r/t",
                     r["family_route_regressions"], r["random17_regressions"],
                     r["time_regressions"], "| 判据1", r["criterion_1_pass"],
                     "判据2", r["criterion_2_pass"])
       print(t, "totals", s.get(t, {}).get("totals"))
   PY
   # A4 的闸记录（核 §3.2 的 era 预言）：gates.*.abs_diff 最大值与 pass 数
   .venv/bin/python - <<'PY'
   import json
   for d in ("gated_routing_v2_canonical", "gated_routing_v3_canonical"):
       base = d.replace("_canonical", "")        # 脚本内文件名是硬编码的 v2/v3
       f = f"results/{d}/{base}_provenance.json"
       try:
           p = json.load(open(f))
       except FileNotFoundError:
           print(d, "未落地"); continue
       for g, v in (p.get("gates") or {}).items():
           worst = max((abs(c["abs_diff"]) for c in v if isinstance(c.get("abs_diff"), (int, float))), default=None)
           print(f"{d} {g}: n={len(v)} pass={sum(1 for c in v if c.get('pass'))} max|abs_diff|={worst}")
   PY
   ```

   补写三处：① §2 表格 A4 / A4.1 两行（照 D4 行的写法：先给「共有键 max|Δ|」，再拆
   `rowset_issues` 的来源）；② §3 表的 **canonical（4070）** 列（现在写的是
   `RUNNING，预计 11-02 19:50Z` / `排队中，预计 11-03 03:00Z`）+ 「剔 rf 下 A4.1 是否仍占优」
   的判定；③ §0 的「**of-record 建议**」块第 1、2 条改成 canonical 终值，并据 era 闸实测结果
   更新 §3.2（过了就写成「压线通过，实测 abs_diff = X」；败了就整节改成
   「A4/A4.1 与 B4b/C4 同属结构性受阻」，并把 §2 两行改成「canonical 受阻」）。
   若 A4 落地而 A4.1 仍在跑，**不要**在 §3 里把 A4.1 的 canonical 列写成空或估值——留
   「RUNNING，ETA 见 §0.1」即可。
