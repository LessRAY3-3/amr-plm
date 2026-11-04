# B4b.2b TEM 新轴盲态预注册确认计划（plan-only，冻结版）

**状态：计划冻结；确认跑未执行（plan-only）。** 本文件落盘后：
- **假设 / 判据 / 排除 / 数据面 / 推断设计**不再修改；
- **代码 sha256 为占位符**（分析脚本后补），确认跑前必须把占位符替换为
  当时脚本的实际 sha256，并在本文件「修订记录」留痕（仅哈希与脚本路径，
  不动统计设计）；确认跑 fail-closed 校验：本计划必须存在且内嵌**当前**
  脚本 sha256，不匹配即拒绝运行——与 `prereg_rescue_confirm.md` 同款纪律。

**冻结时间**：2026-11-02（m4air 本地；plan-only，未揭盲任何新确认结果）。

**分析代码（占位，后补时更新）**：
- 路径（计划预定）：`experiments/rescue_tem_newaxis_eval.py`
- **代码 sha256（实值，回填于确认前）**：`8d3382381f9a1a5d4ad3dd53553d0c72cd1d231d2b982c72face2c1fcd91935e`
- 纯逻辑 helper 由 `tests/test_rescue_tem_newaxis.py` 以 subprocess
  `--self-check` 覆盖（不动 `test_ci_hygiene.py` 白名单）。

**修订记录**：
- 初版（2026-11-02）：计划建立；代码未写，哈希占位 `PENDING_CODE_SHA256`。
  修订仅允许：① 填入真实 script sha256；② 脚本路径若变更则同步路径字段。
  **除此以外本计划不再修改。**
- 修订1（2026-11-04，确认跑之前）：占位符 `PENDING_CODE_SHA256` 替换为脚本
  实值 `8d3382381f9a1a5d4ad3dd53553d0c72cd1d231d2b982c72face2c1fcd91935e`；
  脚本路径按计划预定不变。脚本定稿：`--self-check`（subprocess 双
  hash-seed）通过；ruff（E4,E7,E9,F / line-length 100）在 .venv 与
  .venv-ci 均通过；`tests/test_rescue_tem_newaxis.py` 在 .venv 与 .venv-ci
  各 1 passed；CI 层 `.venv-ci/bin/pytest -q -m "not slow"` 693 passed /
  7 skipped；`--mode preflight` 结构门 15/15 PASS（含 TEM 臂 9 个 OK 格
  headline 复现 max|diff|=5.551e-17、rescue_contrib 重算一致性
  1.110e-16）；run_confirm 写路径在仓内合成面 dry-run 端到端通过。
  假设/判据/排除/数据面/bootstrap 推断设计零改动；确认半（half=1）的
  结局-轴关联此前未被分析过。此后计划与脚本均不再修改。

---

## 1. 背景：为什么换轴

B4-2（`results/prereg_confirm/`）以 **`mean_n_mut`** 为 TEM 臂主轴做了
盲态确认：形式 **PASS**（β=+0.1603，CI 全正），但同时记录了**轴退化**——
TEM OK 面上 `mean_n_mut` **median=0、约 94% 基因组为 0**、
Spearman≈0.10、shape=`no_clear_dose_response`（见 `deviations.md` 判定附注、
`results/rescue_dose_response/dose_response_report.md` §2/§4）。
形式 PASS 不宜解读为干净的剂量-反应；n_mut 在 TEM 臂几乎无变异度，
斜率 CI 全正更多反映「零堆上的残差结构」而非新颖度梯度。

B4b.2a 谱系目录（`results/rescue_lineage/`）进一步显示：TEM 正救援质量
由 **TEM-1（n_mut=0）** 主导，**IRT/ESBL 功能改变类等位**（TEM-30/33/40、
TEM-12 等，n_mut 多为 1）在 per-genome 尺度上平均贡献更高——
**等位身份 / 功能类**携带信息，而 **n_mut 标量轴在 TEM 退化**。

因此本计划正式检验：**用 presence-margin 与谱系（等位/功能类）one-hot 轴
替代退化的 n_mut 轴后，TEM 臂「新颖度/谱系 → 救援贡献」的剂量-反应
是否成立。**

**新在哪、旧在哪（诚实标注）**：

| 层面 | 是否新 | 说明 |
|---|---|---|
| 轴定义（presence_margin / 谱系 one-hot） | **新** | B4-2 主轴只有 mean_n_mut；本计划预指定的新轴 |
| 分析面（TEM OK 格 × half1） | 与 B4-2 同面 | cell-level 非独立于 B/B2/B3/B4-2；genome-level 仍是同半分 resample |
| 标签 / 嵌入 / presence 分数 | 复用 | 冻结 labels、B4-1 `per_genome_scores` 中的 in-run presence/embedding 分数 |
| 确认结果 | **尚未产生** | plan-only；禁止在本计划冻结前跑 `--mode confirm` |

判定措辞必须带后缀：**cell-level 非独立、genome-level resample（与 B4-2
同 half1 面、不同轴）**。

---

## 2. 假设（冻结）

记分析单元为 TEM 臂 OK 格内的 half1 per-genome 行；
结局 `rescue_contrib`（与 B4-1/B4-2 相同：pairwise AUROC 翻转贡献，
格内均值 = 该格 ΔAUROC）；协变量一律**格内去均值**（cell = species|drug）。

- **H1（主，轴 A = presence_margin）**：
  `presence_margin = |score_presence − 0.5|`
  （in-run presence 分数，**不使用测试标签**；与 `fusion_07_three_way_routing`
  的 `presence_margin` 定义一致，取自 B4-1 已存 `per_genome_scores.csv`）。
  格内去均值后，`presence_margin → rescue_contrib` 的斜率 **β_m ≠ 0**。
  **方向不预设为正**（探索面 Spearman 为弱负且分箱非单调，见 §7 动机注）；
  主判据为**双侧**「信号 / 无信号」，方向照实报告。

- **H2（主，轴 B = 谱系 one-hot）**：
  将 test 基因组携带的**留出家族 TEM 等位**编码为功能类 one-hot（见 §3
  编码），对照基线类 = `broad_spectrum`（含 TEM-1 与其它 broad 注释）。
  至少一个非基线类的格内去均值类效应联合检验拒绝
  「所有类效应 = 0」（bootstrap 版联合 CI / 下述 §3 判据）。
  **方向不预设**：IRT/ESBL 类效应可正可负，照实报告。

- **H3（次，描述性）**：
  `mean_n_mut` 在同一 half1 面上按 B4-2 原判据重述（只作对照，不进门），
  预期仍退化（median=0）；用于对照「换轴前后」而非翻案 B4-2。

- **H0（零假设）**：
  - H0a：β_m = 0（presence_margin 无信号）；
  - H0b：全部非基线谱系类效应 = 0（谱系 one-hot 无信号）。

**本计划不检验、不声称**：CTX-M/SHV 臂的新轴（它们的 n_mut 轴未退化，
B4-2 为 FAIL_OPPOSITE，属另一问题）；等位功能 → 表型因果；
跨实验独立复现。

---

## 3. 判据（冻结）

**分析单元**：`family_era_matched_tem` × `status==OK` × `model==logreg`
× **`half==1`**（`sha256(genome_id)` last byte % 2 == 1，与 B4-1/B4-2 同
公式）。NaN 轴按轴 mask（见排除 §4.2）。

**模型**：canonical = **logreg**；rf/xgb 不进 verdict，可作
`secondary_descriptive` 且标 `pending_canonical_win4070`。

### 3.1 轴 A：presence_margin（主）

1. 估计 = 格内去均值 OLS 斜率 β_m（单变量）；
2. 推断 = **格内分层 bootstrap**（每 cell 内有放回重抽基因组，
   **B = 10,000，seed = 42**）95% CI；
3. 判定（双侧）：
   - **SIGNAL** ⇔ CI 全在 0 的同一侧（CI_lo > 0 或 CI_hi < 0）；
     方向字段记 `positive` / `negative`；
   - **FAIL_NULL** ⇔ CI 跨 0 或不可估（n 不足 / 轴在 half1 上退化：
     IQR = 0 且非零值占比 < 5% 时直接 `FAIL_NULL_DEGENERATE`）。

### 3.2 轴 B：谱系 one-hot（主）

**编码（冻结）**——对每个 genome，取其携带的**有 `bla_variant_labels`
标签的 TEM 等位**集合（与 B4b.2a 归因同一 inventory 过滤：
`call_kind==bla_protein` & `feature_eligible`，去 `bla` 前缀）：

| 类代码 | 规则（AMRFinder `allele_name` 文本，与 B4b.2a `classify_functional` 同函数） |
|---|---|
| `IRT` | 含 `inhibitor-resistant` |
| `ESBL` | 非 IRT 且含 `extended-spectrum` |
| `broad_spectrum` | 含 `broad-spectrum`（**基线类**） |
| `other` | 有标签但上述皆不中 |
| `none` | 无有标签 TEM 等位（含家族级裸调用 / 无 bla） |

多等位基因组：**类优先级** `IRT > ESBL > other > broad_spectrum`（取最高
优先级类；`none` 仅当无有标签等位）。优先级写死，防止结果后调。

**设计矩阵**：`C ∈ {IRT, ESBL, other, none}` 对基线 `broad_spectrum`
的 0/1 列（drop 基线）；格内去均值对每个 dummy 分别做。

**判据**：
1. 估计 = 各 dummy 的格内去均值 OLS 系数向量 β_c；
2. 推断 = 同 §3.1 分层 bootstrap（B=10,000，seed=42）；
   对每个类报告边际 95% CI；
3. **联合 SIGNAL** ⇔ 存在至少一个类 k 使 CI_k 不含 0
   （**不**做多重比较校正——与 B4b/B4-2 逐轴报告惯例一致，解读时声明）；
4. **FAIL_NULL** ⇔ 全部 CI_k 含 0 或类在 half1 上空/退化（某类
   n_genomes < 10 时该类 `degenerate_small_n`，不计入「至少一个」的
   否证，但照实列出）；
5. 类样本量表（n、正贡献占比、类内 mean rescue）必须输出——防止
   「一个 n=3 的类 CI 恰好不含 0」被读成主结论（解读模板见 §6）。

### 3.3 臂级总判定（冻结措辞）

- **TEM 新轴剂量-反应成立（SIGNAL）** ⇔ §3.1 或 §3.2 至少一条主轴
  `SIGNAL`（**并列主轴，α 不合并**；报告必须写明是 A、B 还是 A+B）；
- **不成立（FAIL_NULL）** ⇔ 两条主轴均 `FAIL_NULL`；
- 任一条不可估 → 该条 `FAIL_NULL_DEGENERATE` 并在总判定中降权说明，
  不得静默丢弃。

**次轴**：`mean_n_mut`（H3 对照）、`mean_seqdist`、`mean_oov_frac`、
rf/xgb —— 仅 `secondary_descriptive`，不改总判定。

**形态（描述性，不进门）**：presence_margin 五分位分箱 + shape_verdict
（与 B4-1 同词表）。

---

## 4. 排除规则（冻结）

1. **格级**：只评存储面 `status == OK` 的格；SINGLE_CLASS / UNAVAILABLE
   不入。`reportable` / `train_fragile` **只标注、不静默丢弃**
   （与 B4-2 §4.1 一致）。
2. **半分**：主判定只用 `half == 1`。half0 可输出探索表，
   **不进 verdict**（half0 已在 B4-1 接触过，避免再当确认）。
3. **轴级**：某轴 NaN 的基因组在该轴拟合中 mask，不填零、不插补。
   - presence_margin 由 `score_presence` 计算；score 缺失 → 该轴 mask；
   - 谱系编码失败（无 inventory 映射）→ 归 `none`，**不**剔除行
     （`none` 是冻结类之一）。
4. **模型级**：确认门只用 logreg；rf/xgb 不进 verdict。
5. **臂级**：**仅 TEM**（`family_era_matched_tem`）。CTX-M/SHV 不在本计划
   分母；禁止事后扩臂改判据。
6. **不改既有数字**：`data/processed/**`、`results/embed_baseline/`、
   `results/era_matched/`、`results/multi_family_holdout/`、
   `results/rescue_dose_response/`、`results/prereg_confirm/`（B4-2 产物）、
   `results/rescue_lineage/` 全部只读；本确认只写
   `results/prereg_confirm/` 下**新文件**（前缀 `tem_newaxis_`）或
   `results/prereg_confirm/tem_newaxis_*`，**不覆盖** B4-2 文件。
7. **fail-closed**：确认跑必须通过——
   - B4-2 同款 headline 门（family 24/10、era 7/2、shv 9、tem 9、
     pip-tazo 0.145/0.959）；
   - `mean(rescue_contrib)` 对存储 `delta_auroc`（tol 1e-6）在 TEM OK 格上；
   - 本计划文件内嵌**当前**脚本 sha256；
   - half1 行数 > 0 且 presence_margin / 谱系编码非全空。
   任一失败 → abort，不写确认产物。
8. **禁止事项**：不 git commit/push；不写 `LOG.md`；不动
   `test_ci_hygiene.py` 白名单；不 ssh 远端；rf/xgb 标
   `pending_canonical_win4070`。

---

## 5. 数据面与产物

**输入（只读）**：
- `results/rescue_dose_response/per_genome_scores.csv`（结局、
  score_presence、half、mean_* 轴、status、arm）；
- `data/processed/audit_v3/gene_inventory.csv`（等位 → 基因组）；
- `data/processed/bla_variant_labels.csv`（有标签等位集合）；
- 存储 delta CSV（headline 门，路径同 B4-1）。

**预定产物（全部新文件 + sha256 sidecar）**：
- `results/prereg_confirm/tem_newaxis_confirmation_fits.csv`
- `results/prereg_confirm/tem_newaxis_class_effects.csv`
- `results/prereg_confirm/tem_newaxis_arm_verdict.csv`
- `results/prereg_confirm/tem_newaxis_per_genome.csv`
- `results/prereg_confirm/tem_newaxis_report.md`
- `results/prereg_confirm/tem_newaxis_deviations.md`（确认跑后生成，
  零偏差也列出）
- `results/prereg_confirm/tem_newaxis_provenance.json`

provenance 含：本计划 sha256、代码 sha256（占位→实值）、输入文件
sha256、headline 检查、half1 行数、类样本量表、臂级 verdict。

**确认跑命令（预定，执行前先填哈希）**：
```bash
.venv/bin/python experiments/rescue_tem_newaxis_eval.py --mode confirm
```

---

## 6. 预期解读模板（冻结措辞）

- 若 **SIGNAL（A 和/或 B）**：
  「TEM 臂 half1 上，替代轴对救援贡献存在非零剂量关系
  （轴 = presence_margin / 谱系 one-hot，方向 = …）——
  **cell-level 非独立、genome-level resample（与 B4-2 同面、不同轴）**；
  n_mut 退化问题下该信号支持『换轴后剂量-反应可检出』，
  **不**外推为跨实验独立复现，**不**改写 B4-2 的 n_mut 主判定。」
- 若 **FAIL_NULL**：
  「presence_margin 与谱系 one-hot 在 TEM half1 上均未检出非零关系——
  报告为无信号，不称复现也不称推翻；n_mut 退化仍成立，
  TEM 臂新颖度-救援关系整体存疑。」
- 若某类 `degenerate_small_n`：
  「类 k 的 CI 解读降权（n_genomes=… < 10）」——禁止只报显著小类。
- 方向为 **negative** 时照实写方向，禁止改判据或换单侧。

零偏差时 `tem_newaxis_deviations.md` 仍输出完整对照表并标注「零偏差」。

---

## 7. 动机注（非判据，冻结时已知的探索面事实）

以下数字在写本计划时**已可见**（B4-1 全量 / half 描述性），故本计划
**不是**对这些数字的盲态检验，而是对 **half1 + 新轴** 的预指定：

- TEM `mean_n_mut`：约 94% 为 0（轴退化，B4-2 已警示）；
- TEM `presence_margin` 与 `rescue_contrib` 的全量 Spearman ≈ −0.14
  （弱负、非单调）——故 H1 采用**双侧** SIGNAL，不预设正方向；
- 谱系目录：TEM-1 占正质量 ~79%，IRT/ESBL 平均贡献更高——
  故 H2 以 broad_spectrum 为基线、类效应可正可负。

**以上仅解释为何换轴与为何双侧；确认判定仍只认 §3 冻结规则。**

---

*本计划的假设/判据/排除/数据面冻结后不再改；代码哈希占位在脚本落盘后、
确认跑之前一次性替换并记入修订记录。确认跑以代码哈希校验为执行前提。*
