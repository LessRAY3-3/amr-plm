# B4-2 盲态预注册确认计划（冻结版）

**状态：冻结**——本文件落盘后不再修改。任何与本计划的偏差由确认跑自动生成
`results/prereg_confirm/deviations.md` 如实列出（哪怕零偏差）。

**冻结时间**：2026-11-02（m4air 本地；win4070/m3 SSH 断连，确认跑在 m4 执行，
rf/xgb 标 `canonical_status=pending_canonical_win4070`）。

**分析代码**：`experiments/rescue_dose_response_eval.py`
**代码 sha256（冻结锚点）**：`abf3aee9f3554b044e0dbcbfe9e92efcfa168e94b12843aaf923828b35cd6fe7`

**修订记录（确认前、未揭盲，只改哈希锚点与本记录）**：
- 修订1（2026-11-02，确认跑之前）：初版锚点 `29b2adc8…33668` 对应脚本有两处
  簿记/工程修正，均**不改假设、判据、排除规则、数据面或 bootstrap 设计**：
  ① `check_headlines` 的 family_ok_rows 计数语义（误按 logreg 计 8，
  正确为全模型 24——与 `rescue_decomposition.md` / `era_matched.md`
  既有 headline 对齐）；② 复现闸分层（logreg 硬门 tol 1e-6；rf/xgb
  跨机漂移 soft-record、`pending_canonical_win4070`，不致命——与
  rescue_decomposition 已知 rf 漂移和本计划「rf/xgb 不进门」一致）。
- 修订2（2026-11-02，确认跑之前、B4-1 首次执行时发现）：`cell_genome_rows`
  中 cell train vocab 聚合对 `feature_records` 的 dict 返回值做了
  `set` 假设（`vocab |= records.get(...)` TypeError）；改为
  `vocab |= set(records.get(g, {}))`。纯运行时 bug，不动任何统计设计。
- 修订3（2026-11-02，确认跑之前、B4-1 报告检查时发现）：markdown 报告
  builder 误用 pandas Series 的 `.shape` 属性（输出 `(13,)`）而非
  `shape` 列；四处改为 `r['shape']`。仅影响报告显示，CSV 数据与
  confirm 判定逻辑不受影响。
  修订1–3 完成时确认半（half1）仍未被分析；自检与 ruff 通过。
  本修订将锚点更新为上述最终哈希，并在 `deviations.md` 列为偏差条目。
  **此后计划与脚本均不再修改。**

确认跑（`--mode confirm`）fail-closed 校验：计划文件必须存在且内嵌
**当前**脚本 sha256；不匹配即拒绝运行。

---

## 1. 背景与「新数据面」定义

B/B2/B3（embed_baseline / era_matched / multi_family_holdout）的分析单元是
**格级 ΔAUROC**（species × drug），从未做过 per-genome 新颖度 × 救援贡献
回归。B4-1（`results/rescue_dose_response/`）在探索半做了描述性剂量-反应。

**确认数据面（resample 确认集）**：对每个 OK 格的测试基因组做确定性半分——

```
half = int(sha256(genome_id).hexdigest()[-2:], 16) % 2
```

- `half = 0`：探索半，用于 B4-1 剂量-反应（描述性）；
- `half = 1`：**确认半**，只在本计划冻结后由 `--mode confirm` 分析。

**新在哪、旧在哪（诚实标注）**：

| 层面 | 是否新 | 说明 |
|---|---|---|
| genome-level | **新** | B/B2/B3 与 B4-1 探索均未在 half1 上做 per-genome 回归 |
| cell-level | **非独立** | 确认半与 B/B2/B3 共用同一批 OK 格（同 train/test 切分） |
| 标签/嵌入 | 复用 | 冻结 labels、冻结 ESMC-600M 嵌入、同 21 号协议 |

因此本确认是 **cell-level non-independent、genome-level resample 确认**，
不是跨实验独立复现；判定措辞必须带此后缀。

**次级数据面（预指定，描述性）**：物种分层（E. coli / K. pneumoniae）在
探索半上的分层斜率——B3 的可信翻转集中在 Ec，Kp 作压力测试层，不进门。

---

## 2. 假设

- **H1（主）**：在 era-matched 家族留出臂的 OK 格内，per-genome 救援贡献
  （pairwise AUROC 翻转分数 `rescue_contrib`，格内均值 = 该格 ΔAUROC）
  随新颖度 **`mean_n_mut`（携带 bla 等位对家族 WT 的平均变异数）** 单调上升——
  即剂量-反应为正向。
- **H2（次）**：同向关系在 `mean_seqdist`（对家族 WT 的平均 Hamming/长度）
  上重现（与 H1 近共线，只作一致性描述）。
- **H3（次）**：`mean_oov_frac`（基因组特征键对格训练词表的 OOV 比例）
  与救援贡献的关系如实报告（家族留出下该轴接近退化，预期弱或不显著）。
- **H0（零假设，主判据针对）**：格内去均值后，`mean_n_mut → rescue_contrib`
  的斜率 = 0。

---

## 3. 判据（冻结）

**分析单元**：确认半（half1）per-genome 行；结局 `rescue_contrib`；
协变量格内去均值（cell = species|drug）。

**主判据（臂级）**：对每个 era-matched 臂（CTX-M `family_era_matched`、
SHV `family_era_matched_shv`、TEM `family_era_matched_tem`）：

1. 模型 = **logreg**（canonical 主读数）；
2. 轴 = **mean_n_mut**；
3. 估计 = 格内去均值 OLS 斜率 β；
4. 推断 = **格内分层 bootstrap**（在每个 cell 内有放回重抽基因组，
   B = 10,000，seed = 42）95% CI；
5. 判定：
   - **PASS** ⇔ CI_lo > 0；
   - **FAIL_OPPOSITE** ⇔ CI_hi < 0；
   - **FAIL_INCONCLUSIVE** ⇔ CI 跨 0 或不可估（n 不足 / 轴退化）。

**臂级汇总**：`n_pass / n_arms`；不设跨臂合并检验（臂间 era/物种结构不同，
合并会混淆）。era-unmatched 的 `family` 折在确认跑中可一并输出，但**不计入
主判定分母**（计划预指定：确认门只认三个 era-matched 臂）。

**次轴 / 次模型**：`mean_seqdist`、`mean_oov_frac`，以及 rf/xgb——
只作描述（`secondary_descriptive`），不改主判定。rf/xgb 标
`pending_canonical_win4070`。

**形态（描述性，不进门）**：探索半与确认半均输出五分位分箱 + shape_verdict
（monotone_increasing / threshold / linear_or_saturating /
monotone_decreasing / no_clear_dose_response / inconclusive）。

---

## 4. 排除规则（冻结）

1. **格级**：只评存储 CSV 中 `status == OK` 的格；SINGLE_CLASS / UNAVAILABLE
   不入。`reportable`（min(R,S)≥2 且 n≥10）与 `train_fragile`
   （n_train<10 或 min(train R,S)<2）**只标注、不静默丢弃**——per-genome
   贡献在非 reportable 格上仍可算，解读时降权（与 B3 规则一致）。
2. **轴级**：某轴为 NaN 的基因组在该轴的拟合中剔除（mask），
   不填零、不插补。
3. **模型级**：确认门只用 logreg；rf/xgb 不进 verdict。
4. **臂级**：三个 era-matched 臂进门；`family`（era-unmatched）只作对照输出。
5. **不改既有数字**：`data/processed/splits*/`、`results/embed_baseline/`、
   `results/era_matched/`、`results/multi_family_holdout/`、
   `results/rescue_dose_response/`（B4-1 产物）全部只读；
   本确认只写 `results/prereg_confirm/`。
6. **fail-closed**：headline 自洽（family 24 OK/10 翻转、era 7 OK/2 翻转、
   SHV 9 OK、TEM 9 OK、pip-tazo 0.145/0.959）与
   mean(rescue_contrib)==存储 delta_auroc（tol 1e-6）任一失败即 abort，
   不写确认产物。

---

## 5. 验证与产物

- 产物（全部新文件 + sha256 sidecar）：`confirmation_fits.csv`、
  `confirmation_arm_verdicts.csv`、`confirmation_per_genome.csv`、
  `deviations.md`、`confirmation_report.md`、`provenance.json`。
- provenance 含：本计划 sha256、代码 sha256、输入文件 sha256、
  headline 检查、复现闸计数、臂级 verdict。
- 纯逻辑 helper 由 `tests/test_rescue_dose_response.py` 以 subprocess
  `--self-check` 覆盖（不动 `test_ci_hygiene.py` 白名单）。
- **不 git commit / push**；`LOG.md` 不写。

---

## 6. 预期解读模板（冻结措辞）

- 若多数 era-matched 臂 PASS：「确认半上新颖度→救援贡献的正向剂量-反应
  在 N/3 个臂复现（cell-level 非独立、genome-level resample 确认）」；
- 若多数 FAIL_INCONCLUSIVE：「确认半不足以判定剂量-反应方向——
  报告为不确定，不称复现也不称推翻」；
- 若出现 FAIL_OPPOSITE：「方向相反，如实报告，不改判据、不换轴」。

零偏差时 `deviations.md` 仍输出完整对照表并标注「零偏差」。

---

*本计划冻结后不再改；确认跑以代码哈希校验为执行前提。*
