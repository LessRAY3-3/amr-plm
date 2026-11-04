# B4b.2c SHV/CTX-M 新轴盲态预注册确认计划（plan-only，冻结版）

**状态：计划冻结；确认跑未执行（plan-only）。** 本文件落盘后：

- **假设 / 判据 / 排除 / 数据面 / 推断设计**不再修改；
- **代码 sha256 为占位符**（分析脚本后补），确认跑前必须把占位符替换为
  当时脚本的实际 sha256，并在本文件「修订记录」留痕（仅哈希与脚本路径，
  不动统计设计）；确认跑 fail-closed 校验：本计划必须存在且内嵌**当前**
  脚本 sha256，不匹配即拒绝运行——与 `prereg_rescue_confirm.md` /
  `prereg_tem_newaxis.md` 同款纪律。

**冻结时间**：2026-11-05（m4air 本地；plan-only，未揭盲任何新确认结果）。

**计划定位**：B4b.2b（`prereg_tem_newaxis.md`，TEM 新轴）的**跨家族外推臂**。
B4b.2b 的限制条款明写「本确认不检验 CTX-M/SHV 臂新轴」；本计划补这一条外推：
SHV/CTX-M 两臂在**同款新轴**（presence_margin + 谱系 one-hot）上按同款
confirm/hold 半、同款 bootstrap 推断做盲态确认。

**分析代码（占位，后补时更新）**：

- 路径（计划预定）：`experiments/rescue_shv_ctxm_newaxis_eval.py`
- **代码 sha256（实值，回填于确认前）**：`d7a49bdfb49175c49883bd3e2264a378a57df9b3d92acee3cbec32a00885bfdf`
- 纯逻辑 helper 由 `tests/test_rescue_shv_ctxm_newaxis.py` 以 subprocess
  `--self-check` / `--dry-run` 覆盖（不动 `test_ci_hygiene.py` 白名单）。

**修订记录**：

- 初版（2026-11-05）：计划建立；代码未写，哈希占位 `PENDING_CODE_SHA256`。
  修订仅允许：① 填入真实 script sha256；② 脚本路径若变更则同步路径字段。
  **除此以外本计划不再修改。**
- 修订1（2026-11-05，确认跑之前）：占位符 `PENDING_CODE_SHA256` 替换为脚本
  实值 `d7a49bdfb49175c49883bd3e2264a378a57df9b3d92acee3cbec32a00885bfdf`；
  脚本路径按计划预定不变。中间值 `b96158dc…e6f570` 在确认跑之前被本轮定稿
  取代（脚本**仅在偏差清单中补一行 §7 动机注口径说明**，假设/判据/排除/
  数据面/bootstrap 设计与估计器零改动）。脚本定稿：`--self-check`（纯逻辑，
  双 hash-seed 在测试内校验）通过；`--dry-run`（合成面全写路径，8 产物 +
  sidecar）通过；ruff（E4,E7,E9,F / line-length 100）在 `.venv` 与
  `.venv-ci` 均通过；`--mode preflight` 结构门 22/22 PASS（B4-2 headline 8 锚
  + 两臂 OK 格 9/7 + 每格复现锚 max|diff| 1.110e-16/5.551e-17 + 贡献列重算锚
  1.110e-16 + half 列一致 + 两臂 half1 非空且 presence 无 NaN）后才跑确认。
  两臂 half1 的结局-轴关联此前未被分析过。此后计划与脚本均不再修改。

---

## 1. 背景：为什么做跨家族外推

B4b.2b 在 **TEM** 臂 half1 上以新轴做了盲态确认（15/15 fail-closed 锚 PASS）：
轴 A `presence_margin` **SIGNAL、方向 negative**（β=−0.7964
[−0.9708,−0.6236]），轴 B TEM 谱系 one-hot **SIGNAL、方向 positive**
（IRT +0.3367、ESBL +0.2231，基线 `broad_spectrum`），而退化轴 `mean_n_mut`
原地重述（median=0、零值占比 95.3%）。这确立了「家族新颖性开空间、
等位谱系决定兑现位置」的**TEM 一侧**。

B4b.2b 的限制条款（§6 限制 6）明写：**「本确认不检验 CTX-M/SHV 臂新轴」**。
因此「谱系律」目前只有 **TEM 一个家族**的预注册确认证据，外推性未测。
本计划即该外推的预注册检验：

- **SHV**（`family_era_matched_shv`，K. pneumoniae 主导 + E. coli 少量）：
  有**功能分级文本**（AMRFinder `allele_name` 区分 extended-spectrum /
  broad-spectrum / inhibitor-resistant），两侧（presence + 功能类谱系）
  都可测 → 作为**普适性判定门**；
- **CTX-M**（`family_era_matched`，全 E. coli）：**47 个等位全部是
  extended-spectrum，无功能分级对比**，只剩**群结构**（CTX-M-1/2/8/9）
  → 按本计划 §2.3 **预注册即降级为 descriptive（探索性轴，不进 verdict）**；
  presence 侧（A 轴）仍可测，但只作**支撑性第三家族读数**，不承担普适门。

**新在哪、旧在哪（诚实标注）**：

| 层面 | 是否新 | 说明 |
|---|---|---|
| 轴定义（presence_margin / 谱系 one-hot） | **新（跨家族）** | 该轴在 TEM 外从未与 `rescue_contrib` 做过 per-genome 回归；B4-1/B4-2 的轴只有 `mean_n_mut` / `mean_seqdist` / `mean_oov_frac` |
| 分析面（SHV/CTX-M OK 格 × half1） | 与 B4-2 同面（SHV），CTX-M 同 B2/B3 格 | cell-level 非独立于 B/B2/B3/B4-1/B4-2；genome-level 同半 resample |
| 标签 / 嵌入 / presence 分数 | 复用 | 冻结 labels、B4-1 `per_genome_scores.csv` 中的 in-run presence/embedding 分数 |
| 确认结果 | **尚未产生** | plan-only；禁止在本计划冻结前跑 `--mode confirm` |
| CTX-M 谱系轴 | **降级** | 无功能分级 → 群结构 descriptive，预注册即声明，**不得伪装成确认轴** |

判定措辞必须带后缀：**cell-level 非独立、genome-level resample
（与 B4-2 同 half1 面、不同轴；SHV 面与 TEM 面不同）**。

---

## 2. 假设（冻结）

记分析单元为各臂 OK 格内的 half1 per-genome 行；结局 `rescue_contrib`
（与 B4-1/B4-2 相同：pairwise AUROC 翻转贡献，格内均值 = 该格 ΔAUROC）；
协变量一律**格内去均值**（cell = species|drug）。

### 2.1 H1（SHV，主轴 A = presence_margin，**primary_gate**）

`presence_margin = |score_presence − 0.5|`（in-run presence 分数，**不使用
测试标签**；与 `fusion_07_three_way_routing` / B4b.2b 定义一致）。格内去均值后，
`presence_margin → rescue_contrib` 的斜率 **β_m ≠ 0**。**方向不预设**（B4b.2b
在 TEM 上为负，但 SHV 是不同家族，主判据为**双侧**「信号 / 无信号」，方向照实报告）。

### 2.2 H2（SHV，主轴 B = 功能类谱系 one-hot，**primary_gate**）

将 test 基因组携带的**留出家族 SHV 等位**编码为功能类 one-hot（§3.2 编码），
对照基线类 = `broad_spectrum`。至少一个**合格**非基线类的格内去均值类效应
联合拒绝「所有类效应 = 0」。**方向不预设**，照实报告。

### 2.3 H2′（CTX-M，群结构 one-hot，**预注册即降级：descriptive，不进 verdict**）

CTX-M 47 个等位在 AMRFinder `allele_name` 上**全部**是 extended-spectrum，
无 ESBL/broad 对比 → 功能类 one-hot 在本臂无变异度。因此本计划在**揭盲之前**
把 CTX-M 谱系轴降级为**探索性群结构轴**：按 §3.3 冻结规则把等位归入
`CTX-M-1` / `CTX-M-2` / `CTX-M-8` / `CTX-M-9` 群（原型相似度法），
基线 = `CTX-M-1`，其余群为 dummy；照样报 β 与 bootstrap CI，但
**`in_verdict=False`、`gate_role=descriptive_downgraded_at_prereg`**，
不得出现在任何判定句、不得写成「CTX-M 谱系确认」。

### 2.4 H1′（CTX-M，presence_margin，**supporting_gate**）

同 §2.1 的估计与判据，作用于 CTX-M 臂 half1。该轴在 CTX-M 臂**从未被回归过**
（B4-1/B4-2 只有 n_mut/seqdist/oov），属新轴盲态检验；但 CTX-M 是**发现家族**
（B2/B3 的 cell-level 因果面在此），故其判定角色为**支撑性**：

- 只报读数并作为第三家族同向性佐证；
- **不**参与「谱系律普适」的升级门（该门只由 SHV 决定，§3.4）；
- 若 CTX-M A 轴与 SHV A 轴**方向相反**，必须在报告与偏差清单里照实写明
  （异质性），不得只报同向的一侧。

### 2.5 H3（两臂，`mean_n_mut`，描述性对照，不进 verdict）

按 B4-2 原判据在同一 half1 面上重述（只作对照），并照实报**轴退化检查**
（median / 零值占比 / IQR）。B4-2 已记录 SHV 臂 `mean_n_mut` half1
**FAIL_OPPOSITE**（β=−0.0566）、CTX-M 臂 **FAIL_OPPOSITE**（β=−0.0057）——
本计划**不翻案、不改写**，只按新轴面对照复述。

### 2.6 H0（零假设）

- H0a：β_m = 0（presence_margin 无信号，各臂各自）；
- H0b：SHV 全部非基线功能类效应 = 0（SHV 谱系 one-hot 无信号）。

**本计划不检验、不声称**：等位功能 → 表型因果；跨实验独立复现；
CTX-M 功能类谱系（本家族无功能分级）；rf/xgb 的 canonical 判定；
「谱系律在 bla 家族内普适」以外的任何超家族外推。

---

## 3. 判据（冻结）

**分析单元**：`{arm}` × `status==OK` × `model==logreg` × **`half==1`**
（`sha256(genome_id)` last byte % 2 == 1，与 B4-1/B4-2/B4b.2b 同公式）。
臂 = `family_era_matched_shv`（SHV）与 `family_era_matched`（CTX-M，
`results/era_matched/` 的 era-matched 折，arm label "CTX-M (era-matched)"）。
NaN 轴按轴 mask（§4.3）。

**模型**：canonical = **logreg**；rf/xgb **不跑**（本计划不产 rf/xgb 读数；
如需补跑，只能作 `secondary_descriptive` 且标 `pending_canonical_win4070`，
不进 verdict）。

### 3.1 轴 A：presence_margin（SHV 主判 / CTX-M 支撑）

1. 估计 = 格内去均值 OLS 斜率 β_m（单变量）；
2. 推断 = **格内分层 bootstrap**（每 cell 内有放回重抽行，**B = 10,000，
   seed = 42**）95% CI；
3. 判定（双侧）：
   - **SIGNAL** ⇔ CI 全在 0 的同一侧（CI_lo > 0 或 CI_hi < 0），
     方向字段记 `positive` / `negative`；
   - **FAIL_NULL** ⇔ CI 跨 0 或不可估（n 不足 / 轴在 half1 上退化：
     IQR = 0 且非零值占比 < 5% 时直接 `FAIL_NULL_DEGENERATE`）。

### 3.2 轴 B：SHV 功能类谱系 one-hot（SHV 主判）

**编码（冻结）**——对每个 genome，取其携带的**有 `bla_variant_labels` 标签的
SHV 等位**集合（inventory 过滤同 B4b.2a：`call_kind==bla_protein` &
`feature_eligible`，去 `bla` 前缀）：

| 类代码 | 规则（AMRFinder `allele_name` 文本，与 B4b.2a `classify_functional` 同函数） |
|---|---|
| `IRT` | 含 `inhibitor-resistant` |
| `ESBL` | 非 IRT 且含 `extended-spectrum` |
| `broad_spectrum` | 含 `broad-spectrum`（**基线类**） |
| `other` | 有标签但上述皆不中（含无功能分级的 `class A beta-lactamase SHV-xxx`） |
| `none` | 无有标签 SHV 等位（含家族级裸调用 `blaSHV` / 只有 promoter 变异 / 无 bla） |

多等位基因组：**类优先级 `IRT > ESBL > other > broad_spectrum`**（取最高优先级类；
`none` 仅当无有标签等位）。优先级写死，防止结果后调。

**IRT 小样本声明（预注册）**：SHV IRT 在面上一共 **25 条调用**（SHV-52 20、
SHV-240 3、SHV-49 2），基因组数预期极小。本计划**保留 IRT 在设计矩阵内**
（删列会改变对照结构），但预先声明：IRT 类 **n_genomes < 10 则必标
`degenerate_small_n`、不计入联合否证、不得作为驱动类出现在任何 headline 句**；
即使其 CI 不含 0，解读也一律降权（计划 §6 模板）。

**设计矩阵**：`C ∈ {IRT, ESBL, other, none}` 对基线 `broad_spectrum` 的 0/1 列
（drop 基线）；格内去均值对每个 dummy 分别做。

**判据**：

1. 估计 = 各 dummy 的格内去均值 OLS 系数向量 β_c；
2. 推断 = 同 §3.1 分层 bootstrap（B=10,000，seed=42）；每类报边际 95% CI；
3. **联合 SIGNAL** ⇔ 存在**至少一个合格类** k 使 CI_k 不含 0
   （**不**做多重比较校正——与 B4b/B4-2/B4b.2b 逐轴报告惯例一致，解读时声明）；
4. **FAIL_NULL** ⇔ 全部合格类 CI 含 0，或类在 half1 上空/退化（某类
   n_genomes < 10 → `degenerate_small_n`，不计入「至少一个」的否证，但照实列出）；
5. 类样本量表（n_genomes、n_rows、类内 mean rescue、正贡献占比）与
   格×类样本量表必须输出——防止「一个 n=3 的类 CI 恰好不含 0」被读成主结论。

### 3.3 轴 B′：CTX-M 群结构 one-hot（**descriptive，预注册降级**）

**编码（冻结）**——对每个有标签 CTX-M 等位，按**原型相似度**归群：

1. 原型 = `CTX-M-1` / `CTX-M-2` / `CTX-M-8` / `CTX-M-9`（四条群代表序列，
   取自冻结文件 `data/processed/allele_seqs.fa`）；
2. 相似度 = 以 `-` 右补齐到四原型最大长度后的**无空位逐位一致比例**
   （identical positions / padded length）；**先验阈值 0.50**：
   `max_sim ≥ 0.50` 取 argmax 群，否则归 `unassigned`（照实列出，不静默丢弃）；
3. 多等位基因组优先级 **`CTX-M-1 > CTX-M-2 > CTX-M-8 > CTX-M-9 > unassigned`**；
4. 类集合 `{CTX-M-2, CTX-M-8, CTX-M-9, unassigned, none}` 对基线
   **`CTX-M-1`**；`none` = 无有标签 CTX-M 等位；
5. 估计/推断同 §3.2，但 **`in_verdict=False`**、`gate_role =
   descriptive_downgraded_at_prereg`；**任何类 CI 都不进判定**。

**降级理由（预注册声明）**：CTX-M 全 ESBL → 功能分级对比不存在；
群结构是**谱系的下位替代**，且与携带物种/年份强相关（该臂全 E. coli），
把它读成「谱系律确认」是过度解读。**CTX-M 无功能分级，不得伪装成确认轴。**

### 3.4 臂级总判定与外推等级（冻结措辞）

**SHV 臂（普适门，唯一决定升级）**：

- **SHV_SIGNAL** ⇔ §3.2（B）或 §3.1（A）至少一条 `SIGNAL`（并列主轴，α 不合并）；
- **SHV_FAIL_NULL** ⇔ 两条主轴均 `FAIL_NULL`；
- 任一条不可估 → 该条 `FAIL_NULL_DEGENERATE` 并在总判定中降权说明，不得静默丢弃。

**外推等级（本计划的核心输出，冻结）**：

| 等级 | 条件 | 冻结措辞 |
|---|---|---|
| **L_FAMILY** | SHV A+B **均** SIGNAL 且 B 驱动类**方向为正** | 「谱系律升级为 **bla 家族内普适**（presence 剂量侧 + 功能类谱系侧两侧在 SHV 新面复现）」 |
| **L_PARTIAL_A** | 仅 SHV A SIGNAL | 「**presence 剂量侧**跨家族普适；**谱系侧**仅 TEM 确认，不外推」 |
| **L_PARTIAL_B** | 仅 SHV B SIGNAL | 「**功能类谱系侧**跨家族普适；**presence 剂量侧**仅 TEM 确认，不外推」 |
| **L_TEM_ONLY** | SHV A、B 均 null | 「**划界为仅 TEM**：谱系律不跨家族外推，TEM 结论保持原样（不称推翻）」 |
| **L_DEGENERATE** | A、B 均不可估 | 「SHV 新轴不可解读（空轴/退化）——不称复现也不称划界，注明不可估原因」 |

**CTX-M 臂（支撑，不进普适门）**：报 `CTX-M A` 的 SIGNAL/FAIL_NULL 读数 +
群结构 descriptive 表；措辞固定为「第三家族支撑读数（探索性，非普适门）」。
CTX-M A 与 SHV A 方向相反的异质性必须写进报告 §5 与偏差清单。

---

## 4. 排除规则（冻结）

1. **格级**：只评存储面 `status == OK` 的格；SINGLE_CLASS / UNAVAILABLE 不入。
   `reportable` / `train_fragile` 只标注、不静默丢弃（与 B4-2 §4.1 一致）。
2. **半分**：主判定只用 `half == 1`。half0 可输出探索表，**不进 verdict**
   （half0 已在 B4-1 接触过；SHV half0 尤其不算确认证据）。
3. **轴级**：某轴 NaN 的基因组在该轴拟合中 mask，不填零、不插补：
   - presence_margin 由 `score_presence` 计算；score 缺失 → 该轴 mask；
   - 谱系编码失败（无 inventory 映射）→ 归 `none`，**不**剔除行
     （`none` 是冻结类之一）；CTX-M 原型相似度不足 → `unassigned`。
4. **模型级**：确认门只用 logreg；rf/xgb 不跑、不进 verdict。
5. **臂级**：**仅 SHV 与 CTX-M 两臂**（`family_era_matched_shv` /
   `family_era_matched`）。TEM 臂不进本计划分母（B4b.2b 已收口）；
   `family`（era-unmatched）不进。禁止事后扩臂改判据。
6. **不改既有数字**：`data/processed/**`、`results/embed_baseline/`、
   `results/era_matched/`、`results/multi_family_holdout/`、
   `results/rescue_dose_response/`、`results/rescue_lineage/`、
   `results/prereg_confirm/` 既有文件（B4-2 / B4b.2b 产物）全部只读；
   本确认只写 `results/prereg_confirm/shv_ctxm_newaxis_*` 新文件，**不覆盖**。
7. **fail-closed**：确认跑必须通过——
   - B4-2 同款 headline 门（family 24/10、era 7/2、shv 9、tem 9、
     pip-tazo 0.145/0.959）；
   - 两臂 OK 格数（logreg）对上存储面：SHV 9、CTX-M 7；
   - `mean(rescue_contrib)` 对存储 `delta_auroc`（tol 1e-6）在两个臂的全部
     OK 格上；由存储分数重算的 pairwise 贡献对存储 `rescue_contrib`
     （tol 1e-9）在两臂 logreg 行上；
   - `half` 列逐行等于 `genome_half(genome_id)`；
   - 本计划文件内嵌**当前**脚本 sha256；
   - 两臂 half1 行数 > 0，presence_margin 无 NaN，谱系编码两臂均非空。
   任一失败 → abort，不写确认产物。
8. **禁止事项**：不 git commit/push；不动 `test_ci_hygiene.py` 白名单；
   不 ssh 远端；rf/xgb 若将来补跑标 `pending_canonical_win4070`；
   **不得把 CTX-M 群结构写成确认轴**；不得把 SHV 结果外推为超家族普适。

---

## 5. 数据面与产物

**输入（只读）**：
- `results/rescue_dose_response/per_genome_scores.csv`（结局、`score_presence`、
  `half`、`mean_*` 轴、`status`、`arm`）；
- `data/processed/audit_v3/gene_inventory.csv`（等位 → 基因组）；
- `data/processed/bla_variant_labels.csv`（有标签等位集合）；
- `data/processed/allele_seqs.fa`（CTX-M 群原型序列，§3.3）；
- 存储 delta CSV（headline / 复现门）：
  `results/multi_family_holdout/paired_delta_multi_family.csv`（SHV）、
  `results/era_matched/paired_delta_era_matched.csv`（CTX-M）。

**预定产物（全部新文件 + sha256 sidecar）**：
- `results/prereg_confirm/shv_ctxm_newaxis_confirmation_fits.csv`
- `results/prereg_confirm/shv_ctxm_newaxis_class_effects.csv`
- `results/prereg_confirm/shv_ctxm_newaxis_arm_verdict.csv`
- `results/prereg_confirm/shv_ctxm_newaxis_per_genome.csv`
- `results/prereg_confirm/shv_ctxm_newaxis_extrapolation.csv`（外推等级 L_*）
- `results/prereg_confirm/shv_ctxm_newaxis_report.md`
- `results/prereg_confirm/shv_ctxm_newaxis_deviations.md`（确认跑后生成，零偏差也列出）
- `results/prereg_confirm/shv_ctxm_newaxis_provenance.json`

provenance 含：本计划 sha256、代码 sha256、输入文件 sha256、fail-closed
检查表、两臂 half1 行数/基因组数/格数、类样本量表、臂级 verdict、
外推等级、CTX-M 群映射表（等位 → 群 + 相似度）。

**确认跑命令（预定，执行前先填哈希）**：

```bash
.venv/bin/python experiments/rescue_shv_ctxm_newaxis_eval.py --mode preflight
.venv/bin/python experiments/rescue_shv_ctxm_newaxis_eval.py --mode confirm
```

---

## 6. 预期解读模板（冻结措辞）

- **L_FAMILY**：「SHV 臂 half1 上，presence_margin 与功能类谱系 one-hot
  双双检出非零关系（方向 = …）——**cell-level 非独立、genome-level resample**；
  结合 B4b.2b 的 TEM 结果，谱系律**升级为 bla 家族内普适**（限本文两条轴，
  **不**外推为超家族普适、**不**作等位功能→表型因果、**不**称跨实验独立复现）。」
- **L_PARTIAL_A / L_PARTIAL_B**：「SHV 只复现了 … 侧（另一侧 null）——
  谱系律**部分普适**：写清哪一侧跨家族、哪一侧仍仅 TEM。」
- **L_TEM_ONLY**：「SHV 两条新轴均未检出非零关系——**划界为仅 TEM**：
  不称复现也不称推翻，TEM 结论保持原样；外推范围收窄到 TEM（CTX-M 谱系轴
  因无功能分级不可作确认，故不补位）。」
- **L_DEGENERATE**：「SHV 新轴不可估/退化（原因：…）——不称复现也不称划界，
  降权说明单列。」
- 某类 `degenerate_small_n`：「类 k 的 CI 解读降权（n_genomes=… < 10）」
  ——禁止只报显著小类；**IRT 类在本臂必按此降权**（§3.2 预注册声明）。
- CTX-M：「第三家族**支撑读数**（presence 侧 A 轴 = …；群结构 descriptive，
  **不进判定**）——CTX-M 无功能分级，不得读成谱系确认。」
- 方向与 B4b.2b 相反时照实写方向，禁止改判据或换单侧。

零偏差时 `shv_ctxm_newaxis_deviations.md` 仍输出完整对照表并标注「零偏差」。

---

## 7. 动机注（非判据，冻结时已知的探索面事实）

以下数字在写本计划时**已可见**（数据面普查 / 既有报告），故本计划**不是**
对这些数字的盲态检验，而是对 **half1 + 新轴** 的预指定：

- SHV 面（`call_kind==bla_protein` & `feature_eligible`）**9718 条 SHV 调用 /
  80 个等位**；`allele_name` 文本分级：**broad-spectrum 8248、ESBL 1019、
  IRT 25、无分级文本 426**（原始 variants 面计数略高：broad 8432、
  other 1065，差异来自未过 `feature_eligible` 与 promoter 行）——
  IRT 极稀（3 个等位），故 §3.2 预注册降权声明；
- CTX-M 面 **8780 条调用 / 47 个等位，全部 extended-spectrum**
  → 无功能对比，故 §2.3 预注册降级；
- **SHV 跨家族复现有 2 个可信翻转格**：cefotaxime **+0.279**
  [+0.096,+0.442]、ceftazidime **+0.327** [+0.218,+0.428]（`multi_family_report.md`
  §4.1，logreg）——提示 SHV 臂**确实有救援空间**，故值得做新轴确认；
- B4-2 SHV 臂 `mean_n_mut` half1 = **FAIL_OPPOSITE**（β=−0.0566
  [−0.0733,−0.0403]）、CTX-M 臂 = FAIL_OPPOSITE（β=−0.0057）——
  旧轴在两臂都不支持「新颖度↑ → 救援↑」，与 TEM 臂的轴退化是不同的问题；
- B4b.2b TEM 新轴：A β=−0.7964、B IRT +0.3367 / ESBL +0.2231（见 §1）。

**以上仅解释为何选这两臂、为何 CTX-M 降级；确认判定仍只认 §3 冻结规则。**
本计划**未**在任何臂的 half1 上估计过 presence_margin 或谱系 one-hot 与
`rescue_contrib` 的关联。

---

*本计划的假设/判据/排除/数据面冻结后不再改；代码哈希占位在脚本落盘后、
确认跑之前一次性替换并记入修订记录。确认跑以代码哈希校验为执行前提。*