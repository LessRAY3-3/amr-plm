# gyrA 位点级新颖性检验：盲态预注册计划（冻结版）

**状态：计划冻结；代码 sha256 已回填（2026-11-04T15:39Z，见修订4）；分析跑未执行（m3 执行前）。** 本文件落盘后：

- **假设 / 特征定义 / 模型 / 判定门 / 成功标准 / 排除规则**不再修改；
- **代码 sha256 已为实值**（下方 §「分析代码」），跑前脚本必须自校验：
  本计划内嵌的 `CODE_SHA256` 与当时脚本实际 sha256 一致，否则拒绝运行
  （与 `prereg_confirm/prereg_tem_newaxis.md` 同款纪律）；
- 揭盲指：hold 半（`half==1`）的**结局（SIR）关联**在本次冻结前从未被本
  问题分析过。冻结前**已可见**的只有「调用支持度普查」（有哪些 gyrA 调用、
  哪些位点、各半多少个基因组）——这是冻结标签的结构属性，不是结局；
  见 §2。任何结局-特征拟合、AUROC、bootstrap 都发生在冻结之后。

**冻结时间**：2026-11-04（m4air 本地；plan-only）。

**分析代码（占位，后补时更新）**：
- 路径（计划预定）：`experiments/gyra_site_novelty_eval.py`
- **代码 sha256（实值，回填于分析跑之前）**：`57927aa7ea170ab788a7fadf67bcd83cfbc89f12c6979b269f1a9716046852df`

**修订记录**：
- 初版（2026-11-04）：计划建立；脚本未写，哈希占位 `PENDING_CODE_SHA256`。
  修订仅允许：① 填入真实 script sha256；② 脚本路径若变更则同步路径字段。
  **除此以外本计划不再修改。**
- **冻结前勘误（2026-11-04，跑前）**：§2 普查表两处数字订正，属冻结前纠错，
  不改任何假设、特征、模型与判定门：
  - ①「4,745 / 3,506」→「4,582 / 2,867」。原因：4,745 是**未去重**行数；
    inventory 内 1 处重复调用（`562.141676 | gyrA_S83L` 出现两次），按
    `(genome_id, gene_symbol)` 去重后为 4,582 行 / 2,867 基因组。
  - ②「两半均为 9 种」→「half0 9 种（含 S83V）、half1 8 种（无 S83V）」。
    原因：S83V 的 3 个基因组全在 half0；位置集合仍是两半都含 {83, 87}。
- **修订1（2026-11-04T15:32Z，跑前）**：占位 `PENDING_CODE_SHA256` 替换为实值
  `458348e22c21ca4f97892362140275d5810432ee03a5cbe5021d5c47a256fe1f`
  （即 `experiments/gyra_site_novelty_eval.py` 于该时刻的 sha256；此后任何改动都会
  被脚本的 plan↔code 自校验拒绝）。同时把顶部状态行由「占位符」改为「已回填」。
  **除以上两项，本计划未做其它修改。**
- **修订2（2026-11-04T15:34Z，跑前）**：删去 CLI 中**未实现**的 `--mode census`
  （该开关此前被写成「只跑普查」，但实际会跑完整管线，属文档与行为不符）；
  只保留 `all` / `figures` / `self-check` 三个模式。此改动改变了脚本 sha256，
  故把 §「分析代码」的冻结值同步为
  `42934658cc3f69724253e079347c6b525fb2e432d87154eef4bef2d97c7d7c6a`。
  不涉及任何假设、特征、模型、判定门或产物清单改动。
- **修订3（2026-11-04T15:37Z，跑前）**：报告文本与数值呈现修正（不改判定）：
  ① A/C 两臂的表述由「逐格 AUROC 完全一致」改为「**1e-5 量级内一致**」
  （实测 m3 上加入全零列后 LBFGS 数值路径有 ~1e-5 漂移，A/C macro Δ 在 1e-6
  量级，并非逐位相等）；② `fmt` 对 |Δ| < 5e-4 改用科学计数，避免显示成
  `-0.0000`；③ 执行机 hostname 若为 `localhost`/`bogon` 时在署名后注明
  「按三机分工署名 m3max」。冻结 sha 同步为
  `a391be62ee1916f7e6a66497a9a62ef3d6cd6e0a1f9d6a2a789f3cd7d9672de7`。
- **修订4（2026-11-04T15:39Z，跑前）**：`--mode figures` 渲染后为两张 PNG 写
  `<name>.sha256` sidecar（报告 §9 与计划产物清单都要求同名 sidecar，此前只出图
  不出 sidecar）。冻结 sha 同步为
  `57927aa7ea170ab788a7fadf67bcd83cfbc89f12c6979b269f1a9716046852df`；不改判定。

---

## 1. 背景与问题

H 线已确立「家族新颖性开空间、谱系决定兑现」的救援定律；本检验换一个
**更细的粒度**：不换家族 / 不换符号，而是在 **fq（氟喹诺酮）域内的 gyrA**
上区分两种新颖性：

- **novel-site mutation**：突变所在**位点（氨基酸位置）**在训练（fit）半
  从未出现过（例：训练只见 83/87，测试出现 81）；
- **novel-substitution-at-seen-site**：位点在训练半见过，但**该替换**没
  见过（例：训练见 S83L，测试出现 S83V）。

问题：这两类突变相对「presence 已知 token」是否携带**可区分**的耐药信号？
参照轴是 presence-only 基线（fq 域 presence 特征在本项目他处报告很强，
故本检验的已知风险是**位点级新颖性轴被 presence 淹没**）。

**关键结构约束（冻结前已确认，写死在计划里，防止事后重解释）**：
本语料的 gyrA 调用来自 AMRFinder POINTX，**只报 catalog 内突变**
（`data/processed/chromosomal_mutation_report.md` §4：库外突变 0 行）。
catalog 覆盖 gyrA 的 26 个突变 / 9 个位置（51、57、67、80、81、82、83、
84、87、106、196 中的 9 个），但全语料 11,131 个 gyrA 阳性基因组的实际
调用**只落在 3 个位置（81、83、87）**；在 fq 可提取标签面（4,613 个
基因组）里**只有 2 个位置（83、87）**、9 种替换。因此：

> 训练/参考半只要包含过千基因组，**83 与 87 必然都在**；「novel-site」在本
> 数据面上等于「81 上的 G81D」，而 G81D 的 5 个基因组**全不在** fq 可提取
> 标签面内（4 个只在宽松标签面，1 个连宽松面也没有）。

这不是「结果」，是可行性前提：**H1 很可能无支撑**。本计划因此把
「空轴（empty support）」与「统计 null（CI 含 0）」**分开判定**，
且禁止把前者写成后者（§7、§10）。

---

## 2. 冻结前已可见的调用支持度普查（非结局）

以下为写计划时已算出的**调用计数**（只读冻结产物，未拟合任何模型、未看
hold 半任何 SIR 关联）：

| 口径 | 值 |
|---|---|
| 全语料 gyrA 调用行 / 基因组 | 17,715 / 11,131（14 种替换，3 个位置：81/83/87） |
| fq 可提取标签面行 / 基因组 | 6,934 / 4,613（R 5,233 / S 1,701；无 I） |
| 该面内 gyrA 阳性行 / 基因组 | 4,582 / 2,867（**去重后**；原始 4,745 行含 1 处重复调用；9 种替换，2 个位置） |
| 该面内 half0 / half1 行（`sha256(genome_id)` 末字节 %2） | 3,443 / 3,491；基因组 2,277 / 2,336 |
| 该面内每半的位置集合 | 两半均为 {83, 87} |
| 该面内每半的替换 token 集合 | half0 9 种（含 S83V，3 个基因组全在 half0）；half1 8 种（无 S83V） |
| 唯一「参考外」事件 | 宽松标签面（15,106 行 / 11,372 基因组）才有 G81D：4 行（1 R / 3 S），其中 3 行在 half1 |
| catalog 覆盖 vs 实际调用 | catalog 26 种突变 / 9 位置；实际只调用 14 种 / 3 位置 |

**这些数字只用于预注册可行性门与解读模板，不构成任何结局检验。**

---

## 3. 假设（冻结）

分析单元 = fq 可提取标签行（genome_id × drug）；结局 `y = 1[sir == R]`。

- **H1（主，novel-site）**：在 **hold 半**上，模型 C（presence + novel-site
  计数）相对模型 A（presence-only）的 macro ΔAUROC 的 95% CI **下界 > 0**。
  方向预注册为 **positive only**（新颖位点应额外增加耐药信息；若 CI 全负，
  记为 `SIGNAL_NEGATIVE` 并照实报告，不改判据）。
- **H2（次，novel-substitution-at-seen-site）**：模型 B（presence + 位点已见
  的新替换计数）相对 A 的同一判据。
- **H3（条件性，描述性，不入臂级门）**：模型 C 相对模型 D（presence + gyrA
  突变总数）的增量——问「新颖性是否超出单纯的突变负荷」。另报 B 相对 E
  （presence + 已见替换计数）。
- **H0**：Δ = 0。
- **H0′（空轴，先于 H1/H2 判定）**：hold 半上该新颖性计数**没有任何
  carrier 基因组**。若成立 → 该臂 `FAIL_NULL_DEGENERATE`（不可检验），
  **不得**记作 `NULL`（后者才表示「检验过、未检出」）。

**本计划不检验、不声称**：fq 域其他符号（qnr/oqx/aac(6′)-Ib-cr）的位点
新颖性；parC/parE 等第二位点；序列层面的非 catalog 突变；pLM 表征与
presence 的优劣；跨域外推。

---

## 4. 数据面与盲态切分（冻结）

- **主标签面（primary）**：`results/rescue_law_generalization/labels_fq_extractable_genome_drug.csv`
  （4,613 基因组 / 6,934 行；drug ∈ {ciprofloxacin, levofloxacin, nalidixic acid}；
  species ∈ {Escherichia coli, Klebsiella pneumoniae}；`sir ∈ {R,S}`，无 I）。
- **敏感性标签面（sensitivity，仅普查 + 描述）**：
  `results/rescue_law_generalization/labels_fq_genome_drug.csv`
  （15,106 行 / 11,372 基因组；含未通过可提取过滤的记录，只用于展示
  「即使放宽标签面，novel-site carrier 也 ≤3」）。
- **特征来源**：`results/rescue_law_generalization/gene_inventory_nonbla.csv`
  （只读）。presence token 规则与 16 号 `feature_records` 完全一致：
  `feature_eligible == True` 的行取 `call_kind + ":" + gene_symbol = 1.0`。
  - `presence_scope == fq`（主）：只取 `fq ∈ domains` 的行（217 个符号）；
  - `presence_scope == global`（敏感性）：取全部 nonbla 行（与既有 rescue
    协议的 presence 定义一致）。
- **gyrA 调用集**：上述 inventory 中 `gene_symbol` 以 `gyrA_` 开头的行
  （全部 `call_kind == chromosomal_point`、`domains == fq`）；位置由
  `^gyrA_[A-Z](\d+)` 解析，替换 token = `gene_symbol` 原字符串。
  解析失败即 abort（不允许静默丢行）。
- **盲态两半**：`half = sha256(genome_id 的 utf-8 字节).digest()[-1] % 2`
  （B4-1/B4-2 同公式）。**half0 = CONFIRM/FIT，half1 = HOLD（判定面）**。
  该方向在冻结时确定，不因结果翻转；同一基因组的所有 drug 行必在同一半。
- **参考词表（两个，冻结）**：
  - **V1（主）**：CONFIRM 半内观测到的位置集合 `V_pos` 与替换 token 集合
    `V_tok` —— 这是字面意义的「训练已见」。
  - **V2（敏感性，先验声明）**：P = CONFIRM ∩ (`sha256 % 8 == 0`) 的
    ~535 个基因组上的词表。**为什么需要 V2**：V1 下 fit 行的新颖性计数恒为
    0，任何拟合系数必然为 0，C−A 的比较在数学上是恒等而非检验；V2 让 fit
    面上也有非零新颖性，使系数可识别。V2 只作为敏感性报告，V1 是主判定。
- **模型拟合面**：CONFIRM 半中不属于 P 的行（V1 与 V2 都用同一拟合面，
  避免词表泄漏）；**判定面**：HOLD 半全部行。

---

## 5. 特征与臂（冻结）

每个基因组 g（gyrA 调用集合 `M(g)`，位点 `pos(t)`）：

| 特征 | 定义 |
|---|---|
| `n_novel_site` | `#{t ∈ M(g) : pos(t) ∉ V_pos}` |
| `n_novel_subst_seen_site` | `#{t ∈ M(g) : pos(t) ∈ V_pos ∧ t ∉ V_tok}` |
| `n_seen_subst` | `#{t ∈ M(g) : t ∈ V_tok}` |
| `n_gyrA_mut` | `#{t ∈ M(g)}` |

臂（每格 species×drug 一个 DictVectorizer，fit 在拟合面该格行上，与 16 号
协议一致；四个计数列以**原始计数**（0–4 量级）追加为稠密列）：

- **A** = presence only（基线）
- **B** = A + `n_novel_subst_seen_site`
- **C** = A + `n_novel_site`（主）
- **D** = A + `n_gyrA_mut`（突变负荷控制）
- **E** = A + `n_seen_subst`

常量全 0 列在 sklearn LogisticRegression 下系数为 0、预测不变——这正是
`FAIL_NULL_DEGENERATE` 的数学表现，报告必须显式指出，**不得**当作 null 证据。

---

## 6. 模型与推断（冻结）

- **canonical 模型 = logreg**：`LogisticRegression(max_iter=2000, random_state=seed)`，
  项目 16 号同款。`seed ∈ {42,43,44}`；logreg 对 seed 恒定，报告中
  mean±std 的 std 记为 0 并注明。
- **rf**：`RandomForestClassifier(n_estimators=200, random_state=seed, n_jobs=-1)`
  （16 号同款），3 seed，**只**在主标签面 × V1 × fq scope × 臂 {A,B,C} 上跑，
  `secondary_descriptive`，不进臂级门。
- **xgb**：本机无 xgboost → 统一记 `NOT_RUN_NO_XGBOOST`（显式占位，不静默跳过）。
- **指标**：每格 AUROC（`sklearn.metrics.roc_auc_score`），macro = 可评价格
  （拟合面两类、判定面两类、判定行数 ≥ 20）的**无权平均**。
- **配对 grouped bootstrap**：在 HOLD 半**按基因组**有放回重抽（同一基因组
  的多个 drug 行整组进出，与项目 grouped 口径一致），B = 10,000，
  seed = 42；每次重抽在同一批基因组上重算所有臂的每格 AUROC，再取 macro，
  Δ = macro_arm − macro_A；95% 百分位 CI。非有限 replicate 丢弃并记录
  `n_boot_valid`（照 16 号惯例）。bootstrap 只对 **logreg seed 42** 做
  （「3-seed 用于模型面指标，bootstrap 用单 canonical 面」）。
- **3-seed 报告**：每格/宏观 AUROC 的 3-seed mean ± std；Δ 的 3-seed mean ± std
  同时给出（点估计层面），CI 以 seed 42 为 canonical。

---

## 7. 判定门（冻结，fail-closed）

**可估性下限（先于任何显著性问题）**：一个臂/对照可估，当且仅当

1. 该臂新颖性列在 **HOLD 半**有 **≥ 20 个不同 carrier 基因组**；且
2. 该列在**拟合面**非零行占比 **≥ 5%**（否则系数不可识别）；且
3. 判定面至少 1 个可评价格（两类、n ≥ 20）。

**判定词表（每臂/每对照只取一个）**：

| verdict | 条件 |
|---|---|
| `SIGNAL` | 可估 且 Δ 的 95% CI 下界 > 0 |
| `SIGNAL_NEGATIVE` | 可估 且 CI 上界 < 0（方向照实报告，不改判据） |
| `NULL` | 可估 且 CI 含 0 |
| `FAIL_NULL_DEGENERATE` | 不可估：carrier 不足 / 空轴 / 系数不可识别 |
| `FAIL_CLOSED_ERROR` | 该臂运行中任何异常（缺输入、解析失败、空特征矩阵、非有限 AUROC） |

**臂级总判定（冻结措辞）**：
- **SIGNAL** ⇔ H1 为 `SIGNAL`（主门只看 C−A；H2/B−A 作次门并列报告，不合并 α）；
- **NULL** ⇔ H1 可估且 CI 含 0；
- **NOT_ESTIMABLE** ⇔ H1 为 `FAIL_NULL_DEGENERATE`——**结论是「本语料无法
  回答该问题」，不是「无信号」，也不是「presence 淹没」**。

**fail-closed**：输入缺失 / sha 不匹配 / 解析失败 / 某臂异常 → 该臂
`FAIL_CLOSED_ERROR`，全部写进 verdict 表与 provenance；全局性失败（输入、
计划哈希）在写任何产物前 `SystemExit`。**不许静默跳过任何臂或格。**

**成功标准（交付即算成功，不依赖 SIGNAL）**：
1. 计划与脚本哈希绑定校验通过；
2. 普查表逐值可复算（§2 的数字在 `novelty_census.csv` 中复现）；
3. 所有臂 × 面 × 参考定义都有 verdict 行（含 DEGENERATE / NOT_RUN），
   0 个静默缺失；
4. 每个产物有 `.sha256` sidecar，provenance 含全部输入哈希；
5. 报告含「不可估」与「null」的严格区分与非声称清单。

---

## 8. 排除规则（冻结）

1. 标签行：`sir ∉ {R,S}` 的行剔除（本面实际无 I；若出现则剔除并计数）。
2. 同一基因组的所有行必须同半；跨半即 abort（哈希公式自洽检查）。
3. gyrA 调用解析失败（非 `gyrA_<AA><num>`）→ abort，不丢行。
4. presence token 只认 `feature_eligible == True`；fq scope 额外要求
   `fq ∈ domains`。其余行不参与特征，但在普查中单列计数。
5. 判定面行必须属于 HOLD 半；CONFIRM 行只进拟合与普查，不出现在任何
   verdict 的 AUROC 中（V2 的 P 面只用于描述性诊断，单列标记 `diagnostic`）。
6. **不改既有数字**：`data/processed/**`、`results/rescue_law_generalization*/**`、
   `results/prereg_confirm/**` 全部只读；本轮只写
   `results/gyra_site_novelty/` 下新文件。
7. **禁止事项**：不 git commit/push；不动 `tests/test_ci_hygiene.py` 白名单；
   不覆盖任何既有产物；不写 `experiments/LOG.md`（LOG 条目在全部收尾后
   由独立步骤写入）。

---

## 9. 产物清单（全部新文件 + `.sha256` sidecar）

- `prereg_gyra_site_novelty.md`（本文件）及其 sidecar
- `gyra_site_novelty_report.md`
- `gyra_site_novelty_deviations.md`（零偏差也列出）
- `provenance_gyra_site_novelty.json`
- `gyra_token_census.csv`（token × species × half：基因组数、行数、R 率）
- `novelty_census.csv`（label_surface × ref_def × half × novelty_class：
  事件数、carrier 基因组/行数）
- `arm_cells.csv`（surface × ref × scope × arm × model × seed × cell：AUROC、n、状态）
- `paired_delta_macro.csv`（contrast × model × seed：Δ、CI、n_boot_valid）
- `paired_delta_cells.csv`（contrast × cell：Δ、CI）
- `arm_verdicts.csv`（每臂/对照：可估性量、Δ、CI、verdict、reason）
- `dose_response.csv` + `dose_response_stats.json`（novel-site 计数 / 突变总数
  / 已见替换 对 log2 MIC 的 Spearman；空轴显式标记）
- `fig_novelty_support.png`、`fig_presence_auroc.png`
- `work/`（m3 上的分块日志与中间件，不入库）

---

## 10. 解读模板（冻结措辞）

- **NOT_ESTIMABLE（预期，见 §2）**：
  「本语料的 fq gyrA 调用是 catalog 限定的：可提取标签面内只有 83/87 两个
  位置、9 种替换，两半都含这两个位置；novel-site 事件在 hold 半为 0，
  novel-substitution 亦为 0（唯一参考外替换 S83V 的 3 个基因组全在 confirm
  半）。因此**位点级新颖性轴在该语料中无支撑，检验不可估**——不称『无信号』，
  不称『presence 淹没』，也不外推为『新颖位点突变不带耐药信号』。」
- **NULL**（仅当可估时）：「在可估 support 内，novel-site 计数相对 presence
  无增量（Δ 的 95% CI 含 0）；presence 基线 AUROC = …。**cell-level 非独立、
  genome-level resample**；不外推跨域。」
- **SIGNAL**：「novel-site 计数在 hold 半提供超出 presence 的可分信号
  （Δ = …，CI = [..,..]）；n_carriers = …（≥20 门内）。」
- 若某臂 `FAIL_CLOSED_ERROR`：必须写明失败点与影响范围，禁止只报其余臂。

---

## 11. 非声称清单

1. 不构成「pLM 表征优于 presence」或任何模型优劣比较；
2. 不涉及 G5 / S181T；
3. 不把 catalog 限定下的零事件解读为生物学上「不存在新颖位点耐药突变」；
4. 不把 fq 域结论外推到 bla 家族或其它符号；
5. 不改写 H 线救援定律的任何既有数字。

---

## 12. 运行命令（预定）

```bash
# 在 m3（执行机）上，仓根：
.venv-ci/bin/python experiments/gyra_site_novelty_eval.py --mode all --dry-run   # 小样本干跑
nohup .venv-ci/bin/python experiments/gyra_site_novelty_eval.py --mode all \
      > logs/gyra_site_novelty_m3.log 2>&1 &
```

`--self-check` 为纯逻辑自检（合成输入，不读仓库产物），由
`tests/test_gyra_site_novelty.py` 以 subprocess 模式覆盖。

---

*本计划的假设 / 特征 / 模型 / 判定门 / 排除规则冻结后不再改；仅允许回填
脚本 sha256 与记录修订。*