# 新耐药基因预警器（A4.1 路由工件）使用指南

> **canonical 状态**：本目录数字为 **m4 本地代跑原值**（lbfgs 口径），不是 canonical。
> - 2026-11-04：win4070 canonical 复跑未产出（fail-closed，见 `results/rf_canonical_v20261104/status/`）。
> - **2026-11-08：canonical 已产出** → `results/router_deployment_canonical/win4070_stat/`（`liblinear_dual` 口径；
>   跨机闸改为按格统计带 `max(floor, 1/(n_test_R·n_test_S), 0.05·SE)`），对账见
>   `results/router_deployment_canonical/RECONCILE_H3_QUANTSTEP.md`。

方法 of record：A4.1「zs 否决路由」（`scripts/fusion_08_zs_veto_routing.py`；
canonical 判据读数见 `results/rf_canonical_v20261102/RECONCILE_REPORT.md` §5：
fail-closed family 救援保持 7/10、CI 口径 10/10、random/time 显著回退 0）。
工件封装：`scripts/36_rescue_router_predict.py`；部署回放：
`experiments/router_deployment_replay.py` → `results/router_deployment/`。

## 它是什么

给定**新来的基因组/等位基因**，逐 (物种, 药) 格输出耐药风险分 + 路由决策轨迹 +
可信度档。路由器自己判断该基因组的耐药基因是否属于「训练里没见过的新家族」：

* `IN_DISTRIBUTION` — 走 presence（基因存在性/k-mer）臂：这类内容模型见过；
* `NOVEL_DETECTED` — 走嵌入臂（ESMC-600m 基因组表征），必要时叠加零样本(zs)修正。
  **救援就发生在这里**：presence 对新家族通常塌到 ~0.5 甚至反向，嵌入臂仍保留信号；
* `STRUCTURAL_GAP` — 该格存在少数类结构缺口（`UNAVAILABLE_CLASS_COUNTS` /
  `ROUTE_FAILED` / `DEFAULT_NO_OOF`）。分数照给（fail-closed 默认路由），
  但**不可信**，必须逐条披露、不得进决策。

## 适用于什么域

只适用于**基因内容新颖性**（novel-family OOV）：新基因组携带训练词表/家族表里没有的
β-内酰胺酶家族。early_warning 回放（train ≤2009 纯 TEM/SHV → test 2010–2017 纯 CTX-M）
就是这个域的极端情形。

**但「新颖」只是必要条件，不是充分条件。** 门控只看基因内容，不看嵌入臂在新域上是否
仍有信号；`results/router_deployment/deploy_report.md` 的部署回放给出了反面证据：
early_warning 的 392 个 test 基因组 100% 命中新颖门，路由却把 presence 本来仍有信号的格
（`E. coli / cefotaxime`，presence AUROC 0.868）也换给了表现更差的嵌入臂，
logreg 6 个可评格里 4 格显著回退。上生产前必须先看该域的**嵌入臂 vs presence 单臂对比**
（B4a 型基线），只有嵌入臂确实更好的药格才值得让路由接管。

## 不适用于什么

1. **时间型漂移**：家族/基因内容不变、只有表型分布随年代漂移（time split）时，
   novelty 门恒为 0，路由 = presence。canonical 结论是 random/time 上路由的价值
   仅在于「不掉点」（Δ(route−presence) 中位 +0.000、显著回退 0 格），**不是**增益。
2. **少数类结构缺口格**：canonical family 6 格、time 3 格；本回放里
   `E. coli / meropenem`（train 只有 1 个 R 且独立成组）三模型全为 `DEFAULT_NO_OOF`。
3. **零填充嵌入**：查询基因组不在嵌入缓存内时，嵌入臂分数无定义。默认给
   `embedding_missing=True` 旗标（零填充仍会出分）；`--strict-embeddings` 直接 raise。
   先补提取嵌入（`--genome-embeddings` 传 npz overlay），否则按不可评处理。
4. 非 β-内酰胺酶表型、非本 label 体系（CLSI/EUCAST 折点版本）不做外推。
5. **跨臂、跨格的绝对分数不可比**：路由分来自不同分类器（presence / 嵌入 / 嵌入+zs），
   概率标度各不相同（logreg 的嵌入臂在 `E. coli / cefotaxime` 上整体压在 0.02 附近）。
   只有一个全局 0.5 切割时，这些格会**静默地不报警**。要用报警率口径就取排名预算
   （每格每臂报警容量 `ceil(10% × n)`，并列处按行序截断，`*_tie_frac_at_cut` 披露并列占比），
   或按格重新校准；工件输出的是排序 + 决策档，不是校准概率。
   注意本项目的分数并列极多（`xgb / meropenem` 全格 288 行同分、`xgb / ampicillin` 229 行
   同分、`xgb / cefotaxime` 159/279 同分），预算口径的**绝对**命中数因此带任意成分，
   只能在「同格、同预算、两臂对照」的语境下读，并核对 `*_tie_frac_at_cut`。
   预算还决定了 recall 的上限（容量 ≈ 10% 时，R 基率 99% 的格 recall 最多也只有 ~0.1，
   precision 高是基率不是判别力）。

## 命令

```bash
# 自检（纯合成，不读仓库产物；.venv-ci 也能跑，不需要 xgboost）
.venv/bin/python scripts/36_rescue_router_predict.py --self-check
.venv-ci/bin/python scripts/36_rescue_router_predict.py --self-check

# 拟合：只在验证过的 frozen split 的 train 侧学参数并打包成 bundle
.venv/bin/python scripts/36_rescue_router_predict.py fit \
    --split early_warning --bundle-dir models/rescue_router_early_warning

# 预测 A：call 列表口径（含染色体点突变/启动子位点）
.venv/bin/python scripts/36_rescue_router_predict.py predict \
    --bundle-dir models/rescue_router_early_warning \
    --calls new_genomes.csv --out-prefix out/preds

# 预测 B：蛋白 FASTA 口径（一条记录 = 一个携带的等位）。
# 只有 100% 序列相等才复用已知符号；否则按 5-mer Jaccard 给家族提示，
# 并命名为 blaNOVEL-<sha8>（家族未知 = 门控判定为新颖 = fail-closed 方向）
.venv/bin/python scripts/36_rescue_router_predict.py predict \
    --bundle-dir models/rescue_router_early_warning \
    --fasta novel_proteins.fa --species "Escherichia coli" --out-prefix out/preds

# 部署回放（写出 results/router_deployment/ 全套产物 + sidecar）
.venv/bin/python experiments/router_deployment_replay.py
.venv/bin/python experiments/router_deployment_replay.py --self-check
```

`--calls` 需列 `genome_id,gene_symbol`，可选 `species,call_kind,family,
feature_eligible`；`call_kind` ∈ `bla_protein|chromosomal_point|bla_promoter_point`，
非 `bla*` 符号必须显式给 `call_kind`（否则 fail-closed 报错）。
输出：`<prefix>_summary.csv`（每 genome×药×模型的风险分、各臂分、所选臂、
novelty、可信度档）与 `<prefix>_trace.csv.gz`（每 seed 的决策明细）。

## 复现与完整性

* bundle 载入即 fail-closed：manifest sidecar → 逐成员 sha256 → 嵌入缓存 sha 必须等于
  fit 时记录 → 缓存 `labels_sha256` 必须等于 bundle；任一不符 `SystemExit`。
* 换模型 / 换嵌入 / 换 split 必须重新 `fit`；`provenance.json` 记录全部输入 sha、
  bundle manifest sha 与脚本 sha，`results/router_deployment/*` 均带 `.sha256` sidecar。
* 阈值精度：路由参数在 bundle 里以 `routing_params.jsonl`（JSONL，逐值 `repr`）存储，
  `routing_params.csv` 只是给人看的镜像，读回一律 `float_precision="round_trip"`。
  原因：CSV 默认解析器会把 `t=0.14285714285714285` 读成低 1-ULP 的
  `0.1428571428571428`，而路由用的是严格不等式 `novelty > t`，正好压在阈值上的行
  （本项目中 `t = 1/7`，17 个基因组）会被静默切到错误的臂，单格 AUROC 差 7.5e-2。
  **手工编辑 CSV 镜像不会改变行为**；阈值属于 bundle 的完整性校验范围，改阈值 = 重新
  `fit`（`fit` 从训练划分重算，脚本不提供手改阈值的入口，这正是刻意的 fail-closed 设计）。
* 命中率口径：排名预算（top 10%，`q` 前缀列）为本回放新定义；固定 0.5 分数切割
  （**非预注册**诊断）、按年分层同样是本回放新定义，
  多重比较未校正；格级结论沿用 B4a reportable 规则（min(R,S)≥2 且 n≥10），
  退化格与「该药无 AST 记录」的行照实披露。
