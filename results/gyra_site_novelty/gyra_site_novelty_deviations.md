# gyrA 位点级新颖性检验：偏差与实现细节记录

- 日期：2026-11-04；执行机：localhost（本机 hostname 未设置；按三机分工署名 m3max）
- 计划 sha256：`82da5c8bc4b31fbaa35a193a340678954beae42c6c5cdbe37e318e6588c56bfa`；脚本 sha256：`57927aa7ea170ab788a7fadf67bcd83cfbc89f12c6979b269f1a9716046852df`

## 1. 计划判据偏差

- 无。假设 / 特征 / 模型 / 判定门 / 排除规则均按冻结计划执行。

## 2. 计划未细化、在代码中固定下来的实现细节

1. **MIC 口径**（计划 §9 只写「log2 MIC」，未细化）：取 `mic_value` 为数值、`mic_unit == mg/L`、`method ∈ {MIC, Broth dilution, Agar dilution}` 的 AST 行（排除 disk diffusion / mm 与 Computational Prediction），同一 genome×drug 取中位数；剂量-形式为描述性，不入判定门。
2. **gyrA 不可及行**：inventory 中 17,715 行 gyrA 调用有 17 行 `feature_eligible=False`（9 个基因组）；按计划 §4 字面执行**全部保留**（计数轴），presence token 仍按 16 号规则只取 eligible 行。已核对：落在 fq 可提取标签面的只有 4 行 / 2 个基因组（`573.13090` half0、`573.13734` half1，均为已见替换 D87N+S83I），因此**不改变任何 novel-site / novel-subst carrier 计数，也不改变任何判定**；但它们使这 2 个基因组的 `n_gyrA_mut` / `n_seen_subst` 各 +2（D/E 描述性臂），若改成只取 eligible 行，这两格（2 个基因组 × 2 药）的负荷计数会归 0。
3. **V2 的存在理由**：V1（CONFIRM 半词表）让 fit 面新颖性列恒为 0，C−A 在数学上是恒等而非检验；V2（P = CONFIRM ∩ sha%8==0）让系数可识别，但只作敏感性报告，主判定仍用 V1。

## 3. 未运行项（显式占位，非静默跳过）

- `xgb`：执行机无 xgboost → 全部记 `NOT_RUN_NO_XGBOOST`；属 `secondary_descriptive`，不改判定。
- 敏感性标签面（`labels_fq_genome_drug.csv`）：按计划只做普查，不做拟合。
- rf：只跑主面 × V1 × fq scope × 臂 {A,B,C}，3 seed，描述性。
- **图**：两张 PNG 由 `--mode figures` 在 m4air 本地渲染（m3 执行机无 matplotlib），输入与主跑同一批 CSV；渲染机与判定执行机不同，判定与所有表值不受影响。

## 4. 空轴 / 不可估清单

- V1 × fq × B_minus_A：FAIL_NULL_DEGENERATE（carriers_hold=0 < 20）
- V1 × fq × C_minus_A：FAIL_NULL_DEGENERATE（carriers_hold=0 < 20）
- V1 × global × B_minus_A：FAIL_NULL_DEGENERATE（carriers_hold=0 < 20）
- V1 × global × C_minus_A：FAIL_NULL_DEGENERATE（carriers_hold=0 < 20）
- V2 × fq × B_minus_A：FAIL_NULL_DEGENERATE（carriers_hold=0 < 20）
- V2 × fq × C_minus_A：FAIL_NULL_DEGENERATE（carriers_hold=0 < 20）
- V2 × global × B_minus_A：FAIL_NULL_DEGENERATE（carriers_hold=0 < 20）
- V2 × global × C_minus_A：FAIL_NULL_DEGENERATE（carriers_hold=0 < 20）

## 5. 失败臂（fail-closed 留证）

- 无失败臂；所有预注册臂均产出判定行。

