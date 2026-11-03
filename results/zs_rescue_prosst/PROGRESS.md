# PROGRESS — D4b ProSST-2048 结构条件臂（zs_rescue_prosst）

状态：**已收口（2026-11-02）**，遗留见报告 §5。判读：ProSST 臂补活 **2/14**（可评 10 格），
未突破封顶；同跑最佳仍是 `indep_esmc-600m` 3/14。含 rf 读数 `pending_canonical_win4070`。

## 已完成

1. **设计判断**：`indep` scheme 打分背景恒为家族 WT 参考（`zs_08` forward `seqs[ref_id]`），
   故本臂只需折 **9 个 distinct ref_allele**，不是 92 条等位。
2. **折叠（m3，CPU fp32，nice -n 10，4 线程，ESMFold2 3 loops × 15 steps）**：9/9 ok，
   pLDDT 0.9735–0.9781，每条 220–247s；ledger `structures/summary.csv`（sha `3c399c549fa1f4db`）
   + `fold_events.jsonl` + sidecar，已 rsync 到 `results/zs_rescue_prosst/structures/`。
   另折 KPC-2 校准两套：CPU 3×15（262.9s，pLDDT 0.9700）、CPU 10×50（641.4s，pLDDT 0.970493）。
3. **SST token 量化**：9 条，缓存 `sst_tokens/<ref>.json`（按 pdb_sha256 失效）；
   gate4（quantizer 读回的 aa_seq 逐残基等于 `allele_seqs.fa[ref]`）通过。
4. **打分**：`scores/allele_score_indep_prosst2048.csv`（92 行，sha `95db239a0772aa5b`，
   **重跑逐字节可复现**）+ `indep_prosst2048_mutations.csv`（159 替换）+ provenance。
   71 次 masked forward（按 (ref,pos) 去重），6 条 0 替换等位记 0.0，ΔLLR 范围 −8.90…+7.55。
5. **修复两个缺陷**（详见 `zs_rescue_prosst.md` §3）：
   - ProSST-2048 checkpoint **缺 LM head**、每次加载随机初始化 → 加 `tie_lm_head()`（fail-closed），
     tie 后两次加载 logP Δ=0.0。**注：`scripts/23_prosst_score.py` 无此 tie，其既有 ProSST 数字待复核**（未改 23）。
   - pLDDT 解析列错位（`" CA "` 右对齐）→ 修正。
6. **降档校准**：`fold_sampling_calibration.{json,md}` — 3×15 CPU vs canonical MPS 10×50 结构 token
   一致率仅 **0.529**（CPU 10×50 vs MPS 更差 0.512；两套 CPU 互认 0.8225），mean |ΔLLR| 0.680。
   → 本臂只能同口径横比，绝对值不可与 GPU canonical 臂比较。
7. **评测**：`zs_09` 6 臂（含 `indep_prosst2048`）跑完，`paired_delta.csv` 624 行（480 OK），
   14 边缘格；presence 16/16、embedding 16/16、D1 一致性闸全通过；
   `zs_rescue_prosst_eval.md` / `profile_cells.csv` / `profile_strata.csv` / `provenance.json` 落盘。
8. **报告**：`zs_rescue_prosst.md`（headline、9-ref 设计、缺陷、校准、遗留、产物 sha）。

## 未做 / 下一步

- rf 4 格未跑（win4070 上另一 agent 在跑 canonical 批，本轮未上 4070）→ 待补。
- `joint_prosst2048`（per-allele 结构）需 92 条折叠：m3 CPU canonical 10×50 约 16–17 h，3×15 约 5.7 h。
- GPU 空出后用 canonical 10×50 MPS 重折 9 条 ref 复核补活计数。
- `scripts/23_prosst_score.py` 的 untied-head 缺陷需修并复核既有 ProSST 产物。
- 补活格的结构敏感位点归因未做。
