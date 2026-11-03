# Joint ProSST-tied 臂结论（H1-A）：joint_prosst2048 = 3/14，未突破 indep_esmc-600m 的 4/14

日期：2026-11-04 · 产出机器：折叠 m3max（mps）/ 打分与评测 m4air / canonical 评测 win4070
（RTX 4070 机，repo@3805f0f，`~/miniforge3/envs/amr` python 3.12.15, xgboost 3.4.1）

## 问题

ProSST-2048 的 **joint 打分臂**（结构→token→dllr，LM head 显式 tie，头 sha256
`42146fdf9793…482b72` 硬门通过）能否在 family 救援评测中突破
indep_esmc-600m 的 canonical 上限 **4/14**？

## 回答

**不能。canonical（logreg/rf/xgb × 3 seeds，与 4/14 同分母同机）joint_prosst2048 = 3/14。**

| scheme | canonical n/14 | 救援格 (drug/model) |
|---|---|---|
| indep_esmc-600m（锚上限） | **4/14** | aztreonam/logreg, ceftazidime/logreg, ceftazidime/rf, meropenem/logreg |
| joint_esmc-6b | 3/14 | aztreonam/logreg, ceftazidime/rf, meropenem/logreg |
| **joint_prosst2048（本臂）** | **3/14** | aztreonam/logreg, ceftazidime/logreg, ceftazidime/rf |
| indep_prosst2048 | 3/14 | 同 joint_prosst2048 三格 |
| indep_ambloop | 2/14 | aztreonam/logreg, ceftazidime/rf |
| indep_ctxm14dms / indep_ambdist | 1/14 | ceftazidime/rf |

逐格 Δ(emb+zs vs presence)，95% paired bootstrap CI（B=10,000，unit=genome_id）：

| 格 | joint_prosst2048 | indep_prosst2048 | indep_esmc-600m |
|---|---|---|---|
| aztreonam/logreg | +0.2918 [0.071, 0.492] ✓ | +0.2918 ✓ | +0.2482 ✓ |
| ceftazidime/logreg | **+0.1339 [0.041, 0.225] ✓** | +0.1273 ✓ | +0.1759 ✓ |
| ceftazidime/rf | +0.2556 [0.164, 0.347] ✓ | +0.2583 ✓ | +0.2567 ✓ |
| meropenem/logreg | −0.0288（不显著，AUROC 0.327） | −0.0288 | **+0.5847 [0.530, 0.641] ✓** |

- joint 与 indep 的 ProSST 双臂在 tied 口径下**格集合完全一致**（3/14），joint 在
  ceftazidime/logreg 点值略优（0.795 vs 0.789）；两臂都**缺 600m 独有的
  meropenem/logreg**（600m 在该格近乎完美 0.941）。
- xgb 全臂 0 救援；救援集中在 logreg/rf——与既有画像一致。
- 对照 joint_esmc-6b：ProSST joint 臂赢回 ceftazidime/logreg（6b 该格
  +0.0285 过零），丢掉 meropenem/logreg——互有攻守，总数打平（3/14）。

## 本地速读参考（logreg/xgb，14 格中无 rf 臂）

`results/zs_rescue_prosst_joint/`：joint_prosst2048 = 2/14、indep_prosst2048 = 2/14、
indep_esmc-600m = 3/14（rf 两格不可见所致），与 canonical 方向一致；headline 以
canonical 三模型表为准。

## 管线与质量门（如实记录）

1. **折叠（m3max, mps, fp32, num_loops=10, steps=50, diffusion=1, seed=0）**：
   95/95 pdb = 92 等位 ∪ 3 ref（CTX-M-9/200/40），ledger 全 ok，pLDDT 0.970–0.975；
   逐 pdb sha 与 ledger 一致；`results/zs_rescue_prosst/structures_joint/`。
   **口径注记**：本次折叠为 fp32；22 号 canonical 基线为 bf16+autocast。同档 KPC-2
   质量门：`structures_calib_kpc2_mps/` pLDDT=0.9702 vs canonical bf16 0.9694832563400269，
   |Δ|≈7e-4，采样档等效 → fp32 偏差不影响可比性结论。
2. **打分（m4air, .venv-prosst）**：zs_12 `--scheme joint`，tied 头 sha 硬门
   （EXPECTED_TIED_HEAD_SHA 匹配 42146fdf9793…）；
   `scores/allele_score_joint_prosst2048.csv`：n_alleles=92、n_fold_keys=95、
   n_mutations=159、zero_sub=6、distinct_dllr=87、dllr∈[−8.188, +8.035]、
   masked_forwards=228。三件产物 sidecar 全部 `shasum -c` OK。
3. **评测 fail-closed 闸（win4070 canonical）**：presence 24/24、embedding 24/24
   复现（gate_tol 1e-3）、d1 闸 14 格 within 1e-06、edge=14；
   本地速读同样全闸通过（16/16 ×2、d1 10 格）。
   zs_09 脚本两机 sha256 一致（`82ca997b…50bd66`）。

## 结论句（可用于报告）

> ProSST-2048 joint 臂（tied LM head、结构折叠到 token 的联合 dllr）在 family 救援
> canonical 评测中取得 3/14，与其 indep 孪生臂同格同分，未突破 indep_esmc-600m 的
> 4/14 上限；差距集中于 meropenem/logreg（600m 独占，Δ+0.58）。joint 化对 ProSST
> 无额外增益、亦无损失——结构信息在该 backbone 上已主要由 indep 通道吸收。

## 产物清单

- `results/zs_rescue_prosst_joint_canonical/`：paired_delta.csv、profile_cells.csv、
  profile_strata.csv、provenance.json、zs_rescue_prosst_joint_canonical_eval.md、
  joint_arm_verdict.md（本文件）——各带 .sha256，4070 产 → m4 回传双侧验签一致。
- `results/zs_rescue_prosst_joint/`：本地速读同构四件套 + md。
- 4070 日志 `~/amr-plm/logs/zs09_joint_canonical.log`；m4 日志
  `logs/zs09_joint_local_eval.log`。
