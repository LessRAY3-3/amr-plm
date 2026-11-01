# Stage-E TTA 正式报告：esmc-600m family 折转导式 MLM 自适应（E2）

日期：2026-11-01　执行机：**win4070**（RTX 4070 Laptop 8G，conda `amr`，torch 2.14.1+cu126）
脚本：`experiments/tta_family_adapt.py`（sha256 `b38a06fc…a9754ed`，与 m4 一致；win4070 仓库
commit `8dc9d25`，脚本为未跟踪文件）　设计：`results/tta_family/design_note.md`（2026-10-31）

> **设定注记（必随引用）**：本实验为**转导式（transductive / unlabeled-test-adaptation）**——
> 自适应合法消费 family 折**测试侧无标签序列**。两臂在同一转导协议下比较；不得表述为标准
> inductive 泛化。语料极小（**12 条唯一序列**）；适应随机性为**单 mlm-seed（42）**
> （分类侧仍 3-seed）；v1 LoRA 只挂 trunk `nn.Linear`（各层 `attn.out_proj`）。

## 0. 结论（headline）

**TTA 假设在 esmc-600m 上不成立。** 主臂（LoRA-MLM 100 步，design 值）24 个 OK 格中
**0 格显著改善**（ΔCI_lo>0）、**5 格显著恶化**（ΔCI_hi<0）、8 格 Δ 精确为 0（排序完全不变）；
mean Δ = **−0.097**、median Δ = **−0.010**。B 路 zs 救援的 3 个边缘格（esmc-6b zs 口径）上
TTA 增量全为 **0.0000 / −0.0123 / +0.0000**——**TTA 未能叠加改善 zs 救援格**。
full-MLM 容量佐证臂（遗留①排查）：MLM loss 平坦（1.078→1.086，无学习），效应为漂移噪声
（4 显著正 / 3 显著负 / mean −0.009），**不支持"LoRA 容量不足"解释**。

## 1. 运行配置（双臂）

主臂 = `--model esmc-600m --adapt-mode lora --adapt-steps 100 --batch-size 8 --mlm-seed 42
--device cuda --run-name formal600m_lora`（全 (species,drug) × logreg/rf/xgb × seeds
42/43/44 × grouped paired bootstrap **B=10,000**，单位 genome_id）。对照臂（未适应 backbone）
在同一进程内先行嵌入，**内建**，无需另跑 `--adapt-mode none`。
佐证臂 = 同上 `--adapt-mode full --adapt-steps 20 --batch-size 4`（`formal600m_full_s20`；
**as-executed 偏离**：batch 8 在 8G 卡 OOM（证据 `tta_family_formal600m_full_s20.oom_batch8.log`，
峰值 6.99 GiB），降为 4 + `expandable_segments`；步数取设计允许的"小步数"20；lr=1e-5 设计值）。

- 超参均 design 值，未对 family 测试标签调参。LoRA 可训练参数 **663,552**（36 层 out_proj ×
  2 × r8 × d1152）；MLM loss **1.039 → 0.527**（100 步，wall 25.6 s）——**适应确实学到了 MLM**。
- full 臂可训练 575,036,992（全参）；loss 1.078→1.086（20 步内无下降趋势）。
- 墙钟：LoRA 正式跑全程 ≈ 3 min（模型加载 3 s；嵌入 354 等位 ×2 臂各 ≈ 5 s；eval ≈ 1.5 min）。
- 输入契约 fail-closed 逐次重验：labels sha `38a5a4f6…ffa2e`、split arrays sha
  `8dc1dee2…03ac`、FASTA sha `27fcb06e…2026`（与 m4 逐字节一致）。

## 2. 防泄漏复核（逐次重验，全部通过）

| 检查项 | formal600m_lora | formal600m_full_s20 |
|---|---|---|
| `corpus.json.sir_column_read` | **false** | **false** |
| train/test 等位交集 `n_allele_ids_shared_across_sides` | **0** | **0** |
| 语料序列 sha256（12 条，L=291，13 唯一 test 等位去重） | `e4d4923f99e7…` | `e4d4923f99e7…`（同） |
| labels/fasta/variants/split sha 与冻结契约 | 一致 | 一致 |
| `provenance.anti_leakage`（adapt 零标签、sir 仅 eval 读） | 记录 | 记录 |

`build_adaptation_corpus` 签名不含 labels frame（结构级）；两臂共用同一 eval 代码与
bootstrap 种子；presence 特征逐 cell 只 fit 一次、适应不可能改变它。
**管线交叉验证**：对照臂 AUROC 与已验收 `embed_baseline` family canonical **逐格精确一致**
（pip/tazo×logreg 0.9592、ertapenem×logreg 0.7534、meropenem×logreg 0.3237、
ceftazidime×xgb 0.7828 …），且两正式跑的 control AUROC 24 格逐一相同——win4070 上
评测内核复用无误。

## 3. 主读数：AUROC(adapted) − AUROC(control)，LoRA-100 主臂（E. coli，24 OK 格）

Δ 与 95% CI = test 基因组级 grouped paired bootstrap（B=10,000，seed 42）。

| drug | model | n_test (R/S) | AUROC ctrl | AUROC adapt | Δadapt−ctrl [95% CI] |
|---|---|---|---|---|---|
| ampicillin | logreg | 253 (252/1) | 0.129 | 0.129 | +0.000 [+0.000, +0.000] |
| ampicillin | rf | 253 (252/1) | 0.256 | 0.129 | **−0.127 [−0.168, −0.087]** |
| ampicillin | xgb | 253 (252/1) | 0.500 | 0.193 | **−0.308 [−0.337, −0.278]** |
| aztreonam | logreg | 47 (25/22) | 0.364 | 0.364 | +0.000 [+0.000, +0.000] |
| aztreonam | rf | 47 (25/22) | 0.406 | 0.253 | −0.153 [−0.353, +0.040] |
| aztreonam | xgb | 47 (25/22) | 0.402 | 0.334 | −0.068 [−0.224, +0.080] |
| cefotaxime | logreg | 304 (298/6) | 0.419 | 0.417 | −0.001 [−0.005, +0.000] |
| cefotaxime | rf | 304 (298/6) | 0.627 | 0.611 | −0.016 [−0.353, +0.308] |
| cefotaxime | xgb | 304 (298/6) | 0.628 | 0.480 | −0.148 [−0.495, +0.038] |
| ceftazidime | logreg | 275 (169/106) | 0.353 | 0.359 | +0.005 [−0.006, +0.024] |
| ceftazidime | rf | 275 (169/106) | 0.326 | 0.314 | −0.012 [−0.067, +0.045] |
| ceftazidime | xgb | 275 (169/106) | 0.783 | 0.239 | **−0.544 [−0.645, −0.438]** |
| ceftriaxone | logreg | 86 (83/3) | 0.528 | 0.520 | −0.008 [−0.035, +0.000] |
| ceftriaxone | rf | 86 (83/3) | 0.604 | 0.436 | −0.169 [−0.548, +0.471] |
| ceftriaxone | xgb | 86 (83/3) | 0.500 | 0.500 | +0.000 [+0.000, +0.000] |
| ertapenem | logreg | 75 (2/73) | 0.753 | 0.753 | +0.000 [+0.000, +0.000] |
| ertapenem | rf | 75 (2/73) | 0.719 | 0.753 | +0.034 [+0.000, +0.095] |
| ertapenem | xgb | 75 (2/73) | 0.500 | 0.500 | +0.000 [+0.000, +0.000] |
| meropenem | logreg | 296 (1/295) | 0.324 | 0.324 | +0.000 [+0.000, +0.000] |
| meropenem | rf | 296 (1/295) | 0.653 | 0.327 | **−0.325 [−0.424, −0.227]** |
| meropenem | xgb | 296 (1/295) | 0.500 | 0.500 | +0.000 [+0.000, +0.000] |
| piperacillin/tazobactam | logreg | 302 (2/300) | 0.959 | 0.959 | +0.000 [+0.000, +0.000] |
| piperacillin/tazobactam | rf | 302 (2/300) | 0.758 | 0.523 | −0.235 [−0.512, +0.007] |
| piperacillin/tazobactam | xgb | 302 (2/300) | 0.918 | 0.673 | **−0.245 [−0.295, −0.198]** |

（另 12 格 K. pneumoniae 为 SINGLE_CLASS_TEST / 24 格 UNAVAILABLE_CLASS_COUNTS，NaN 记录
在 `summary.csv`/`paired_delta.csv`，family 折测试侧结构性为 E. coli CTX-M。）

**分布**：显著正 **0/24**；显著负 **5/24**；|Δ|<1e-9 **8/24**（多为 logreg——适应后排序完全不变）；
mean **−0.097**，median **−0.010**。阴性照实报告。注意 amp/mero/ert/pip-tazo 格
n_test_R ≤ 2（或 ≤1 S），AUROC 由极少数基因组排序决定，CI 解读需带此不平衡注记；
类别相对均衡的 aztreonam（25/22）与 ceftazidime（169/106）同样无改善。

**预注册 win 格**：pip/tazo×logreg Δ=+0.000（0.9592 保持）；ertapenem×logreg Δ=+0.000
（0.7534 保持）；ceftazidime×xgb **Δ=−0.544（显著恶化）**——TTA 未进一步改善任何赢格。

## 4. 与 B 路 CTX-M 救援格对照（zs_rescue，zs=esmc-6b 主口径）

边缘格定义 = research-A canonical `embedding vs presence` ΔCI_lo ≤ 0（14 格）。
B 路补活（`embedding+zs vs presence` ΔCI_lo > 0）= **3/14**：aztreonam×logreg、
ceftazidime×rf、meropenem×logreg。

| drug | model | AUC(emb) | B: zs vs pres [95% CI] | B 补活? | TTA: Δadapt−ctrl [95% CI] |
|---|---|---|---|---|---|
| aztreonam | logreg | 0.364 | **+0.283 [+0.076, +0.475]** | 是 | +0.000 [+0.000, +0.000] |
| aztreonam | rf | 0.406 | −0.085 [−0.281, +0.133] | 否 | −0.153 [−0.353, +0.040] |
| aztreonam | xgb | 0.402 | −0.158 [−0.322, +0.018] | 否 | −0.068 [−0.224, +0.080] |
| cefotaxime | logreg | 0.419 | −0.480 [−0.781, −0.154] | 否 | −0.001 [−0.005, +0.000] |
| cefotaxime | rf | 0.627 | +0.063 [−0.050, +0.173] | 否 | −0.016 [−0.353, +0.308] |
| cefotaxime | xgb | 0.628 | −0.072 [−0.345, +0.232] | 否 | −0.148 [−0.495, +0.038] |
| ceftazidime | logreg | 0.353 | +0.029 [−0.041, +0.100] | 否 | +0.005 [−0.006, +0.024] |
| ceftazidime | rf | 0.326 | **+0.257 [+0.165, +0.348]** | 是 | −0.012 [−0.067, +0.045] |
| ceftriaxone | logreg | 0.528 | −0.347 [−0.738, +0.288] | 否 | −0.008 [−0.035, +0.000] |
| ceftriaxone | rf | 0.604 | −0.012 [−0.341, +0.553] | 否 | −0.169 [−0.548, +0.471] |
| ceftriaxone | xgb | 0.500 | +0.010 [−0.447, +0.494] | 否 | +0.000 [+0.000, +0.000] |
| ertapenem | xgb | 0.500 | +0.000 [+0.000, +0.000] | 否 | +0.000 [+0.000, +0.000] |
| meropenem | logreg | 0.324 | **+0.585 [+0.530, +0.641]** | 是 | +0.000 [+0.000, +0.000] |
| meropenem | xgb | 0.500 | +0.000 [+0.000, +0.000] | 否 | +0.000 [+0.000, +0.000] |

**TTA 在 14 个边缘格全部 Δ≈0 或为负；对 B 路已补活的 3 格零叠加增益。**
（zs=esmc-600m 口径补活 4/14，多出 cefotaxime×logreg +0.176——TTA 该格 Δ=−0.001，仍无叠加。）

## 5. full-MLM 佐证臂（design_note 遗留①：Δ≈0 → 排查 LoRA 容量）

`formal600m_full_s20`（全参 MLM，20 步 × batch 4，lr 1e-5，同一 12 条语料，同对照臂）：

- **MLM loss 无学习**：1.078 → 1.086（曲线在 0.87–1.23 间噪声波动，无下降趋势）——
  20 步 × 1e-5 全参对 loss 几乎无压力。
- 24 OK 格：4 显著正 / 3 显著负 / 9 精确零；mean −0.009、median 0.000。
  显著正集中在极端不平衡格（amp rf +0.488、amp xgb +0.306——252R/1S，单个 S 基因组的
  排序即决定 AUROC）；显著负 = meropenem rf −0.586、pip/tazo rf −0.712、pip/tazo xgb −0.219。
  类别均衡格最大正效应 = ceftazidime×rf +0.037 [+0.003, +0.077]。
- **诊断**：主臂 LoRA **确实学会了 MLM**（loss −49%）却零收益；佐证臂全参连 MLM 都没学会、
  产出的是嵌入空间漂移噪声（logreg 排序不变、树模型乱序）。**"v1 LoRA 只挂 out_proj、
  容量不足"不解释主臂的零效应**——把容量打开也不产生救援。TTA 假设的失败点更可能是
  （i）语料仅 12 条同源 CTX-M 序列、（ii）mean-pool 表示对少量 MLM 步不敏感，
  而非适配器容量。

## 6. 产物与校验

- `results/tta_family/formal600m_lora/`：`summary.csv`（180 行）、`paired_delta.csv`（60 行）、
  `provenance.json`、`adapt_meta.json`（loss 曲线/超参/LoRA target 清单）、`corpus.fa`、
  `corpus.json`、双臂嵌入缓存 `allele_embeddings_{control,adapted}.npz`（354×1152 float32）、
  运行日志副本；**每个文件均带 `.sha256` sidecar**（`shasum -a 256`，basename 格式）。
- `results/tta_family/formal600m_full_s20/`：同上，另含 OOM 证据日志
  `tta_family_formal600m_full_s20.oom_batch8.log`。
- win4070 原始日志：`~/amr-plm/logs/tta_family_formal600m_lora.log`、
  `…_formal600m_full_s20.log`（+ `.oom_batch8.log`）。
- provenance 内嵌的 summary/paired_delta sha256 与落盘文件**逐一复核一致**
  （lora：`5e7b8b4c…` / `eff1048d…`；full：见各自 provenance）。

## 7. 遗留 / 后续

1. **6B 正式跑未启动**（红线：m3 LoRA-6B 队列占用；`--allow-6b` 闸门未触发）。600M 是家族
   外推救援同一 backbone 的最直接检验，结论已明确阴性；6B 是否翻盘优先级可下调。
2. 零样本臂（适应后权重 × masked-marginal ΔLLR 重打 TEM/KPC）未实现——若做，复用 `zs_01`
   scorer；但基于本次零效应，预期收益低。
3. full 臂 batch 4（OOM 回落）与 20 步为 as-executed 偏离，已留证；如需严格 batch 8 全参，
   需 ≥12G 卡（贴顶任务，按调度红线应归 m3max）。
4. 单 mlm-seed：鉴于 8 格 Δ 精确为 0、B 路对照同样零叠加，补多 seed 重复无信息量，不做。
5. 本次按任务约定**未写** `experiments/LOG.md`——由主会话按 LOG 约定补记（headline：
   0/24 显著正、5/24 显著负、B 路 3 救援格零叠加、full 臂佐证排除容量解释）。
6. 冒烟产物 `smoke300m_*` 保留，引用必须标注 "smoke, not results"（维持 design_note §8.6）。
