# Stage-E 设计说明：family 折测试时自适应（TTA / 转导式 MLM 救援）

日期：2026-10-31（设计 + 实现 + m4 冒烟；正式 6B 运行**未启动**）
脚本：`experiments/tta_family_adapt.py`
测试：`tests/test_tta_family_adapt.py`（subprocess 冒烟 ×9，`.venv` 与 `.venv-ci`
双层全绿；`tests/test_ci_hygiene.py` 白名单**未动**——本脚本只经 subprocess CLI
测试，无 importlib 加载点）

---

## 1. 科学问题

family 折（frozen split `data/processed/splits/family.npz`，contract 带校验和）
的测试侧是**纯 CTX-M 基因组**（未见家族），训练侧是**纯 TEM/SHV**。测试序列
**无标签但有序列**。问题：用这些无标签测试侧序列对 backbone 做 k 步 MLM 继续
训练（继续 MLM / 轻量 LoRA-MLM，**绝不用标签**），能否把表示推向未见家族、
进一步提升家族外推分类？

这是**转导式（transductive）/ TTA 设定**：自适应合法地消费测试侧无标签序列。
 inducitive 设定下这属于越界；本实验两个臂（适应 vs 对照）在**同一转导协议**
下比较，报告时必须带 "transductive/unlabeled-test-adaptation" 注记，不得
表述为标准 inductive 泛化。

## 2. Family 折事实（本仓库 frozen 口径）

- 契约：`family_policy = "pure TEM/SHV vs pure CTX-M; exclude co-carriers"`，
  `labels_sha256 = 38a5a4f6…ffa2e`，`arrays_sha256 = dd5d981d…96d77`
 （`16_kmer_baseline.verified_split` fail-closed 校验，脚本逐次重验）。
- 规模：train 16543 行 / 3852 基因组（79 个唯一等位）；test 1701 行 / 421 基因组
 （13 个唯一等位，L=291）；excluded 45443 行（共携带者等）。
- **测试侧唯一序列只有 12 条**（13 等位中 2 条同序列）——自适应语料极小，
  步数语义是"小语料上有放回采样"，不是 epoch。
- train/test 等位交集 = 0（CTX-M vs TEM/SHV 结构性分离；`corpus.json` 逐次记录）。

## 3. 方法（4 阶段，`--phase data,adapt,embed,eval` 可分可合）

1. **data**：验证 frozen family split 契约；把**测试侧**蛋白等位序列（17b
   canonical 过滤）去重成无标签语料 `corpus.fa` + `corpus.json`（含全部输入
   sha256、语料序列 sha256、`sir_column_read: false`）。
2. **adapt**：对 `EsmcForMaskedLM` 做 k 步 MLM 继续训练，**只消费 corpus 序列**。
   `--adapt-mode full`（全参数）或 `lora`（对 trunk 内全部 nn.Linear——即每层
   `attn.out_proj`——挂极简 in-repo LoRA，无 peft 依赖）或 `none`（= 对照臂）。
3. **embed**：先用**未适应** backbone 对全部 354 条 `allele_seqs.fa` 等位做
   mean-pool 残基嵌入（embed_01 契约：剥 CLS/EOS/pad，float32 npz + fasta sha），
   再对**适应后** backbone 同样嵌入——两臂各一份缓存
 （`allele_embeddings_{control,adapted}.npz`）。
4. **eval**：等位→基因组 mean pooling（embed_02 契约），然后**原样复用** frozen
   family 折分类协议：presence 特征（DictVectorizer on gene_inventory，**适应不
   改变它**，逐 cell 只 fit 一次）+ 逐臂嵌入特征；logreg/rf/xgb × 3 seed
 （42/43/44）；test 基因组级 grouped paired bootstrap B=10,000。
   主读数 = 每 cell 的 **AUROC(adapted) − AUROC(control)** 及 95% CI；
   次读数 = 各臂 vs presence。默认跑全部 (species, drug) cell；`--win-cells`
   只跑 3 个预注册 family 赢格（pip/tazo×logreg、ertapenem×logreg、
   CAZ×xgb，定义模型同 `embed_02_family_lofo_eval`）。

**对照臂** = 同一条管线、同一批超参框架、适应步数为零的未适应 backbone 嵌入。
两臂共用同一 eval 代码与 bootstrap 种子，差异只允许来自适应本身。

## 4. 超参（全部为**设计值**，未对 family 测试标签做任何调参）

| 超参 | 正式值（6B / 600M） | 冒烟值（m4 300M） | 备注 |
|---|---|---|---|
| adapt steps | 100 | 2 / 1 | 优化器步数；语料仅 12 条，有放回采样 |
| batch size | 8 | 2 | 序列数/步 |
| MLM mask rate | 0.15 | 0.15 | 残基 Bernoulli；全批无命中时强制蒙 1 个 |
| mask 策略 | 100% 替换为 `<mask>` | 同 | 无 80/10/10 decoy（设计选择） |
| lr (full) | 1e-5 | 1e-5 | AdamW，常数 lr，无 scheduler |
| lr (LoRA) | 1e-4 | 1e-4 | 同上 |
| weight decay | 0.01 | 0.01 | |
| LoRA rank/alpha | 8 / 16 | 8 / 16 | dropout 0（peft 同款约定） |
| mlm seed | 42 | 42 | 掩码/采样确定性；300M 冒烟两次 step-1 loss 一致 |
| 微调 dtype | bf16（MPS/CUDA） | bf16 | CPU 回落 fp32 |

300M LoRA 实测可训练参数 = **460,800**（30 层 out_proj × 2 × r8 × 960）；
6B（d=3200, 36 层）同公式 ≈ **1.84M** 可训练参数。

## 5. 防泄漏论证（结构级，非声明级）

1. **语料构建函数看不见标签**：`build_adaptation_corpus(test_genomes,
   variants_rows, fasta, ...)` 的签名只接收基因组 id 集合、variants 表和 FASTA
   ——没有 labels frame，物理上无法读取 `sir`。`corpus.json` 记录
   `sir_column_read: false`。
2. **`sir` 只在 eval 阶段出现**：训练侧拟合 + 测试侧打分（与既有 family 协议
   完全一致的用法）；`provenance.json.anti_leakage.sir_read_scope` 逐次记录。
   测试标签只用于最终指标，从不回流适应/嵌入。
3. **适应只吃测试侧序列**：语料 = family test_idx 基因组携带的蛋白等位序列
 （去重）。train 侧等位（TEM/SHV）不进语料；两侧等位交集逐次统计（当前 = 0）。
4. **对照臂同协议**：未适应嵌入在同一进程、同一 eval 代码里产生；Δ 的 paired
   bootstrap 逐 test 基因组配对，组单位 = frozen contract 的 `group_key`
 （genome_id）。
5. **fail-closed 契约链**：labels sha / split npz arrays sha / FASTA sha /
   缓存 id 列表与 arm 标签逐一校验，失配即非零退出；esmc-6b 无 `--allow-6b`
   即拒绝启动（防误抢卡红线）。
6. **D179Y/Ω-loop 红线不受影响**：红线作用域 = 监督训练（proposal §2）。
   本实验适应阶段零标签、零监督损失；family 测试侧输入（完整等位序列）在
   对照臂本来就是模型输入，适应不引入任何新的有标签变异数据。
7. **报告义务**：正式结果必须注明 (a) 转导式设定；(b) 语料极小（12 序列）；
 (c) 单 mlm-seed（适应随机性未做多 seed 平均，分类侧仍 3-seed）；
 (d) v1 LoRA 只挂 nn.Linear（out_proj），fused `EsmcLayerNormLinear` /
   `EsmcLayerNormMLP` 投影未适配。

## 6. m4 冒烟（管线验证，**数字不算结果**）

环境：m4air `.venv`（torch 2.14.1 MPS）。`~/esm` 克隆（evolutionaryscale/esm
v3.4.2）；ESMC-300M 权重 1.3GB 经 `HF_ENDPOINT=https://hf-mirror.com` 预热进
HF 缓存（huggingface.co 直连在本机不可达）。**本地环境级变通（非仓库改动）**：
本机 `.venv` 的 biotite 0.39 与 NumPy 2.5.3 C-ABI 冲突（即 ProSST 已知问题），
`~/esm/esm/models/esmc/__init__.py` 里被弃用的 `compatibility` 导入链会拖进
biotite；已在该**本地克隆**里注释掉 compatibility 导入（HF 风格
`EsmcForMaskedLM/EsmcModel/EsmcTokenizer` 全部保留，m3/win4070 不受影响）。

- LoRA 冒烟（exit 0）：`--model esmc-300m --adapt-mode lora --adapt-steps 2
 --batch-size 2 --win-cells --models logreg,xgb --seeds 42 --n-boot 200
 --run-name smoke300m_lora`。MLM loss 1.0469 → 1.2656；全程 wall ≈ 131 s
 （模型加载 2.5 s + 嵌入 2×59 s + eval 秒级）。产物在
 `results/tta_family/smoke300m_lora/`。
- full 冒烟（exit 0）：同上 `--adapt-mode full --adapt-steps 1`，
 `--run-name smoke300m_full`。
- **管线正确性关键交叉验证**：冒烟 control 臂（未适应 300M 嵌入）在
 pip/tazo × logreg 赢格给出 AUROC 0.9592、presence 0.145 → Δ +0.814，与
 `embed_02_family_lofo_eval` 已验收的 family 赢格 Δ_full ≈ +0.814 **精确一致**
 （同协议、同冻结数据下，控制臂复现已验收数字 = 评测内核复用无误）。
- 冒烟中 2-step LoRA / 1-step full 的 Δ（如 CAZ×xgb 0.30→0.77）**只是管线
  可跑性的证据，不构成任何科学结论**；正式结论只看 6B 正式跑。

已知工程坑（已修，写进脚本注释）：torch 与 xgboost 在同一进程内会段错误
（libomp 冲突；本仓库此前从未同进程混用）。eval 阶段无 torch 依赖，主流程在
adapt+embed 之后**以子进程重入 eval**（`--phase eval` 复用同一 out-dir 缓存），
并回填 adapt/corpus 碎片进 provenance。

## 7. 正式运行（m3；等 LoRA-6B 队列 ALL DONE 后执行）

```bash
# 先确认 ft_queue_m3_lora6b 的 ALL DONE（marker + results/ft_lora6b 全格非空）
cd ~/amr-plm && \
nohup .venv/bin/python experiments/tta_family_adapt.py \
  --model esmc-6b --allow-6b --adapt-mode lora \
  --adapt-steps 100 --batch-size 8 --mlm-seed 42 \
  --run-name formal6b_lora --device mps \
  > logs/tta_family_formal6b.log 2>&1 &
```

- `--allow-6b` 是显式红线闸门（无它直接拒跑）；单实例跑，**不要与其它 MPS
  重任务并行**（AGENTS 调度红线）。
- 默认全部 (species, drug) cell × logreg/rf/xgb × seeds 42/43/44 ×
  B=10,000；如需先看赢格再扩，可加 `--win-cells --models logreg,xgb` 减时。
- 预计耗时（m3 64G MPS，依据 300M 冒烟外推 + 6B 参数量）：模型加载 ~1–3 min；
  自适应 100 步 × batch 8 ≈ 5–20 min；双臂嵌入 354 等位 ×2 ≈ 15–40 min；
  eval（39 cell 全套 bootstrap）≈ 10–25 min ——**合计约 0.5–1.5 h**。
  断点续跑安全：已有 corpus.fa / 双臂缓存会被跳过（`--force` 才重算）。
- 读数产物：`results/tta_family/formal6b_lora/{summary,paired_delta}.csv` +
 `provenance.json` + `adapt_meta.json`（loss 曲线、超参、target 列表）。
  汇报格式遵循统计规矩（Δ + paired grouped bootstrap 95% CI；阴性如实报告）。
  按任务约定本次**不写** `experiments/LOG.md`——正式跑完由主会话补记。

## 8. 遗留 / 后续

1. v1 LoRA 只适配 out_proj（fused LayerNormLinear/LayerNormMLP 未挂）；若正式跑
   效应为零，先排查"适配容量不足"再下科学结论（可加挂 fused 投影的 v2）。
2. 语料仅 12 条唯一序列；steps=100 ≈ 66 个 epoch 当量——正式跑可在
 `adapt_meta.loss_curve` 基础上讨论早停敏感性（**不得**用测试标签选步数）。
3. 单 mlm-seed；若正式 Δ 处于显著性边缘，补 3 个 mlm-seed 的适应重复。
4. 零样本臂（适应后 masked-marginal ΔLLR 重打 TEM/KPC 任务）未实现——本版
   聚焦家族外推分类；如需要可复用 `zs_01` 的 scorer 挂适应后权重。
5. m4 的 esm/biotite 环境变通（§6）未入库；m3/win4070 用各自原生环境，不受影响。
6. 冒烟产物（`results/tta_family/smoke300m_*`）保留作管线证据，引用时必须
   标注 "smoke, not results"。

## 9. 复现命令速查

```bash
# 数据相（无 torch，任何机器）
.venv/bin/python experiments/tta_family_adapt.py --phase data --run-name demo

# 冒烟（m4，需 ESMC-300M 缓存）
.venv/bin/python experiments/tta_family_adapt.py \
  --model esmc-300m --adapt-mode lora --adapt-steps 2 --batch-size 2 \
  --win-cells --models logreg,xgb --seeds 42 --n-boot 200 \
  --run-name smoke300m_lora --device mps

# 测试（subprocess 冒烟；两层门）
.venv-ci/bin/pytest -q tests/test_tta_family_adapt.py   # 无 torch 环境
.venv/bin/pytest -q tests/test_tta_family_adapt.py      # torch 环境
```
