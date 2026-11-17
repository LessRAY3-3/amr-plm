# 2026-10-26 历史补跑计划归档

2026-11-18说明：本页保留当时计划、精确命令、历史状态与已有附注供追溯。
其中“今夜直接派”“已收口”“独立验证”等措辞属于原执行时期，
不自动授权当前重跑，也不证明纠错后权重、同人群RQ5或新队列独立验证已经通过。
旧3-seed区间分类与原计划正式TOST的差异继续保留，不因后补分析恢复预注册身份。
现行五RQ、24项U/L、两机接续状态及停止条件以
[当前执行方案](next_execution_plan_2026-11-15.md)为入口。

原文与既有附注完整保留，没有删除未完成项或重写历史数字：

<details>
<summary>历史runbook全文（不是当前执行指令）</summary>

# AMR-pLM 今晚补跑/补证 Runbook（2026-10-26 夜）

> **2026-11-09 单组CI勘误（优先于下文历史计数）**：grouped-time六个单组测试行的CI不可估计；logreg/rf/xgb正/负/不确定/不可估计为1/3/7/2、1/2/8/2、1/0/10/2。其余33格有8格区间判定变化，旧“11格翻转”不再作为现行统计。点估计未改，日期纠错另行报告。[勘误与工件](single_group_ci_erratum_2026-11-09.md)。


> 来源：补跑规划 agent（agent-195）只读规划稿（同日夜），本文整理为可执行版；
> 保留其精确命令、输入、hash、机器串行顺序、验收与耗时估计。
> **派发分级三档**：今夜直接派 ／ 需前置（先写小代码或先确认口径）／
> 不应盲派（依赖外部条件或权威来源，缺一即停）。
>
> **状态更新（2026-10-27 family 收菜）**：P0b（RQ5 三 seed）**已完成**，见 §3——
> 18.16%±2.42pp 为 3-seed 主口径，**不是待重训项**；P0a（8-seed sidecar）
> **已收口**（按"有就用"取回 sidecar、未重跑；rebuild exit 0，10/10/9，见 §2）；
> P1（G4 family）**已完成并独立验证**——五档 delta + 原始 metrics +
> provenance 全 PASS；39 格×3 模型分母齐；TOST ±0.01、B=10,000：equiv 0 /
> inferior 8 / **superior 2** / uncertain 6 / not_eval 23；两格 superior 均
> E. coli ceftazidime logreg（tier4 Δ=+0.183739 [0.112557,0.256915]、ft03
> Δ=+0.162610 [0.084945,0.239771]，n_test=275、CI 全正）——**真实 family
> 外推正向证据，非异常**，不得淡化、不得外推成 family 全面翻盘。**time 折
> 已启动运行中（2026-10-27 20:32–20:33 CST；两机同步 `a285af5`、dry-run
> rc0，PID 时点记录）**；m3 于 **23:28 CST 切双工**（新 worker 63007 +
> watcher 63529，在飞 s42 未中断、SKIP_JOBS 防重，load ~0.45→~1.26，
> **提速倍数未测、不得宣称 1.4x**；win4070 队列不变），尚无
> time 实验结果；**time 配套净化敏感性 `dedup95_purged_time` 已完成
> （2026-10-28，9 格可评估；不改原 time 折/当前队列/原门判，§8.1b）**；
> **95% 切分策略已收口（§8.1）**：`dedup95_balanced` 为正式 random
> 敏感性，purged 仅压力测试，time balanced 不采用；**全基因组去重最终
> 口径已收口（§8.1c）**：Mash 2.3 ANI99 得 219 簇，`genome_ani99_grouped`
> **零损失** grouped bootstrap（train/test/excluded 51017/12670/0 不变）；
> 95%/99% purge 仅过度损失诊断（train 747/915）；22 格 66 行配对 logreg
> 2/6/14、rf 0/1/21、xgb 4/1/17——原 0/17 非完全稳健但 ANI99 grouped
> 也不支持"pLM 全面胜出"；
> random 原 0/39 strict flip 保留。整体 =
> **random 全阴、family 两格正向、time 折已收齐（2026-10-31：39 格 TOST 6/1/0/21/11）**——**已验收（2026-10-31）：四切分 as-executed 收口（random 0/39、
> genome_clonal 救援 0/19、family 0/8/2/6/23、time 6/1/0/21/11；预注册
> 10-seed+TOST±0.02 vs as-executed 3-seed+TOST±0.01 照旧标注）**，
> **禁止把"所有切分都基线更强"写成结论**（§5/§10）。SAE pooled-BH **已完成
> 并取回 m4**：q_pooled 校验通过，全局显著 latent 唯一计数 dict4096=993 /
> dict32768=3099 / dict1024_l1x5=230 / dict1024_l1x15=218；**四档原 gate
> 全未过的科学结论不变**，显著关联数量≠gate 通过、≠临床解释（§6）。
> **G4 的 10-seed ±0.02 预注册口径不在本轮扩大范围**，本 runbook 只跑
> family/time（四切分缺口）。

## 0. 已核实的关键事实（决定方案形态）

| # | 事实 | 证据 |
|---|---|---|
| 1 | P0a 缺的只是 **8-seed provenance sidecar**（`paired_delta_vs_presence_family_seed8.json`）；两个 metrics CSV 和 3-seed sidecar 都在 | `results/embed_baseline/` 目录清单；`experiments/rebuild_seed_stability.py:224-251` 恢复命令 |
| 2 | P0b 的 s42 bug **只在 joint 表的行选择层**：s42 joint 表 3844 行（每个基因组在 Ec/Kp 两个头下各出一行，1922+1922），s43/s44 是正确的 1922 行（989+933）；`preds_random.csv` 三个 seed 均 8647 行无异常。s42 的 joint_summary 因此把 fleet 合计（1922/498）误标为两行 | `results/ft03/s42/joint_cazavi_meropenem_random.csv` 计数；`results/ft03/s42/joint_summary_random.csv`；现行 ft_03 已有物种过滤 `scripts/ft_03_multitask_ordinal.py:1071` |
| 3 | **P0b 无需重训 s42**：把 s42 joint 表按 `row.species == 基因组真实物种`（来自 `data/processed/audit_v3/labels_genome_drug.csv`）过滤后，用 ft_03 现行汇总公式重算即得新口径；过滤后应复现 989/933 与 n_carriers 334 | 上述 + `scripts/rv02_rq5_final.py`（硬编码 s43/s44、断言 334） |
| 4 | FT 排除表**已是默认开启**（`--exclude-alleles` 默认 `data/processed/study_b_d179y_exclusion.csv`，仅 `--no-exclusion` 关闭） | `ft_03_multitask_ordinal.py:155-176`、`ft_01:771`、`ft_02:732` |
| 5 | **checkpoint 路径不含 fold**：`models/ft03/seed{seed}/checkpoint.pt`、`models/ft0X/<slug>` → family/time 补跑**必须显式 `--ckpt-dir`**，否则覆盖 random 折 checkpoint | 各脚本 `save_checkpoint` |
| 6 | `24_ft_paired_delta.py` 的 FAMILIES glob **硬编码 `preds_random.csv`**；`28_g4_tost.py` 写死 `g4_tost_summary.csv` 且 QC 只数 OK 行 → family/time 需小改或新变体（已由 24 扩展 + `experiments/g4_tost_fold.py` 承接，见 §5.0） | 脚本本体 |
| 7 | SAE 的 pooled family×latent BH **代码已修**（`25_sae.py:363-380, 984-1027`），只欠**在产物上重跑 analyze 再生计数**；产物 `results/sae/` 与 `esmc600m_allele_L18.npz` 只在 win4070 | Glob + 脚本 |
| 8 | 29 的 `summary_full.csv` group 列**来源不可考且自相矛盾**：`A0A192B1T2_9HIV1_Haddox_2018`、`A0A2Z5U3Z0_9INFA_Doud_2016` 被标 `enzyme_microbe`，而 `zs_05_full_pgym.py:87-111` VIRAL_ORG 明确含 9HIV1/9INFA；zs_05 现行 `_group_of` 词表（`enzyme_amr/human_other`）又与产物词表（`enzyme_microbe/human_viral`）不同 | summary_full.csv、group_headline.csv、zs_05:352-358 |
| 9 | G3b 金标可再生：`data/raw/kpc2/41559_2025_2804_MOESM4_ESM.xlsx` 在；raw 37 行 gold = `data/raw/kpc2/kpc2_directed_evolution.csv`（+ `kpc2_site_annotations.csv` + `kpc2_wt.fasta`，**仅存 win4070**，m4air 不能重算 hash，manifest 旧行保留为权威）；processed 轨迹表已改名 `data/processed/kpc2_directed_evolution_trajectory.csv`（76 行，mutation=论文 Ambler、position_precursor=sequential） | `data/raw/kpc2/`、`data/raw/sha256sums.txt` 注记行、processed 表头 |
| 10 | 唯一硬实测耗时：ft03 每 seed **3.0–3.3 h**（win4070，`results/ft03/wrapup_job_walls.csv`）；tier4 m3max 双工吞吐 3.0 epoch/h（LOG 2026-10-20）。其余为区间估计 | 附依据于 §5.3 |

**留给用户确认的三个口径问题**（不阻塞 P0a/P1 派发，阻塞 P0c 判定与 29）：

1. **WT-LR 操作性定义**：全仓库只有"同源（家族内 WT-LR）"字样（`docs/proposal.md`
   阶段 5 判据行），无任何实现或特征清单。§4 给出最小可辩护设计，需用户一行确认
   （尤其"同源"特征口径）。**2026-10-31 状态：已按 §4 建议口径补跑（未逐行
   确认，歧义声明入脚本 docstring + provenance），结果阴性（ΔCI_lo 全 ≤0）**。
2. **29 的权威 assay→group 来源**（见 §7，绝不猜分组）。
3. 机器现状：win4070 上是否仍存 `results/embed_baseline/paired_delta_vs_presence_family_seed8.json`；`models/ft03/seed42/checkpoint.pt` 是否已被 clonal 救援覆盖（只影响 P0b 兜底路径，P0b 已按复算完成、不再依赖）。

---

## 1. 今晚总排序与三机串行队列

```
m4air（编排+小脚本+24/28 重算+文档）
  ├─ T0  派 P0a（决策树见 §2）────────────── 立即
  ├─ T0  rv02b_rq5_3seed.py（§3）────────── 已完成
  ├─ T0  写 g3b_wtlr_delta_ci.py（§4）───── 已完成（2026-10-31 按 §4 建议口径补跑，阴性：g3b_full_prereg_pass=False）
  ├─ T0  24 FAMILIES 扩展 + g4_tost_fold ── 已完成（§5.0 前置）
  └─ T1  P1 family 队列已派（§5）后值守 merge/24/28
win4070（GPU 单卡串行；CPU 重活只在空闲时）
  ├─ T0  P0a option2（如需，CPU ~24min，先于 GPU 队列）
  ├─ T1  ft03 family×3seed（已启动）→ ft03 time×3seed      （~18–20h）
  ├─ T2  ft01 family×15 → ft01 time×15            （~60–90h）
  ├─ T3  ft02 family×15 → ft02 time×15            （~45–75h）
  └─ 空隙 CPU: SAE pooled-BH（§6；已完成并取回 m4）
m3max（MPS/CPU）
  ├─ T0  P0c WT-LR 计算（CPU 分钟级）────── 已完成（2026-10-31，阴性）
  ├─ T1  tier1 family×15（已启动）→ tier1 time×15          （~15–45h）
  ├─ T2  tier4 family×15 → tier4 time×15（双工）   （~30–90h）
  └─ SAE pooled-BH（§6；已完成——dict4096 建缓存 + 3 档接续收口）
```

**红线（贯穿）**：① 绝不写 `results/ft01|ft02|ft03|ft_tier1|ft_tier4/`（random 产物）
与 `data/processed/splits/`、`data/processed/audit_v3/`；② 所有新产物走**新目录/
新文件名**；③ P1 首任务先 `--dry-run` 冒烟再放全队列；④ 每条队列 fail-stop、
done-marker 只在产物非空时落（照抄 `experiments/ft_queue.sh` 的锁/marker/merge
契约——该脚本已加固，可直接当模板）。

**派发前置（2026-10-26 立规两条硬门；2026-10-27 已满足并派发 family/SAE）**：

1. **代码同步：已完成**——经用户确认后 commit **`4a7a9f9`** 已推送
   （GitHub CI run **40353116635** 绿），win4070/m3 均 fast-forward 至该
   提交；fold 队列、24/g4_tost_fold、`25_sae.py` pooled-BH 修复随该提交
   同步。family 队列 `--dry-run` 通过（rc0、stderr 空）后才 nohup。
2. **连通性预检：已解决（2026-10-26 复检）**——正确连接为 **`ssh win4070`**
   与 **`ssh m3`**，两机均已连通（机器角色名 **m3max** 可继续用作分工称呼，
   **SSH 命令一律用 `m3`**）。早前"win4070 SSH 超时 / m3max 主机名无法解析"
   为历史预检记录，已失效。**P0a sidecar 与 SAE 输入已确认可用**（P0a 已按
   "有就用"收口，见 §2；SAE/G4 输入在 win4070 与 m3 均齐全，见 §5/§6）。

**派发记录（2026-10-26 深夜；PID 为本次启动时点记录、非长期保证）**：
win4070 `bash experiments/ft_queue_family.sh` 于 **23:54 CST** 启动
（queue PID 5070，当时 ft03_s42 PID 5098，输出 `results/ft03_family` 等
独立树）；m3 `ft_queue_m3_family.sh` 于 **23:55 CST** 启动（queue PID
27671，当时 tier1 Kp meropenem s42）。两队列 inputs OK。**2026-10-27
family 收菜**：五档 delta + 原始 metrics + provenance 全 PASS，39 格分母齐、
TOST 已出（§5）。**time 折启动（2026-10-27 20:32–20:33 CST）**：两机同步
`a285af5`、dry-run rc0；win4070 queue PID 17598（ft03_time s42 PID 17626）
+ watcher PID 17799（PPID 1）、m3 queue PID 56489（tier1 Kp meropenem s42）
+ watcher PID 56562（PPID 1），结束后自动 merge 并用 24 计算各档 time
delta——**运行中、无 time 结果**；random 0/39 保留。
**m3 双工切换（2026-10-27 23:28 CST，`aa8920a`/`331bdfc`/`75e0be3`）**：
win4070 GPU=100%（4.45/8.19 GiB）不叠加、m3 串行负载 ~0.45 有空间——只
kill 旧 parent 56489/旧 watcher 56562，在跑 s42（PID 56518，epoch 26/30）
**未中断**；新 worker 63007 + SKIP_JOBS 精确排除该 s42，双路起 s43/s44
（无重复训练），load ~0.45→~1.26；**提速倍数未测、不得宣称 1.4x**；新
watcher 63529（PPID 1）等 s42 自然完成后核对 metrics→补 marker→必要时
merge→自动 24 算 tier1/tier4_time。win 队列不变。

---

## 2. P0a — 8-seed sidecar 补回：**已完成**（按"有就用"取回 sidecar，未重跑）

**收口（2026-10-26，m4air + win4070）**：win4070 上 sidecar
`paired_delta_vs_presence_family_seed8.json` 存在，按 **"有就用"** 直接取回
（**未重跑 21 号**）。远端/本机 seed8 CSV sha256 **完全一致**：
`84db46e6cd041f83ec77bda425c92db54af1d8de027529a6d359448a99f65f8a`；
输入 hash 全匹配——features `83d7d9c2…77735`、labels `38a5a4f6…ffa2e`、
inventory `0b8a4f4b…dec3b`。sidecar 字段校验：seeds = 42–49、n_boot = 10,000。
**验收**：`.venv/bin/python experiments/rebuild_seed_stability.py --out
results/embed_baseline/seed_stability_rebuild.csv` **exit 0**；输出
`results/embed_baseline/seed_stability_rebuild.csv` + 同名 `.json`，
**24 cells**、**flips_run3=10 / flips_run8=10 / stable=9**，
lost = **Ec ertapenem-rf**、gained = **Ec ceftazidime-rf**（与
`results/embed_baseline/family_seed_stability.md` 一致）。B=10,000。
**P0a 关闭**——"缺 sidecar / exit 2"是**修复前历史状态**，不再是当前状态。

（以下输入检查与路径 1/2 决策树保留为**历史/兜底参考**：未来 sidecar 若再缺失，
仍按"有就用、没有就跑 21 号重生成"执行；本节命令未改。）

### 输入存在性检查（win4070）
```bash
ssh win4070 'cd ~/amr-plm && ls -l \
  results/embed_baseline/paired_delta_vs_presence_family_seed8.csv \
  results/embed_baseline/paired_delta_vs_presence_family_seed8.json \
  results/embed_baseline/paired_delta_vs_presence_family.csv \
  results/embed_baseline/paired_delta_vs_presence_family.json \
  results/embeddings/genome_features_esmc600m.npz \
  data/processed/audit_v3/labels_genome_drug.csv \
  data/processed/audit_v3/gene_inventory.csv \
  data/processed/splits/family.npz'
ssh win4070 'cd ~/amr-plm && sha256sum results/embeddings/genome_features_esmc600m.npz \
  data/processed/audit_v3/labels_genome_drug.csv data/processed/audit_v3/gene_inventory.csv'
# m4air 侧对齐：
shasum -a 256 results/embed_baseline/paired_delta_vs_presence_family_seed8.csv
```
期望 hash 前缀（`rebuild_seed_stability.py:243-246`）：features `83d7d9c2…77735`、
labels `38a5a4f6…ffa2e`、inventory `0b8a4f4b…dec3b`。两侧 seed8 CSV 的 sha256
必须一致。

### 路径 1（首选）：找回 sidecar（分钟级）
若 win4070 仍有 `paired_delta_vs_presence_family_seed8.json`：
```bash
scp win4070:~/amr-plm/results/embed_baseline/paired_delta_vs_presence_family_seed8.json \
    results/embed_baseline/
# 验 sidecar 字段：seeds=="42,43,44,45,46,47,48,49"、n_boot==10000、
# labels_sha256 与 3-seed sidecar 相同、features_sha256==83d7d9c2…
.venv/bin/python experiments/rebuild_seed_stability.py
```

### 路径 2：8-seed 全量重跑（win4070 CPU，~24 min）
**写新路径，不覆盖既有 CSV**：
```bash
ssh win4070 'cd ~/amr-plm && ~/miniforge3/envs/amr/bin/python scripts/21_g2_paired_delta.py \
  --splits family --models logreg,rf,xgb \
  --seeds 42,43,44,45,46,47,48,49 \
  --out results/embed_baseline/rerun_seed8/paired_delta_vs_presence_family_seed8.csv \
  > logs/g2_seed8_rerun.log 2>&1'
```
21 号会自动写同名 `.json` sidecar（字段与 rebuild 校验兼容：`seeds` 为逗号串、
`labels_sha256/n_boot/features_sha256` 齐全）。
- **若重跑 CSV sha256 == m4air 权威 CSV**：把 `.json` 拷到
  `results/embed_baseline/paired_delta_vs_presence_family_seed8.json`（新增文件，非覆盖）。
- **若 hash 不同（跨机浮点噪声）**：不覆盖、不冒充——用 rebuild 的路径参数指向
  重跑件验证：`.venv/bin/python experiments/rebuild_seed_stability.py
  --metrics-8 results/embed_baseline/rerun_seed8/...csv --provenance-8 ...json`，
  并在 LOG 记录双版本 hash。

### fail-closed 验收（P0a）
- `.venv/bin/python experiments/rebuild_seed_stability.py` **exit 0**（claim-check
  默认开启即强制核对 `flips_run3=10 flips_run8=10 stable=9`，lost=ertapenem-rf /
  gained=ceftazidime-rf 与 `results/embed_baseline/family_seed_stability.md` 一致）；
  输出落 `tmp/rebuild_seed_stability/seed_stability_rebuild.{csv,json}`。
- 任何缺件/seed 集合不符/labels_sha 不一致 → exit 2，**无产物写出**。
- 日志：`logs/g2_seed8_rerun.log`（路径 2）；重建产物自带 provenance（输入四件 sha256）。

---

## 3. P0b — RQ5 三 seed：**已完成（复算 s42 joint 口径，未重训）**

**结论（现行主口径）**：**Kp 18.16%±2.42pp**（s42-filtered/s43/s44 三 seed，
ddof=1，n_carrier=334/折）；实测对照 Kp 0/46、Ec 0/19。
逐 seed Kp 比例：s42-filtered **62/334 = 0.1856**、s43 **68/334 = 0.2036**、
s44 **52/334 = 0.1557**。

**实现与口径（`scripts/rv02b_rq5_3seed.py`）**：按 genome 实际物种
（`data/processed/audit_v3/labels_genome_drug.csv`）过滤 joint 表双头行——
s42 **3844→1922**（丢 1922 行错头行），s43/s44 不丢行；过滤后逐 seed
Ec 989 / Kp 933、Kp n_carriers 334；s43/s44 与旧 `joint_summary_random.csv`
**回归逐位一致**（证明口径无漂移）。s42 为**口径复算**（非重训）；旧
`results/ft03/rq5_final.txt`（双 seed 17.96%±3.4pp）**原样保留为历史**。

**产物（全在 `results/ft03/rq5_3seed/`）**：`joint_summary_s42_filtered.csv`、
`rq5_3seed_summary.csv`、`rq5_final_3seed.txt`、`provenance_rq5_3seed.json`
（三输入 sha256 + 过滤行数 + 公式/threshold/seed 断言）。

**验收**：exit 0；断言 Ec=989/Kp=933、n_carriers=334、obs（Ec 0/19、Kp 0/46）、
s43/s44 回归一致；任何断言失败 exit 非 0、无输出文件（原子写）。

**兜底（未启用）**：若过滤后计数无法复现 989/933/334 才升级重训 s42
（win4070 ~3.3 h，`--seeds 42`，命令同 §5.1 ft03）；本次复算成功，**无需重训**。

---

## 4. P0c — G3b WT-LR 同源基线 + paired/grouped bootstrap ΔCI（CPU，分钟级）
> **状态（2026-10-31）：已按本节建议口径补跑（WT-LR 口径未逐行确认，歧义声明
> 入脚本 docstring + provenance）——阴性**：WT-LR OOF AUROC 0.7372，6B（0.7578）
> vs WT-LR Δ=+0.0206 [−0.1404, 0.1672]，对 one-hot 两口径 ΔCI_lo 亦 ≤0，
> `g3b_full_prereg_pass=False`——**G3b 仍不得称完整预注册 PASS**（基线齐、
> 判定不通过）。见 LOG 2026-10-31 P0c 条。下文为原设计（时点记录）。

需前置：**代码今夜派、判定前需用户确认 WT-LR 口径一行**（"同源（家族内 WT-LR）"全仓库
无操作性定义；**绝不把 one-hot 位点指示当 WT-LR**——one-hot 两行与 WT-LR 行在
输出中必须是三个独立 baseline 名）。

### 设计（最小新脚本 `scripts/zs_02b_wtlr_delta_ci.py`）
- **宇宙/金标**：`results/g3b_kpc2/*__kpc2_full_scan.csv` 的 5,567 单突变；
  label = 定向进化有益集（raw gold `data/raw/kpc2/kpc2_directed_evolution.csv`，
  由 `scripts/10_kpc2_directed_evolution.py` 从
  `data/raw/kpc2/41559_2025_2804_MOESM4_ESM.xlsx` 再生；或以三份
  `*__kpc2_eval_detail.csv` 的 `label` 列三方互验一致后取用——不一致即 abort）。
- **WT-LR（建议口径，待确认）**：sklearn LogisticRegression（class_weight=balanced）
  在 **WT 相对特征**上监督学习——BLOSUM62(wt→mut)、Grantham、Δcharge/
  Δhydropathy/Δvolume + **家族内同源特征**（KPC 家族比对逐位 WT 频率/熵，家族
  序列 = `data/processed/allele_seqs.fa` KPC 等位 + `data/processed/bldb_mutations.csv`
  KPC 行；输入 sha256 入 provenance）。预测用 **OOF**（GroupKFold 按
  `sequential_pos` 分组，禁位置记忆泄漏；seed 42/43/44 三次取均值）。
- **统计单元 = sequential_pos（位点分组）**：paired grouped bootstrap
  **B=10,000**，按位点有放回抽样（同一位点的全部替换同进同出），打分器与基线用
  **同一组重采样**；单类重采样跳过并计数（沿用 `rv01_prosst_g3b_ci.py` 口径）。
  **2026-11-02 注**：`rv01_prosst_g3b_ci.py` 现接受 `--scan/--detail/--out`
  并带「存在即拒绝覆盖」守卫；ProSST 行须用 tied 输入
  `prosst-2048__kpc2_full_scan_tied.csv`（勘误 `prosst_untied_head_2026-11-02`：
  旧 untied 扫描 0.461 [0.369, 0.551] → tied 0.709 [0.646, 0.770]；本节 PASS
  判据本身**不变**，6B 对三基线 ΔCI_lo 仍全部 ≤0）。另 §9 所记
  `kpc2_wt.fasta` 仅存 win4070 的问题仍未解，建议同步到 m4/m3
  （本次重算靠三源交叉验证重建，见 erratum §5）。
- **PASS 判据**：面板最优打分器（6B，AUROC 0.758）对**每一个**基线
  （`onehot_omega_loop`、`onehot_known_decision`、`wt_lr_family_homology`）的
  ΔAUROC 95% CI **下界 > 0** 才算 G3b 完整预注册 PASS；4 个打分器全部同表输出
  （敏感性）。
- **输出**：`results/g3b_kpc2/g3b_wtlr_delta_ci_B10000.csv` + `.sha256` +
  provenance json；**不覆盖** `g3b_auroc_summary*.csv`。

### 命令、验收、耗时
```bash
python scripts/10_kpc2_directed_evolution.py          # 仅当 gold CSV 缺失时（输入 xlsx 已在）
python scripts/zs_02b_wtlr_delta_ci.py --n-boot 10000  # m3max 或 m4air
```
- **fail-closed 验收**：三份 detail label 一致、join 1:1、n=5567、
  n_beneficial==gold 计数、OOF 每折两类齐、B=10000 与 seed 入档；exit 0 才引用。
- 耗时：bootstrap（~293 组×10k）分钟级；家族比对构建分钟级。

---

## 5. P1 — G4 family/time 补全（**family 已完成并独立验证；time 已于 2026-10-31 收齐**）
派发口径（2026-10-27 更新）：**family 折已完成并通过独立验证**
——五档 delta + 原始 metrics + provenance **全 PASS**；**39 格×3 模型分母齐**；
`g4_tost_summary_family.csv`（sha256 `0e5ac738…ca46de`）TOST ±0.01、
B=10,000、95%CI（保守口径）：**16 evaluable / 23 not_evaluable**——
equiv **0** / inferior **8** / superior **2** / uncertain **6** /
not_eval **23**。两格 superior 均 **E. coli ceftazidime、logreg、
n_test=275、3-seed、CI 全正**——tier4 fullFT-600M Δ=**+0.183739**
[0.112557, 0.256915]、ft03 multitask Δ=**+0.162610** [0.084945, 0.239771]
——**真实 family 外推正向证据，非异常**，不得淡化、不得写成 bug，也
**不得外推成 family 全面翻盘**。**time 折已启动运行中**（2026-10-27
20:32–20:33 CST；两机同步 `a285af5`、dry-run rc0，PID 时点记录、非长期
保证）——**m3 于 23:28 CST 切双工**（`ft_worker_m3_time.sh` +
SKIP_JOBS 在飞交接，`aa8920a`/`331bdfc`/`75e0be3`；只 kill 旧 parent
56489/旧 watcher 56562，在跑 s42 PID 56518 epoch 26/30 未中断；新 worker
63007 双路起 s43/s44 无重复训练，load ~0.45→~1.26；新 watcher 63529
PPID 1 自动续算 tier1/tier4_time delta；**提速倍数未测、不得宣称 1.4x**；
win4070 队列 17598/17626/17799 不变）。**五档 delta 已齐、`g4_tost_summary_time.csv` 已产出
（sha256 c1af2e24…）**：39 格 TOST 6/1/0/21/11（0 superior/6 equiv/1 inferior），**已验收（2026-10-31，四切分 as-executed 收口）**。**time 净化敏感性已完成（2026-10-28，`dedup95_purged_time`，
§8.1b）**：配套净化切分+原/净化配对已跑（9 格可评估），**不改原 time 折/
当前队列/原门判**；原 time 绝对指标谨慎解释；**time balanced 不采用**
（结构失衡，仅诊断）；family 两格 superior 不受影响。
random 原 **0/39 strict flip 保留**；整体口径 =
**random 全阴、family 两格正向、time 折已收齐（2026-10-31：39 格 TOST 6/1/0/21/11）**——**已验收（2026-10-31）：四切分 as-executed 收口（random 0/39、
genome_clonal 救援 0/19、family 0/8/2/6/23、time 6/1/0/21/11）**，
**禁止把"所有切分都基线更强"写成结论**。**time 结果目录/ckpt 独立，
不覆盖 random/family**。**绝不覆盖 random 结果与 frozen splits**。
10-seed ±0.02 预注册口径不在本轮扩大（先 family/time）。

### 5.0 前置（**本地准备已完成并随 `4a7a9f9` 入库**，2026-10-26；39 格验收保留）

已完成（原为本地未提交工作树，现随 commit **`4a7a9f9`** 推送入库；详见 LOG
2026-10-26 工程准备条目）：

1. `scripts/24_ft_paired_delta.py` FAMILIES 增 10 个 fold keys（pattern 用 fold
   文件名、splits 钉死防错配）：
   `ft01_family|ft01_time|ft02_family|ft02_time|ft_tier1_family|ft_tier1_time|ft_tier4_family|ft_tier4_time`
   （`results/<tier>_<fold>/*/s*/preds_<fold>.csv`，pinned `("family",)`/`("time",)`）、
   `ft03_family|ft03_time`（`results/ft03_<fold>/s*/preds_<fold>.csv`）。
   24 旧 ft01/ft03 random 重算与既有权威 CSV **关键数值逐位一致**（回归护栏）。
2. 新 `experiments/g4_tost_fold.py --fold family|time`：读 5 个
   `paired_delta_<key>_vs_presence.csv`；**QC = 39 cell × 3 models 全部在场**，
   非 OK 格**不丢分母**（带 status 入表）且**不评 TOST**；输出
   `results/ft_paired_delta/g4_tost_summary_<fold>.csv` + sha256——**不触碰**
   `g4_tost_summary.csv`（random 权威）。
3. 新队列：`experiments/ft_queue_fold_lib.sh` 公共库 +
   `ft_queue_family.sh` / `ft_queue_time.sh`（win4070）+
   `ft_queue_m3_family.sh` / `ft_queue_m3_time.sh`（m3max）；锁/done-marker/
   产物校验/fail-stop/fail-closed merge 语义沿用加固版 `ft_queue.sh` 模板，
   按 fold 改 `--outer-fold`、out 树、`--ckpt-dir`、MARKDIR
   （`logs/ft_queue_<fold>_done`）、merge glob（`metrics_<fold>.csv`/
   `preds_<fold>.csv`）。
4. **四套队列真实 dry-run 均 rc0、stderr 为空、零副作用**；fold 队列专项测试
   **45 项**；完整门：ruff 通过、`.venv-ci` **433 passed / 7 skipped /
   1 deselected**、`.venv` **438 passed / 2 skipped / 1 deselected**。

**远端启动顺序（必须按序，缺一不可）——2026-10-27 状态：①②③④均已完成
（family）；time 折待 family ALL DONE + §5.4 验收后再走同序**（历史时点
派发记录；time 实际已于 2026-10-31 走完同序并收齐）：

1. **代码同步：已完成**——commit **`4a7a9f9`** 已推送（GitHub CI run
   **40353116635** 绿），win4070/m3（SSH 名）fast-forward 至该提交；fold
   队列、24/g4_tost_fold、`25_sae.py` 等随该提交同步。
2. **输入/解释器预检：已过**——G4 所需 family/time splits、exclusion、
   labels/inventory 等在 win4070 与 m3 均齐全（2026-10-26 复检）；启动前
   队列 inputs OK。
3. **dry-run：已过**——family 队列启动前真实 `--dry-run`（rc0、stderr 空）。
4. **nohup 启动：family 已执行**——见下方派发记录；time 折**未启动**
   （family 折 ALL DONE 后再启）。

**远端启动命令（同步 + 预检 + dry-run 全过后才执行；family 两条已于
2026-10-26 深夜执行，time 两条待 family 收口后再用）**：

```bash
# win4070：family 先行【已执行 23:54 CST】；ALL DONE 后换 ft_queue_time.sh 再启 time 折
ssh win4070 'cd ~/amr-plm && nohup bash experiments/ft_queue_family.sh \
  > logs/ft_queue_family_launch.log 2>&1 &'
# m3（角色名 m3max）：ft_queue_m3_family.sh / ft_queue_m3_time.sh 同理；
# MPS 同时只跑一个 fold 队列（family 与 time 不并行）
ssh m3 'cd ~/amr-plm && nohup bash experiments/ft_queue_m3_family.sh \
  > logs/ft_queue_m3_family_launch.log 2>&1 &'  # 【已执行 23:55 CST】
```

**派发记录（2026-10-26 深夜；PID 为本次启动时点记录、非长期保证）**：
win4070 queue PID 5070（当时 ft03_s42 PID 5098，输出 `results/ft03_family`
等独立树）；m3 queue PID 27671（当时 tier1 Kp meropenem s42）。两队列
inputs OK。**2026-10-27 family 收菜补充**：五档 delta + 原始 metrics +
provenance 全 PASS、39 格×3 模型分母齐、TOST 已出（§5）。
**time 折启动（2026-10-27 20:32–20:33 CST）**：两机同步 `a285af5`、
time dry-run rc0、stderr 空——win4070 queue PID **17598**（首 job
`ft03_time` s42 PID **17626**）+ watcher PID **17799**（PPID 1，结束后
自动重跑 merge 并用 24 计算 ft01_time/ft02_time/ft03_time，日志
`logs/ft_queue_time_{resume,watch}.log`、`logs/ft0{1,2,3}_time_delta.log`）；
m3 queue PID **56489**（首 job tier1 Kp meropenem s42）+ watcher PID
**56562**（PPID 1，结束后自动 merge 并计算 ft_tier1_time/ft_tier4_time，
对应 resume/watch/delta logs）。输入 family/time/exclusion 齐全，无其他
训练并发，SAE 已完成。
**m3 双工切换（2026-10-27 23:28 CST）**：实测 win4070 GPU=100%
（4.45/8.19 GiB）不叠加、m3 串行负载 ~0.45 有调度空间；新增
`experiments/ft_worker_m3_time.sh`（`aa8920a`）+ SKIP_JOBS 在飞交接
（`331bdfc`）+ 异步 rc 原子 rename / fork 前 skip 竞态修复（`75e0be3`），
双层门 483/488 passed、CI run 40530654007 绿、专项 27 tests、flake 加压
12/12。切换时**只 kill 旧 parent 56489 与旧 watcher 56562**，在跑 s42
（PID 56518，epoch 26/30）**未中断**；新 worker PID **63007**，SKIP_JOBS
精确排除该 s42、立即双路起 s43/s44（**无重复训练**），load ~0.45→~1.26
——**尚无 wall-time 对比，不得宣称已实现 1.4x**（1.4x 仅为历史 tier4 双工
证据）。新 watcher PID **63529**（PPID 1）：等 s42 自然完成 → 核对 metrics
非空 → 补 done marker → 必要时重跑 merge → 自动 24 计算 ft_tier1_time/
ft_tier4_time。**win4070 队列/watcher 不变**。**运行中、无 time 实验结果**；
time 目录/ckpt 独立，不覆盖 random/family；random 原 0/39 保留，整体
random 全阴、family 两格正向、time 运行中（m3 双工）——不称四切分完整验证。

**39 格×折 fail-closed 验收保留**（§5.4）：每 fold 的 24 产物含全部 39 格
（tier1-4 各 5 + ft03 19）× 3 presence 模型行、seed 集合 == `42,43,44`；
`g4_tost_fold` 39 格在场才评 TOST。**收齐并验收前不得称四切分完整验证。**
（该前置已于 2026-10-31 满足：四切分 as-executed 已验收收口。）

### 5.1 每档确切命令（模板；5 格 = `Kp meropenem / Kp piperacillin-tazobactam / Ec aztreonam / Ec ceftazidime / Kp ertapenem`，slug 同 `ft_queue.sh`）

**ft03（tier5，19 格 = 17 G1 头 + 2 CASE_ONLY 头；每 seed 单进程，实测 3.0–3.3 h/seed）**
```bash
# win4070；--extra-drugs 保留 19 格结构；--ckpt-dir 必须显式！
cd ~/amr-plm && ~/miniforge3/envs/amr/bin/python scripts/ft_03_multitask_ordinal.py \
  --seeds 42 --outer-fold family \
  --exclude-alleles data/processed/study_b_d179y_exclusion.csv \
  --extra-drugs ceftazidime/avibactam \
  --out-dir results/ft03_family/s42 --ckpt-dir models/ft03_family \
  > logs/ft03_family_s42.log 2>&1
# s43/s44 同；time 折：--outer-fold time --out-dir results/ft03_time/s4X --ckpt-dir models/ft03_time
```

**ft01 LoRA-600M（tier2，估 2–3 h/作业）**
```bash
~/miniforge3/envs/amr/bin/python scripts/ft_01_lora_esmc600m.py \
  --seeds 42 --outer-fold family \
  --species "Klebsiella pneumoniae" --drugs "meropenem" \
  --exclude-alleles data/processed/study_b_d179y_exclusion.csv --confirm-lora-targets \
  --out-dir results/ft01_family/klebsiella-pneumoniae-meropenem/s42 \
  --ckpt-dir models/ft01_family > logs/ft01_family_klebsiella-pneumoniae-meropenem_s42.log 2>&1
# 5 格 × seed 42/43/44；time 折换 --outer-fold time + results/ft01_time/ + models/ft01_time
```

**ft02 fullFT-300M（tier3，估 1.5–2.5 h/作业）**：同上换
`scripts/ft_02_fullft_esmc300m.py --no-save-backbone`，out
`results/ft02_<fold>/<slug>/s4X`、ckpt `models/ft02_<fold>`。

**tier1 frozen-600M+head（m3max，估 0.5–1.5 h/作业）**
```bash
python scripts/ft_02_fullft_esmc300m.py --seeds 42 --outer-fold family \
  --species "..." --drugs "..." \
  --exclude-alleles data/processed/study_b_d179y_exclusion.csv \
  --frozen-head-only --model esmc-600m --no-save-backbone \
  --out-dir results/ft_tier1_family/<slug>/s42 --ckpt-dir models/ft_tier1_family
```
**tier4 fullFT-600M（m3max 双工，估 2–5 h/作业，`ft_worker2.sh` 并发=2 吞吐 1.4x）**：
同上加 `--full-finetune --model esmc-600m --batch-size 16 --grad-accum 1 --compile`，
out `results/ft_tier4_<fold>/`、ckpt `models/ft_tier4_<fold>`。

### 5.2 输入存在性检查（两机各跑）
```bash
ls data/processed/splits/family.npz data/processed/splits/time.npz \
   data/processed/study_b_d179y_exclusion.csv data/processed/allele_seqs.fa \
   data/processed/amrfinder_variants.csv data/processed/audit_v3/g1_counts_with_clones.csv \
   data/processed/audit_v3/labels_genome_drug.csv
# 五档训练脚本 --dry-run 冒烟（分钟级）：
python scripts/ft_03_multitask_ordinal.py --outer-fold family --dry-run ...
python scripts/ft_01_lora_esmc600m.py --outer-fold family --dry-run ...
# ft02/tier1/tier4 同理
```
注意：ft03 的 family 折 Kp 格大概率 `SINGLE_CLASS_TEST/UNAVAILABLE`（G2 family
折 Kp 全格不可评估是已知格局）——属预期，status 入表即可，不算失败。

### 5.3 耗时账（依据）
| 队列 | 作业数 | 单作业 | 小计 | 依据 |
|---|---|---|---|---|
| ft03 family+time | 6 进程 | 3.0–3.3 h | **18–20 h** | wrapup_job_walls.csv 实测 |
| ft01 两折 | 30 | 2–3 h | 60–90 h | 10-16→10-17 队列 15 作业 ≈1.5 天反推 |
| ft02 两折 | 30 | 1.5–2.5 h | 45–75 h | 10-17→10-18 resume 反推 |
| tier1 两折（m3） | 30 | 0.5–1.5 h | 15–45 h | frozen 主干只训头 |
| tier4 两折（m3 双工） | 30 | 2–5 h | 30–90 h | 双工 3.0 epoch/h（LOG 10-20） |

**建议削峰**：今夜先全速推 **family 折**（外推区，G2 翻盘所在，科学价值最高），
time 折排队尾。win4070 串行总量 ≈5–8 天、m3max ≈2–4 天——"今晚派发"≠"今晚完工"。

### 5.4 merge / 24 / 28 重算与验收（每折完成后，m4air）
```bash
# merge（队列脚本内建 fail-closed，空 glob 不出 ALL DONE）
.venv/bin/python scripts/24_ft_paired_delta.py --family ft03_family   # 等 10 个 family key
.venv/bin/python experiments/g4_tost_fold.py --fold family            # 再 time
```
**fail-closed 验收（39 格×折）**：
- 每 fold 的 24 产物含 **全部 39 格**（tier1-4 各 5 + ft03 19）× 3 presence 模型行；
  seed 集合 == `42,43,44`（24 已内建 identity 校验）；ft 基因组越界 frozen test 行
  会显式 `FT_GENOMES_OUTSIDE_FROZEN_SPLIT` 而非静默丢弃。
- 28-fold：39 格在场（缺格即 RuntimeError），TOST 判定只对 `status==OK` 格，
  非 OK 带 status 入表；输出独立文件名，random 权威表零改动。
- 对照断言：重跑一遍 random 折的 24 `--family ft01` 等 → 新输出与既有
  `paired_delta_ft01_vs_presence.csv` 逐位一致后弃用（防 24 改动引入回归）。

---

## 6. SAE pooled-BH 派生计数再生（**已完成并取回 m4；q_pooled 校验通过**）

**收口（2026-10-27）**：SAE 四档 pooled-BH 全部完成，产物已取回 m4，
q_pooled 校验通过。**全局显著 latent 唯一计数**（`q_pooled < 0.05`，
按 latent_id 去重）与 **per-family q 显著 test rows**（`q < 0.05`）：

| dict | 全局显著 latent 唯一计数 | per-family q 显著 test rows |
|---|---|---|
| dict4096 | **993** | 5162 |
| dict32768 | **3099** | 14171 |
| dict1024_l1x5 | **230** | 1284 |
| dict1024_l1x15 | **218** | 1204 |

**产物**：`results/sae_pooledbh/<dict>/latent_annotations.csv` 与
`latent_top_activating.csv`（各 dict 2 csv + 2 sha sidecar，共 **16 文件**，
主 agent force-add）；mutant caches **不入库**。

**科学结论边界（不变）**：**四档原 gate 全未过**的阴性结论不变；上表为
pooled family×latent BH 全局 FDR 显著关联计数，**不得写成 gate 通过、不得
作临床解释**（显著关联 ≠ 功能验证）。旧"跨家族 min-q（q=0.018 1 个边缘
命中）"口径**仅留历史**。

**派发史（均留证、已关闭）**：① win4070 默认 device 4 路与 ft03 争 GPU →
四档 CUDA OOM（`logs/sae_pooledbh_oom_20261026/`、
`results/sae_pooledbh_oom_20261026/`）；② CPU 单线程 4 路仅 4/24 核、
~2.5 min 优化停止（`logs/sae_pooledbh_cpu1_20261027/`、
`results/sae_pooledbh_cpu1_partial_20261027/`）；③ win 4×4 ~30 min 各档仅
~11–14%、主动停止去重（`logs/sae_pooledbh_win_cpu4_partial_20261027/`、
`results/sae_pooledbh_win_cpu4_partial_20261027/`）；④ 迁 m3 缓存复用方案
（dict4096 建共享缓存 + fail-closed 接续三档）完成收口。G4 ft03 全程未受
影响。详见 LOG 2026-10-27 各条。

---

## 7. 29 summary_full 权威 assay→group 来源恢复
不应盲派——先恢复映射，后跑 29，绝不猜分组（不要今夜盲目派）。现状（§0 事实 8）：
summary_full 的 group 列把 9HIV1/9INFA assay 归入 `enzyme_microbe`，与仓库自身
VIRAL_ORG 规则直接矛盾；且产物词表与代码词表不同——**该列无 producer，不可信；
分组词表/成员冲突未解前 29 不能称已修**。

恢复顺序：
1. 找 ProteinGym v1.3 substitutions zip（sha256 `3a837662…3b921`，在 win4070
   `data/raw/`）内的官方 reference file（`ProteinGym_reference_file_substitutions.csv`，
   含 per-assay taxon）——这是权威 assay→taxon 来源。
2. 交叉核对：assay 名内嵌 UniProt organism mnemonic（HUMAN/NEIME/9HIV1…）→
   UniProt taxonomy 批量解析；两源一致才落表。
3. 映射落定后写唯一 producer `experiments/zs05_summary_full_producer.py`：从
   `summary.csv` + `summary_6b_long/merged` 重算 delta、按**钉死的规则**
   （enzyme_microbe=微生物/酵母酶；human_viral=后生动物+病毒）打 group，输出
   **`summary_full_v2.csv`（新文件）** + provenance（映射来源+sha256）。
4. `29_zs_library_tost.py` 需小改（`IN_CSV/OUT_CSV` 硬编码于 :26-27）加
   `--in/--out`，跑出 `library_tie_tost_v2.csv`；新旧逐 assay 对照，**显式列出
   移组 assay**（如 Haddox_2018、Doud_2016）及其对 `enzyme_microbe/human_viral`
   分组 TOST 的影响。
5. 若 1/2 都拿不到权威源 → **阻塞**，现有 29 输出标注"group provenance
   unverified"，不得引用分组结论。

---

## 8. P2 — 95% 去重敏感性 / G2 rules 工具基线
95% 去重敏感性**已收口（最终策略）**：**`dedup95_balanced` = 正式 random
敏感性**（§8.1）；`dedup95_purged`/`_time` = **极端压力测试**（§8.1/§8.1b）；
time balanced **不采用**（§8.1b）。**全基因组去重最终口径 =
`genome_ani99_grouped` ANI99 grouped bootstrap 零损失，已收口**（§8.1c）；
G2 rules 基线仍**不应盲派**（§8.2）。

### 8.1 95% 近重复去重敏感性：**已收口（2026-10-28，m4air；最终策略）**
- **执行**：仓库内 `third_party/mmseqs-18-8cc5c`（未改系统）
  `easy-linclust --min-seq-id 0.95 --cov-mode 1 -c 0.8`——354 allele →
  **74 簇**（cluster sha `3f59a844…fdf4c5`）。**簇审计**：random 31 跨侧
  簇（test genomes 携带共享簇 1937/2701=71.71%——口径是"携带共享 95%
  等位簇的基因组"、非近重复基因组占比）、genome_clonal 34、time 20、
  family 0 → 触发敏感性。
- **最终策略（定位）**：
  - **`dedup95_balanced` = 正式 random 敏感性**（主引用口径）；
  - **`dedup95_purged` = 极端压力测试**（train 大幅缩水，仅作边界探针）；
  - 朴素 `splits_dedup95/`（test 54 不可用）仅本地诊断不入库。
- **balanced 切分（`splits_dedup95_balanced/`）**：确定性优化——128 起点 +
  翻转/交换爬山，contract 带 `optimization`。random train/test/excluded =
  **51017/12670/0** 与 base **完全相同**，overall test fraction
  **0.198942**，train 覆盖 **100%**，train/test **共享 95% 簇=0**，
  **16 verified_split 通过**。**结构限制**：73% 开发行集中在一个 **9540
  基因组巨簇**内，E. coli/Kp cefpodoxime、Kp CAZ-AVI **test=0**——
  **不能称全 17 格完整验证**。
- **balanced 结果（`results/dedup95_balanced/`，均 3-seed、B=10,000；
  15 格可评估）**：presence logreg 均值 **0.751417**、embedding logreg
  **0.633319**（presence rf **0.705408**/xgb **0.715524**，embedding rf
  **0.599986**/xgb **0.611097**）。配对：logreg **0 显著正/7 显著负/
  8 不确定**（mean Δ=**−0.118098**）；rf **3/3/9**（**−0.091563**）；
  xgb **2/5/8**（**−0.104428**）。正向例：Ec ertapenem rf +0.211864
  [0.177143, 0.248588]、Ec meropenem xgb +0.239151 [0.226856, 0.251010]、
  Ec imipenem rf +0.039823 [0.026549, 0.054572]。**不挑方向，不写全面翻盘**。
- **purged 压力测试（`splits_dedup95_purged/` + `results/dedup95/`，
  16 格）**：test 12670 行逐元素不变，train 51017→13806 行（排除 7610
  genomes），共享簇=0——logreg 3 显著正/6 显著负/7 不确定、rf 3/5/8、
  xgb 0/2/14；presence logreg 绝对均值 0.962446→0.716999。保留为**极端
  压力测试参考**，不再是引用主口径。
- **口径红线**：balanced **保留更多训练覆盖**（train 不缩水），但仍显示
  **绝对性能下降与混合相对结论**——原 G2 random **0/17 是历史原切分结果，
  在 balanced 下也不是完全稳健**；**绝不写"所有切分基线更强"或"pLM 全面
  胜出"**。不改 audit_v3/原四折/原门判；family 两格 superior 不因此删除；
  time 仍运行（time balanced 见 §8.1b，不采用）。产出口径：waiver 之上的
  补充敏感性（LOG 2026-10-28 三条）。

### 8.1b time 折配套净化敏感性（`dedup95_purged_time`）：**已完成（2026-10-28，m4air；定位 = 压力测试）**
- **切分**：同一 74 簇 TSV 生成 `data/processed/splits_dedup95_purged_time/`
  ——**base=time，test 2745 行逐元素不变**，train **57919→16241 行**，
  train/test **共享 95% 簇=0**。time 审计 **20 跨侧簇**、**403/529=76.18%**
  test genomes 携带共享簇（**携带者占比、非近重复比例**）。**原 time 队列
  继续、不改输入/不停止**；family 审计 0 跨侧簇，**family superior 不受影响**。
- **实跑（`results/dedup95_time/`，均 3-seed、B=10,000）**：原 time
  presence、净化 presence、净化 embedding、净化 paired 全部实际跑完；
  **只有 9 格可评估**。绝对均值：presence logreg 原 **0.944335 → 净化
  0.717021**（净化 embedding logreg **0.646060**；rf **0.874835→0.630083**、
  xgb **0.864108→0.499965**）。
- **配对**：净化 logreg **3 显著正/5 显著负/1 不确定**、rf **4/5/0**、
  xgb **0/1/8**；**原 time 对照** logreg **1/1/11**、rf **3/1/9**、
  xgb **2/0/11**——**正向格并非完全一致，不能声称原 time 结论稳健或
  全面翻盘**。例：Kp imipenem logreg +0.344262 [0.338983, 0.344262]、
  Kp ceftazidime logreg +0.133004 [0.132243, 0.133394]；CI 形式如实，
  不推广为小样本普遍规律。
- **time balanced 不采用**：修复 base excluded 3023 行不回流后仍只有
  **1839 test**、Kp CAZ-AVI **test=0**、per-cell 巨大偏差——**只作诊断、
  不用于结果**；`splits_dedup95_balanced_time_excluded_bug` 仅本地旧诊断
  **不入库**。
- **口径**：`dedup95_purged_time` 定位为**极端压力测试**（与 purged 同级），
  **不作 time 主结果**；**不改 audit_v3/原 time 折/当前队列/原门判**；
  **原 time 绝对指标需谨慎解释**。**后续原 time 收菜后**，选代表性微调格
  做净化对照，**不盲目全五档重跑**（LOG 2026-10-28）。

### 8.1c 全基因组去重最终口径：ANI99 grouped bootstrap 零损失（`genome_ani99_grouped`）：**已收口（2026-10-30）**
- **演进**：assemblies 恢复（fna=13,502，2026-10-29 DONE）→ MMseqs2 95%
  purge 诊断（**train 只剩 747**，过度损失）→ Mash 99% purge 诊断
  （**train 只剩 915**，仍过度损失）——**purge 只作诊断、不作主方案**。
- **最终方案 `genome_ani99_grouped`（零损失）**：**Mash 2.3**（k=21、
  sketch=1000、distance≤0.01）对 13,502 assemblies 得 **219 个全基因组
  簇**（`data/processed/genome_ani99/genome99_cluster.tsv`）；base random
  train/test/excluded = **51017/12670/0 完全不变、未删任何样本**；
  `group_ids` = 99% 全基因组簇根，`purpose=clustered_bootstrap`、
  `group_key=cluster_id`——**CI 按近重复簇相关性重采样，不把每行当独立
  样本**。
- **配对结果（`results/genome_ani99_grouped/`，B=10,000、3-seed，
  66 行全部 OK、22 格）**：logreg **2 显著正/6 显著负/14 不确定**
  （mean Δ=**−0.0209216**）；rf **0/1/21**（**+0.0041063**）；xgb
  **4/1/17**（**+0.0157892**）。例：Ec CAZ-AVI logreg +0.238095
  [0.166667, 0.444444]、Kp ampicillin logreg +0.060519 [0.050000, 0.069171]、
  Ec CAZ-AVI xgb +0.428571 [0.214286, 0.666667]、Kp ampicillin xgb
  +0.010807 [0.003536, 0.016764]。**不要外推为普遍规律**。
- **口径红线**：原 G2 random **0/17 不是完全稳健**，但 **ANI99 grouped
  也不支持"pLM 全面胜出"**——**零损失 grouped bootstrap 为主口径**，
  purged 只作诊断；**不改 audit_v3/原四折/原门判/当前 time 队列**；
  **绝不写"所有切分基线更强"或"pLM 全面胜出"**。family 审计 0 跨侧簇
  **不受影响**，time 队列继续。
- **time 折同口径（2026-10-30 夜补充）**：`splits_genome_ani99_grouped_
  time/`（base time train/test/excluded = **57919/2745/3023 完全不变**）
  + `results/genome_ani99_grouped_time/`：66 行 = 39 OK / 15
  SINGLE_CLASS_TEST / 12 UNAVAILABLE_CLASS_COUNTS（与原 time 状态一致）；
  OK 格 logreg **1 正/5 负/7 不确定**（mean Δ −0.0875790）、rf **2/2/9**
  （+0.0313474）、xgb **2/1/10**（+0.0645338）；对原 genome_id bootstrap
  点估计最大变动 0.0028 但 **11 格显著性翻转**，CAZ-AVI/Kp imipenem
  部分格 CI 宽为零（低信息格）。
- **tier4 time 跨机派工（2026-10-30 夜）**：m3 serial 剩余 9 job 由
  **win4070 CUDA 分担 ceftazidime/ertapenem ×3 seeds**（`experiments/
  ft_tier4_time_4070_worker.sh`，同款 argv 不改超参，逐 seed 同步 marker
  防重跑），m3 继续 aztreonam×3；**G4 time 收齐前仍不得称四切分完整验证**。
- **入库**：主 agent force-add `splits_genome_ani99_grouped/`、
  `results/genome_ani99_grouped/`、`genome_ani99/genome99_cluster.tsv`
  与 provenance/inputs.list（**不提交 141MB edges**）及 sha sidecars
  （LOG 2026-10-30）；time 版同规格入库（`splits_genome_ani99_grouped_
  time/`、`results/genome_ani99_grouped_time/`）。

### 8.2 G2 rules 工具基线（RGI / AMRFinderPlus）
> **状态（2026-10-31）：已按本节设计补跑**（`scripts/29b_rules_baseline.py`，
> 2,676 基因组 / manifest 17 G1 cells，RGI CARD localDB + AMRFinderPlus 双工具，
> B=10,000 paired delta vs presence logreg）：rgi 中位 AUROC **0.500**（max
> 0.503；0 正/17 显著负、中位 Δ −0.4695）、amrfinderplus 中位 **0.804**
> （0 正/10 负/7 等效、中位 Δ −0.1665）、spot-check 48/48 一致——**规则工具
> 不敌 presence logreg 基线**；阻塞条件只剩 drug-class→主表药映射签核
> （LOG 2026-10-31 G2 rules 条）。下文为原设计（时点记录）。

- **依赖**：CARD/RGI 生产环境（win4070 `~/localDB`）+ AMRFinderPlus+DB（m3max）；
  属外部实验。
- 最小设计：新 `scripts/29b_rules_baseline.py`（编号避开冲突）——RGI `main`
  （strict/perfect）+ AMRFinderPlus 检出 → 按 **CARD ARO / AMRFinder drug-class
  字段（权威映射，不手编）** 得 (species,drug) R/S 预测 → 21/24 同款 frozen
  split + grouped paired bootstrap B=10,000 出 ΔCI（vs presence 最优头）。
  输出 `results/rules_baseline/`（新树）。
- **阻塞条件**：RGI/CARD DB 版本未钉、assemblies/ORF 输入缺、drug-class→主表药
  映射未签核——任一不满足即停，不做近似替代。known_issues 的
  `12` 号 main() 复跑可搭车同一台机器。

---

## 9. 完成后文档更新清单

| 时机 | 文件 | 内容 |
|---|---|---|
| P0a 完成 | `experiments/LOG.md`（newest first） | 8-seed 证据链恢复：sidecar 找回或重跑 hash 对照、rebuild exit 0、10/10/9 复核；`docs/known_issues.md` 8-seed 项改为"sidecar 补齐、rebuild exit 0" |
| P0b 完成 | 已完成 | LOG 2026-10-26 RQ5 三 seed 条目；README/报告/案例/卷宗/interview/methodology/proposal 附录/known_issues 已切 18.16%±2.42pp 主口径、17.96%±3.4pp 降历史 |
| kmer schema 再生 | **已完成**（2026-10-27 m4air） | LOG 2026-10-27 条目；known_issues kmer 项移"本轮已修"；canonical 132×38 + legacy30 保留，结果文件由主 agent force-add |
| P0c 完成 | **已完成（2026-10-31，判定=不通过）**：LOG.md（2026-10-31 P0c 条）、proposal 附录 B #1、methodology.md G3b 行、README、report*/interview/case_report* 均已按阴性判定改写 | `g3b_full_prereg_pass=False`——**G3b 仍不得称完整预注册 PASS**（基线齐、判定不通过）；baseline 三分命名（onehot_Ω-loop / onehot_known-decision / wt_lr_family_homology）入表 |
| P1 family 收口 + time 启动/双工 | **family 已完成；time 已收齐（2026-10-31）并随四切分 as-executed 验收** | LOG 2026-10-27 family 条 + time 启动条 + m3 双工优化条；`g4_tiers_summary.md` family 节（random 节不动）；known_issues P1 改 family 完成/time 双工运行+watcher；README/report*/proposal/methodology/interview/case_report family 注记；结果 force-add |
| SAE 完成 | LOG.md、known_issues、proposal 附录/methodology/interview/sae_design | pooled-BH 全局显著计数已再生（993/3099/230/218）；min-q 仅留历史；16 文件 force-add |
| 95% 去重敏感性 | **已收口**（2026-10-28 balanced 正式 + purged 压力测试）+ **全基因组最终口径 ANI99 grouped 零损失**（§8.1c，2026-10-30） | LOG 2026-10-28 四条 + 10-29 下载条 + 10-30 ANI99 收口条；known_issues 全基因组项改已完成；AGENTS/methodology/proposal/interview/README/report* 更新为 ANI99 grouped 主口径；`splits_genome_ani99_grouped`/`results/genome_ani99_grouped`/`genome_ani99/` 等 force-add |
| 29 | LOG.md、known_issues、report_draft* 分组段 | summary_full producer 补记、移组清单、29 v2 结论 |
| P2 | LOG.md、known_issues | 启动即记设计与依赖判定；结果无论正负入 LOG |

通用：所有新条目按 AGENTS.md LOG 契约（日期/问题/方法/3-seed mean±std 或 N/A/CI/
commit `pending (base c30f860)`/机器署名）；push 前两层门（`.venv-ci` + `.venv`
ruff+pytest）。

---

## 10. 派发分级汇总

| 项 | 分级 | 机器 | 今夜动作 | 预计 |
|---|---|---|---|---|
| P0a sidecar 补回 | **已完成**（"有就用"取回 sidecar，未重跑；rebuild exit 0） | m4air+win4070 | 收口见 §2（24 cells，10/10/9） | 已完成 |
| P0b RQ5 三 seed | **已完成**（s42 复算非重训） | m4air | 已出 18.16%±2.42pp | 已完成 |
| kmer 38 列再生 | **已完成**（canonical 132×38；legacy30 保留） | m4air | 结果文件 force-add；与 20 号可拼接 | 已完成 |
| P0c WT-LR+ΔCI | **已完成（2026-10-31，阴性）**：按 §4 建议口径跑（WT-LR 口径未逐行确认，歧义入 provenance），ΔCI_lo 全 ≤0，`g3b_full_prereg_pass=False` | m4air | `zs_02b_wtlr_delta_ci.py` 已跑（B=10,000） | 已完成 |
| P1 G4 family/time | **family 已完成并独立验证**（39 格分母齐；TOST 0/8/2/6/23；两格 superior）；**time 已收齐（2026-10-31）**：39 格 TOST 6/1/0/21/11，0 superior/6 equiv/1 inferior；tier2/3/5=win4070、tier1/4=m3max（ceftazidime×3 与 ertapenem s43/s44 由 win4070 分担） | win4070+m3→m4air | 五档 delta 已齐、`g4_tost_summary_time.csv` 已产出（sha256 c1af2e24…）；**已验收（2026-10-31）：四切分 as-executed 收口**；LoRA-6B stretch 档不属本门判——**2026-11-04 决策终止（1/15 留档不作推断，见 `results/ft_lora6b/TERMINATED.md`）** | family 已完成；time 已收齐（2026-10-31）；LoRA-6B stretch 已终止（2026-11-04） |
| SAE pooled-BH | **已完成并取回 m4**（q_pooled 校验通过；全局显著 latent 993/3099/230/218） | m3→m4air | 16 文件 force-add；gate 阴性结论不变 | 已完成 |
| 29 assay→group | **不应盲派** | — | 先恢复权威映射（§7），拿到才写 producer | 视映射获取 |
| P2 95% 去重 | **已收口**：等位 `dedup95_balanced` 正式敏感性；**全基因组最终 = `genome_ani99_grouped` ANI99 grouped bootstrap 零损失**（219 Mash 簇，train/test 51017/12670/0 不变；purge 仅诊断 train 747/915；22 格 logreg 2/6/14、rf 0/1/21、xgb 4/1/17） | m4air | 原 0/17 非完全稳健但 ANI99 grouped 不支持"pLM 全面胜出"；不改原门判；family 0 簇不受影响、time 继续 | 已完成 |
| P2 G2 rules | **已跑（2026-10-31）**：rgi 中位 AUROC 0.500（0 正/17 显著负）、amrfinderplus 中位 0.804（0 正/10 负/7 等效）——规则工具不敌 presence logreg | win4070/m3max→m4air | `29b_rules_baseline.py` 已跑；drug-class 映射仍待签核（引用带 as-executed + 映射注记） | 已完成（映射签核遗留） |

**剩余需人确认**（见 §0 末）：29 权威映射源的获取途径；G2 rules 的
drug-class→主表药映射签核（§8.2 遗留）。WT-LR 特征口径已按 §4 建议口径执行
（2026-10-31，未逐行确认、歧义入 provenance）；seed8 sidecar 已取回（P0a 收口）。

---

## 11. G5 S181T 后续研究引子（当前不执行）

当前无湿实验条件：本项**不列入今晚/近期任务**，不冻结、不指派任何预注册或
实验执行。仅留一个开放引子：**若未来有实验合作，可在同载体同宿主 WT 对照下
评估 KPC-2 S181T 的相关药物表型（CAZ-AVI / ceftazidime / meropenem）**；
届时的实验设计与判定标准由未来合作方共同制定，本文不预设。现状口径不变：
S181T 仅 **`candidate, not validated`**；G5 探索（exploratory hypothesis
generation）GO 不变，**validated/adopted 不升级**；多模型打分不能替代实验。

</details>
