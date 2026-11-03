# 接力说明 · rf canonical 统一补跑（win4070，2026-11-02）

> **接力 agent 265 · 2026-11-04 终局状态（下面 264 与 257 的叙述均保留未改，其中「C4=无 canonical 产物」等判断已过时）**
>
> - **全批收尾完成**：`C42` 权威终态 **DONE rc=0**（2026-11-02T22:50:01Z→23:28:43Z，38 min）——
>   前版担心的失联窗口发生在**完成之后**，`status/C42.status` 与 `irreducibility_canonical/` 20 件（sidecar 逐件验签）互证。
> - 十棵 canonical 树已全部回传 m4（deliver 按 DONE 闸门，含 `irreducibility_canonical`）；
>   `reconcile.py`/`report_md.py`/`annotate.py --apply` 已重跑（幂等）。
> - **终版 `RECONCILE_REPORT.md` 已出**（含 C4 全量对账：193 格 / 338 数值 / 3 翻转；
>   protocol/logreg 层逐位不变，移动集中在 knn/svc oracle 候选臂；结论不动；
>   全批翻转 17 格清单、A4 6/10 vs A4.1 7/10 双口径终值、of record = A4.1 建议、锚链 sha 交叉核验）。
> - `tools/report_md.py` 修正一处渲染 bug（`c4_section` merge 键 `scope` → `scope×species×drug` + 行数守卫）；
>   `laneC.sh` 修正版已推回 win4070 并把 m4 侧被 logs 镜像冲回旧版的根文件一并恢复（三处同 sha `fac49547…`）。
> - 红线执行：**未 commit/push**（工作区仅 irreducibility 的 md/provenance 及其 sidecar 4 个已跟踪文件因改标刷新而变），
>   **未写 `experiments/LOG.md`**，未改任何容差/判据定义/既有数字。

> **接力 agent 264 · 2026-11-03T03:05Z 收尾状态（本文其余部分是 257 的叙述，保留未改）**
>
> - **主对账报告 = `RECONCILE_REPORT.md`**（同目录，已带 `.sha256` sidecar）；本文件只是过程说明。
> - 七路：A4 / A4.1 / B4a / B4a.2 / B4b / D4 = **DONE 且已回传已对账**；
>   **C4 = 无 canonical 产物**（lane C 的 `C42` 最后观测 `RUNNING` 于 2026-11-02T23:06:34Z，
>   此后 win4070 不可达，终态不可判定；`status/C42.status` 恢复后会是**过期的 RUNNING**，别当结论用）。
> - 失联已定量：`02:28:58Z`—`03:02:49Z` 每 60 s 一次共 **30 次探测全部不可达**；m4 自身网关正常、
>   ARP 表内 `10.0.2.x` 整段消失 → 判定 **win4070 本机离线**（`m3` 也不可达，无法借道跳板）。
>   **本接力会话到此不再重试**，机器回来后按 `RECONCILE_REPORT.md` §7 第 1 条两步续做。
> - lane C 的 ERA / MF / B4B2 / HS 四步 rc=0，产物在 m4 的
>   `results/{era_matched,multi_family_holdout,head_start,rescue_dose_response}_canonical/`。
> - **续 C4 只需两步**（详见 `RECONCILE_REPORT.md` §7 第 1 条与 §8）：
>   ① 机器回来后看 `~/amr-plm/results/irreducibility_canonical/` 是否已生成 20 件；
>   ② 有 → m4 跑 `bash logs/rf_canonical_20261102/tools/deliver.sh`（幂等，自动对账+改标）；
>   无 → 先 `scp logs/rf_canonical_20261102/tools/laneC.sh win4070:~/amr-plm/logs/rf_canonical_20261102/laneC.sh`
>   （tools/ 那份修好了 B4B2 搬运判据的缺陷），再单独执行 `run_step C42 …` 那一段。
> - 红线执行：**未 commit/push**（工作区对已跟踪文件零改动，`git diff` 为空）；**未写 `experiments/LOG.md`**；
>   未改任何 `REPRO_TOL`/判据定义/既有数字；m4 本地代跑值逐字保留，只插指针行。

**读者**：接手本任务的任何 agent（含超时后的接力者）。主 agent = m4air 上的 Kimi Code 主 agent。

## 0. 一句话状态查询

```bash
ssh -n win4070 'cat ~/amr-plm/results/rf_canonical_v20261102/CANONICAL_PROGRESS.md'
cd "/Users/lessray/Desktop/kimi code/amr-plm" && tail -20 logs/rf_canonical_20261102/driver.log
# m4 侧自动收菜守护（A4/A4.1 落地就收，不需要有人在线）：
pgrep -f deliver_watch.sh && tail -20 logs/rf_canonical_20261102/deliver_watch.log
# A4 单步权威状态（比刷日志快）：
ssh -n win4070 'grep S_STATE ~/amr-plm/results/rf_canonical_v20261102/status/A4.status; grep "^\[a4\]" ~/amr-plm/logs/rf_canonical_20261102/A4.log'
```

进度文件由 **`logs/rf_canonical_20261102/render_progress.sh` 每 60 s** 从状态文件重渲染
（RUNNING / DONE / FAILED / BLOCKED_DEPENDENCY + 退出码 + 起止 UTC + 用时，外加产物目录
文件数与最近事件）。

> 注意：`step_lib.sh` 的 `run_step()` 只在泳道启动时渲染一次，泳道脚本正被运行中的 bash
> 按字节偏移读取、不宜就地改，所以渲染由独立的 `render_progress.sh` 守护负责
> （win4070 上 `pgrep -f render_progress` 应恰好 1 个进程；`--once` 可手动渲染一次）。
> 每步权威状态始终在 `results/rf_canonical_v20261102/status/<STEP>.status`。

### 0.1 实测用时（用来判断还剩多久，别拿 m4 的用时外推）

| 步骤 | m4 本地用时 | win4070 用时 | 状态 |
|---|---|---|---|
| B4A | ~48 min | 6 min（12:07:26→12:13:33Z） | DONE |
| B4A2 | ~2.1 h（7711 s） | 26 min | DONE |
| B4B | — | 30.6 min 后 rc=1 | FAILED（fail-closed 锚，见 §3.3） |
| C4 | 未知（日志只有终行） | 47.5 min 后 rc=1 | FAILED（fail-closed 锚，见 §3.4） |
| A4 | **7376 s**（分阶段 384/3004/4922/7229/7376 s） | family 段 **5365 s**（13:32:42Z）；**random 段 done at 13823 s**（= 15:53:41Z，段内增量 **8,458 s**）；time/genome_clonal/era 三段进行中 | RUNNING |
| A41 | 7711 s | 未开始（lane A 排在 A4 之后） | 排队 |
| D4 | 未知 | **60 min**（13:58:09→14:58:12Z） | DONE |

**为什么 4070 反而更慢**：`ps` 显示占用 CPU 的**只有我自己这两个作业**
（fusion_07 1172%、zs_09 1046%，合计 ~22 核 / 24 核），load 34–39 是**自己造成的超订**，
不是别人占机。两泳道并行时每个作业都按 24 核开线程 → 可运行线程数翻倍 → 抖动。
所以 lane B 跑完（D4 落地）后 A4 会自然提速；**若还要补跑，建议串行、并给脚本显式限制线程**
（这是执行口径，不是数值口径）。

**排期（据 16:00Z 实测定稿）**：A4 的 family 段在 4070 上 5365 s，而 m4 同段 384 s（14×）——
但那段全程与 lane B（B4B/C4/D4）重叠，不能用来外推。**random 段才是可用基准**：13:32:42Z 起跑，
15:53:41Z 出 `[a4] split=random done at 13823s` → 段内增量 **8,458 s**，而 m4 同段增量 2,620 s
→ **比率 3.23×**。此时 lane B 已于 14:58:12Z 全部退出，A4 独占（`ps` 1222% CPU，load 从 34–39
降到 13.9），所以 3.23× 是**无并发下 4070 对 m4 的真实倍率**；family 段的 14× 是超订造成的。

按 3.23× 外推剩余三段（m4 增量 time 1,918 + genome_clonal 2,307 + era 147 = 4,372 s）
→ 还需约 **14,100 s ≈ 3.9 h**，即 **A4 约 11-02 19:50Z 落地**（含收尾复现闸，见 §3.2 的 era 压线风险）。
A4.1（m4 全程 7,711 s，且 fusion_08 的 random 段实测比 fusion_07 更慢）按同比率 ≈ **6.9 h**
→ **约 11-03 03:00Z**。

**因此本批不再由在线会话等菜**：已装一个不依赖会话的守护
`logs/rf_canonical_20261102/tools/deliver_watch.sh`（16:00Z 起，pid 97269），它对 A4/A4.1
各自到达终态时自动跑一次 `deliver.sh`（幂等），36 h 无人值守上限。核查/重启：

```bash
pgrep -f deliver_watch.sh                                   # 在不在
tail -20 logs/rf_canonical_20261102/deliver_watch.log       # 它做了什么
# 重启（同一日志追加）：
nohup bash logs/rf_canonical_20261102/tools/deliver_watch.sh \
  >> logs/rf_canonical_20261102/deliver_watch.log 2>&1 < /dev/null &
```

> `logs/rf_canonical_20261102/deliver_watch.log.testpolluted` 是我测守护逻辑时用打桩副本
> （沿用了同一 LOG 路径）写出的 `STUB-DELIVER` 行，**不是真实收菜**，已轮转留证并在新日志头部说明。

**若要压缩用时**：给脚本显式限制 BLAS/joblib 线程数，或让 A4.1 不排队而是等 A4 落地后再起——
两者都是**执行口径**（不改任何数值口径、不动任何 tol/闸），且属主 agent 的排期决定，我没有动。

## 1. 七步与产物目录（step id → win4070 产物 → 回传到 m4air 的目录）

| step | 脚本 | win4070 产物目录 | m4air 落地目录 |
|---|---|---|---|
| A4 | `scripts/fusion_07_three_way_routing.py` | `results/gated_routing_v2_canonical/` | 同名 |
| A41 | `scripts/fusion_08_zs_veto_routing.py` | `results/gated_routing_v3_canonical/` | 同名 |
| B4A | `experiments/early_warning_eval.py` | `results/early_warning_canonical/` | 同名 |
| B4A2 | `experiments/early_warning_curve_eval.py` | `results/early_warning_curve_canonical/` | 同名 |
| B4B | `experiments/rescue_dose_response_eval.py --mode dose` | `results/rescue_dose_response/`（**无 --out-dir，原位覆盖**） | `results/rescue_dose_response_canonical/` |
| C4 | `experiments/irreducibility_eval.py` | `results/irreducibility/`（**原位覆盖**） | `results/irreducibility_canonical/` |
| D4 | `scripts/zs_09_rescue_scheme_eval.py --models logreg,rf,xgb` | `results/zs_rescue_struct_canonical/` | 同名 |

m4air 侧的 m4 本地代跑读数（被取代者）留在原目录，**逐字未改**：
`gated_routing_v2 / gated_routing_v3 / early_warning / early_warning_curve /
rescue_dose_response / irreducibility / zs_rescue_struct`。

## 2. 收菜 + 对账（幂等，可反复跑）

```bash
cd "/Users/lessray/Desktop/kimi code/amr-plm"
bash logs/rf_canonical_20261102/tools/deliver.sh
```

`deliver.sh` 先镜像 win4070 的 status/progress/logs，再**只对 status=DONE 的路线**回传
（防两件事：路由脚本运行中就在 out-dir 落检查点 → 半成品；B4B/C4 原位目录在补跑前装的
还是 m4 本地值 → 假 canonical）。随后跑 `reconcile.py`（逐格差异 + 显著性翻转 +
A4/A4.1 判据统一口径）与 `report_md.py`（markdown 表格）。产物：

- `results/rf_canonical_v20261102/diff_<track>_<file>` — 逐格数值差异（只列动过的）
- `results/rf_canonical_v20261102/verdict_flips_<track>_<file>` — 显著性类别翻转（sig+/sig-/ns）
- `results/rf_canonical_v20261102/reconcile_summary.json` — 全部读数（含判据 1/2 的
  含-rf 与剔-rf 两套口径、R 名单与保持/丢失明细）
- `results/rf_canonical_v20261102/RECONCILIATION_tables.md` — 表格化摘要

标签改写（把 pending_canonical 改成 canonical、并在 m4 本地目录插一行指向 canonical）
**已由 `deliver.sh` 第 3 步自动执行**（`annotate.py --apply`，日志在 `annotate_console.txt`）。
顺序是硬要求：rsync 会用 4070 的原始产物覆盖本地 canonical 目录，把上一轮打好的状态块一起
冲掉，所以 annotate 必须在 deliver 的最后一步重跑（幂等）。手工复查/预览：

```bash
.venv/bin/python logs/rf_canonical_20261102/tools/annotate.py            # 先 dry-run 看清单
.venv/bin/python logs/rf_canonical_20261102/tools/annotate.py --apply    # 只改标签，数值不动；sidecar 自动重签
```

## 3. 已核对的前提（不要再查）

- win4070 `~/amr-plm` 已 `git pull --ff-only` 到 **3805f0f**，工作树干净
  （仅剩 4 个 gitignored 未跟踪数据目录：`genome_ani99/`、`genome_dedup95/`、
  `splits_genome_ani99_purged/`、`splits_genome_dedup95_purged/`）。
  pull 前把 10 个「现已入库但 win4070 上是未跟踪副本」的脚本/测试删掉了——
  逐一 sha 比对：9 个与 main **逐字节相同**，只有 `scripts/zs_09_rescue_scheme_eval.py`
  不同（win4070 旧版），备份在 win4070 `~/amr-plm-prepull-backup-20261102/`。
  另外 93 个 `data/processed/` 文件与新提交冲突，全部**逐字节相同**，删除后由 pull 复原，
  再 `git checkout -- data/processed/` 补齐 ff-merge 未重写的既有跟踪文件。
- 全部关键输入在两机 **sha256 逐字节相同**（labels/splits/era/early_warning(+curve npz)/
  嵌入缓存/zs 分数表/门参照 CSV）。缺的只有 5 个 curve 训练窗 npz（gitignored 大数组），
  已从 m4air rsync 过去并用入库的 `.npz.sha256` 验签通过。
- 环境同版：python 3.12.x，numpy 2.5.3 / pandas 3.0.6 / scipy 1.18.1 /
  scikit-learn 1.9.1 / xgboost 3.4.1（与 m4air `.venv` 完全一致）。
- 七个脚本的 `--self-check` 在 win4070 全 OK；A4 冒烟跑（family × ampicillin × rf，
  61 s，rc=0）证明 fail-closed 质量闸在 4070 上全部通过。
- `zs_10_struct_allele_scores.py` 三张结构分数表在 win4070 重算 = m4air 既有表
  **逐字节相同**（74f19e0a… / e33792cf… / b52b2562…）→ 分数与机器无关，**D4 只重跑 zs_09**。

## 3.1 已定论：A4「8/10 vs 5/10」是口径差，不是数据差

`reconcile.py` 用同一份 `results/gated_routing_v2/paired_delta.csv` 复算出两套数：

| 口径 | A4 | A4.1 |
|---|---|---|
| **fail-closed**（脚本 md 自报口径：`ROUTE_FAILED`/`DEFAULT_NO_OOF` 按丢失计） | **5/10** | **7/10** |
| CI 过零（只要 `route ΔCI_lo>0` 就算保持，回退臂产生的增量也记给路由） | **8/10** | 10/10 |

差异恰好是 3 个 `DEFAULT_NO_OOF` 格：Ec/ertapenem/logreg、Ec/ertapenem/rf、Ec/meropenem/rf
（`reconcile_summary.json` → `A4:m4_local.all_models.fallback_credit_cells`）。
`experiments/LOG.md:23` 的「family 救援保持 8/10」用的是第二套口径（同段「12 声明式回退中
3 个仍保持救援」即这 3 格），而产物 `gated_routing_v2_summary.md:23` 自报 5/10 用第一套。
**canonical 到齐后仍按 fail-closed 报终值**，CI 口径作为披露值并列，不再单独成文。

## 3.2 A4 比对自带一个坑（接力者必读）

`results/gated_routing_v2/gated_routing_v2_provenance.json` 记的 `script_sha256`
= `c3a68cdf…`，而 `scripts/fusion_07_three_way_routing.py` 现版（3805f0f，两机一致）=
`04803043…`。**m4 那次 A4 用的是入库前的另一版脚本，旧文本已不可恢复**（`git log` 该文件只有
一个提交；dangling blob 与全对象库扫不到该 sha；4070 pull 前备份里只有 zs_09）。
所以 A4 的 canonical−m4 差 = 代码差 + 机器差，不可分解；**A4 一律以 canonical 为准**。
其余路里 A4.1 与 B4b 的 provenance 记的脚本 sha 与现版相同（纯机器可比），
B4a/B4a.2/C4/D4 的 provenance 不记脚本 sha（只能靠结果形态与漂移量级间接判断）。
细节与推断过程见 `RECONCILIATION.md` §3.1。

## 3.3 已定论：B4b 的 canonical 复跑被 fail-closed 闸挡死（不要再重跑、不要放宽 tol）

4070 `B4B` 步骤 rc=1（12:39:58Z→13:10:36Z，30.6 min），日志两行，死因是
`reproduction gate FAILED (logreg): 1`：33 个 logreg 硬闸里恰好 1 个不过 ——
`family_era_matched_tem / Escherichia coli / cefotaxime / logreg`，
`abs_diff = 6.6735112936346e-03` vs `REPRO_TOL = 1e-06`
（`experiments/rescue_dose_response_eval.py:67`、闸在 `:690`–`718`）。

三点必读：

1. **不是漏同步**：该步骤消费的全部输入（labels/inventory/features npz/
   `bla_variant_labels.csv`/`allele_seqs.fa`/四臂 split npz 与 stored csv，含
   `results/multi_family_holdout/paired_delta_multi_family.csv 99f60ac9c554`）两机逐字节相同；
   仓库同为 `3805f0f` 且工作树干净。同输入同代码重跑只会得到同一失败。
2. **差的性质可验算**：该格 18×1948 = 35,064 对比较；`abs_diff × 35064 = 234.000000000003`
   且两侧 `×35064` 都是精确整数（−9506 / −9740）→ 两机差的是**恰好 234 对严格不等号的取向**，
   不是末位浮点。所以 logreg 跨机并非逐位可复现（B4a/B4a.2 里 logreg 也动过 9 格），
   只是幅度通常更小；1e-06 硬闸 × 断变统计量才把它变成致命。
3. **我没有绕过它**：没改 `REPRO_TOL`、没动闸、没用 `--models logreg` 规避（都是改语义）。
   B4b 因此**没有 canonical 产物**；4070 的 `results/rescue_dose_response/` 仍是 m4 本地副本
   （24 个同名文件逐字节相同，只少输出 `per_genome_scores.csv`）。B4b 的 of-record 走向
   须主 agent 二选一，见 `RECONCILIATION.md` §4.2。

连带的两条已排除：`irreducibility_eval.py`（C4）不读 `results/rescue_dose_response`，
故 B4b 受阻不污染 C4；4070 `results/kmer_baseline/` 与 m4 有 3 个文件内容不同、少 2 个，
但 C4 只读其中 `reconstructed_allele_seqs.fa`（两机相同 `690ab33d7e6a`），无影响。

## 3.4 已定论：C4 同样被 fail-closed 锚挡下（与 B4b 同因，接力者必读）

4070 `C4` 步骤 rc=1（13:10:36Z→13:58:09Z，47.5 min），**未写任何文件**（`results/irreducibility`
里全部文件 mtime 仍是 11:51:43Z 同步时刻）。日志一行：

```
k=0 reproduction FAILED: {"n_ok_cells_compared": 21, "max_abs_diff_presence": 8.33e-17,
 "max_abs_diff_embedding": 9.66e-04, "n_train_mismatches": 0, "tolerance": 1e-09,
 "ok": false} — aborting without writing
```

要点：**presence 位级一致、embedding 差 9.66e-04**，锚容差 `REPRO_TOL = 1e-9`
（`experiments/irreducibility_eval.py:143`，闸在 `:1064`–`1070`）。与 B4b 合起来的根因是
「**锚参照产自哪台机**」：

- B4b 比 `results/multi_family_holdout/paired_delta_multi_family.csv`、C4 比
  `results/era_matched/paired_delta_era_matched.csv` + `results/head_start/curves.csv`，
  这三个参照都是 **m4 产物**（m4 mtime 依次 2026-11-01T15:42:00 / 19:43:05 / 22:07:18；
  4070 侧 mtime 一律 2026-11-02T11:51:43Z = 我 rsync 的时刻，4070 原本没有这些文件），
  而脚本按同机容差 1e-06/1e-09 要求跨机位级一致 → 结构性不可能。
  `irreducibility_eval.py:57` 自己就写着「within 1e-9 **(same box)**」。
- D4 比的 `results/embed_baseline/paired_delta_vs_presence_family.csv` 是 **4070 本机 10-24 产物**
  （4070 mtime 2026-10-24T03:25:46，早于我所有同步），且 `zs_09` 的闸是 1e-03 → 同机复现应能过。
- `results/zs_rescue/provenance.json` 记 `"machine": "lessray-JiguangX-Series-GM6AQ7C"`
  = 4070 主机名，可作产地判据。

我没有动任何 tol、没有加 `--models` 规避。完整论证在 `RECONCILIATION.md` §4.3。

## 4. 已知限制 / 遗留

1. **A4/A4.1 多 seed（45-49）跑不了**：`fusion_07/08` 的 main() 硬门
   `seeds must stay (42, 43, 44) (pre-registered contract)`
   （`scripts/fusion_07_three_way_routing.py:1218`、`fusion_08:1391`），
   `n_boot` 同样钉死 10000。收窄两格 CI 属于**改预注册口径**，要主 agent 决定；
   一旦决定，命令是（win4070，仓库根）：
   ```bash
   ~/miniforge3/envs/amr/bin/python scripts/fusion_07_three_way_routing.py \
     --seeds 42,43,44,45,46,47,48,49 --out-dir results/gated_routing_v2_seed8   # 需先解除硬门
   ```
2. 脚本把「执行机 / pending_canonical」标签**硬编码**在 md 与 provenance 里（不分机器），
   所以 canonical 产物里这些字样需要 `annotate.py` 改写；CSV 内的 `canonical_status`
   **数据列**不改写（改了会破坏与脚本输出的可复现一致性），以目录级 provenance 为准。
3. win4070 上留了两个工作物：`~/rf_canonical_snapshots/20261102/`（原位覆盖前的
   m4 本地快照，含 reproduction_gates/irreducibility 等，**对账期间别删**）与
   `~/amr-plm/logs/rf_canonical_20261102/D4_input_bytecheck/`（zs_10 分数表机器无关性
   验证的临时输出，可删；已从 results/ 根移出，避免与产物混淆）。
4. ~~两条泳道并发时 A4 首折（family）约 20 分钟量级；单泳道独占会更快~~ —— 已实测，见 §0.1：
   family 段在并发下 5365 s，random 段在独占下 8,458 s（**3.23× m4**）。
   **不要**为了快而中途杀进程：检查点按 split 落盘，杀掉就浪费已完成的那一折。
5. **ETA 以 §0.1 的实测外推为准**（16:02Z 定稿：A4 ≈ 11-02 19:50Z，A4.1 ≈ 11-03 03:00Z）。
   旧条目里的 m4 单机数字（A4 7376 s、A4.1 7711 s）只作为外推基数保留：
   `logs/fusion_07_a4.log` 末两行给出 family 384 s → random 3004 s → time 4922 s →
   genome_clonal 7229 s → family_era_matched 7376 s；`logs/fusion_08_a41.log` 给出 A4.1 7711 s。
   **收菜不需要有人守着**：`tools/deliver_watch.sh` 会在两路各自到达终态时自动跑 `deliver.sh`。

---

## L. lane C（同机锚点链）· 由接力 agent 264 追加，2026-11-03T02:45Z

**为什么要新泳道**：B4b/C4 首跑（lane B）不是慢、也不是崩，是被脚本自带的**同机复现闸** fail-closed 拦死
——它们比对的锚点（`era_matched` / `multi_family_holdout` / `head_start`）产地是 m4air，
而 dense 嵌入特征上 `LogisticRegression` 的收敛路径随 BLAS 身份而变：
m4 自测 0 对 rank 翻转（差 5.55e-17），win4070 是 234 对（6.67e-3）、钉 1 线程仍 12 对（3.42e-4），
`OMP_NUM_THREADS` / `VECLIB_MAXIMUM_THREADS` 都救不了，`REPRO_TOL`（1e-6 / 1e-9）属预注册口径不许放宽。
探针与逐格证据：`RECONCILE_REPORT.md` §2.2，探针脚本 `logs/rf_canonical_20261102/tools/probe_b4b_cell.py`。

**做法**：不改代码、不改容差，只用脚本自带的锚点/输出 CLI，在 win4070 上用同一冻结输入（22 件输入两机
sha256 相同，见 `logs/rf_canonical_20261102/b4b_input_bytecheck/`）重算锚点，再让 B4b/C4 与同机锚点比：

```
ERA  era_matched_eval        --out-dir results/era_matched_canonical
MF   multi_family_holdout    --out-dir results/multi_family_holdout_canonical --cited-* <canonical ERA>
B4B2 rescue_dose_response    --mode dose            （无 --out-dir → 隔离树 ~/rf_chain/b4broot）
HS   head_start_eval         --out-dir results/head_start_canonical --stored-delta <canonical ERA>
C42  irreducibility_eval     --out-dir results/irreducibility_canonical --stored-delta <ERA> --hs-curves <HS curves.csv>
```

结果：ERA 78 s / MF 165 s / B4B2 624 s / HS 275 s 全部 rc=0；**B4b 的 logreg 硬闸 33/33 通过**、
97/99 复现闸通过（m4 基线 94/99），HS 的 k=0 同机锚 PASS（8.33e-17 / 1.11e-16 ≤ 1e-9）。
锚点漂移（ERA 7 格 / MF 5 格 / HS 108 格）显著性翻转 **0**——换锚不动任何结论。
**`C42` 在 23:06:34Z 仍 RUNNING 时 win4070 失联（ssh/ping/nc 全不通，连续 ≥3.5 h），终态不可判定。**

**给下一个 agent 的坑**：
1. `laneC.sh` 里 B4B2 的搬运判据原本是 `[ -s .../dose_response.csv ]`，但现行 `--mode dose` 写的是
   `per_genome_scores.csv`（`dose_response.{csv,json,md}`/`arm_summary.csv` 是旧版遗留），所以那次 rsync
   静默跳过，本会话手动 rsync 补上；**修好的版本在 `logs/rf_canonical_20261102/tools/laneC.sh`**，
   4070 上那份仍是旧版，重跑前先 scp 上去（`deliver.sh` 会用 4070 的 logs 目录覆盖 m4 的同名镜像）。
2. `reconcile.py` 的 `TRACKS` 已加 `ERA`/`MF`/`HS` 三条链路线；若某文件键不唯一或缺列，`diff_table`
   会 `SystemExit` 拖垮整轮——新增路线后先看 `reconcile_console.txt` 是否 `reconcile ok`。
   C4 七张表的键已在 m4 侧预校验（唯一、列齐备），C42 落地即可直接跑。
3. `annotate.py` 已会改写 provenance 里脚本硬编码的 `canonical_machine` / `rf_xgb_canonical_status`
   pending 标签（原串存 `*_script_label`）并改 md 标题的机器署名；CSV 的 `canonical_status` 数据列不动。
4. `routing_definition.json` 是 pre-run 冻结契约，**不要**为了改标去重签它。
