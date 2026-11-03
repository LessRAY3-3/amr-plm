# rf canonical 统一补跑进度（win4070 · 2026-11-02）

- 本文件由 `logs/rf_canonical_20261102/render_progress.sh` 每 60s 从 `status/*.status` 重渲染；
  最后刷新：2026-11-03T16:12:51Z。
- 步骤原始状态：`results/rf_canonical_v20261102/status/*.status`（权威）；
- 日志目录：`logs/rf_canonical_20261102/`；驱动控制台输出：同目录 `driver.log`。
- 状态语义：DONE=退出码 0；FAILED=非零退出（产物不可信，看日志）；
  BLOCKED_DEPENDENCY=上游失败故未执行（fail-closed）；RUNNING=进行中；缺行=尚未开始。

| step | 内容 | 状态 | rc | 开始 (UTC) | 结束 (UTC) | 至今/用时 | 日志 |
|---|---|---|---|---|---|---|---|
| A4 | A4 三路路由 fusion_07 → results/gated_routing_v2_canonical | DONE | 0 | 2026-11-02T12:03:17Z | 2026-11-02T17:56:31Z | 353min | `logs/rf_canonical_20261102/A4.log` |
| A41 | A4.1 zs 否决路由 fusion_08 → results/gated_routing_v3_canonical（--a4-paired 指向 canonical A4） | DONE | 0 | 2026-11-02T17:56:31Z | 2026-11-02T20:35:39Z | 159min | `logs/rf_canonical_20261102/A41.log` |
| B4A | B4a 历史预警折价 early_warning_eval → results/early_warning_canonical | DONE | 0 | 2026-11-02T12:07:26Z | 2026-11-02T12:13:33Z | 6min | `logs/rf_canonical_20261102/B4A.log` |
| B4A2 | B4a.2 预警折价曲线 early_warning_curve_eval → results/early_warning_curve_canonical（B4a 读数取 canonical） | DONE | 0 | 2026-11-02T12:13:33Z | 2026-11-02T12:39:58Z | 26min | `logs/rf_canonical_20261102/B4A2.log` |
| B4B | B4b 剂量-反应 rescue_dose_response_eval --mode dose（原位覆盖，快照已留） | FAILED | 1 | 2026-11-02T12:39:58Z | 2026-11-02T13:10:36Z | 30min | `logs/rf_canonical_20261102/B4B.log` |
| C4 | C4/C4.3 不可约性通道消融 irreducibility_eval（原位覆盖，快照已留） | FAILED | 1 | 2026-11-02T13:10:36Z | 2026-11-02T13:58:09Z | 47min | `logs/rf_canonical_20261102/C4.log` |
| D4 | D4 zs_09 结构打分 --models logreg,rf,xgb → results/zs_rescue_struct_canonical（14/14 口径） | DONE | 0 | 2026-11-02T13:58:09Z | 2026-11-02T14:58:12Z | 60min | `logs/rf_canonical_20261102/D4.log` |
| ERA | 锚链 ERA era_matched_eval → results/era_matched_canonical（同机锚点，B4b/C4 前提） | DONE | 0 | 2026-11-02T22:30:59Z | 2026-11-02T22:32:17Z | 1min | `logs/rf_canonical_20261102/ERA.log` |
| MF | 锚链 MF multi_family_holdout_eval → results/multi_family_holdout_canonical（cited 锚点取 canonical ERA） | DONE | 0 | 2026-11-02T22:32:17Z | 2026-11-02T22:35:02Z | 2min | `logs/rf_canonical_20261102/MF.log` |
| HS | 锚链 HS head_start_eval → results/head_start_canonical（k=0 锚点取 canonical ERA） | DONE | 0 | 2026-11-02T22:45:26Z | 2026-11-02T22:50:01Z | 4min | `logs/rf_canonical_20261102/HS.log` |
| B4B2 | B4b 剂量-反应 rescue_dose_response_eval --mode dose（同机锚点链，隔离树） | DONE | 0 | 2026-11-02T22:35:02Z | 2026-11-02T22:45:26Z | 10min | `logs/rf_canonical_20261102/B4B2.log` |
| C42 | C4/C4.3 不可约性通道消融 irreducibility_eval → results/irreducibility_canonical（--stored-delta/--hs-curves 取同机 canonical） | DONE | 0 | 2026-11-02T22:50:01Z | 2026-11-02T23:28:43Z | 38min | `logs/rf_canonical_20261102/C42.log` |

## 产物目录状态（4070 侧）

| 目录 | 文件数 | 说明 |
|---|---|---|
| results/gated_routing_v2_canonical | 14 | 已产出（步骤 DONE 后才可信） |
| results/gated_routing_v3_canonical | 14 | 已产出（步骤 DONE 后才可信） |
| results/early_warning_canonical | 16 | 已产出（步骤 DONE 后才可信） |
| results/early_warning_curve_canonical | 22 | 已产出（步骤 DONE 后才可信） |
| results/zs_rescue_struct_canonical | 9 | 已产出（步骤 DONE 后才可信） |
| results/era_matched_canonical | 14 | 已产出（步骤 DONE 后才可信） |
| results/multi_family_holdout_canonical | 14 | 已产出（步骤 DONE 后才可信） |
| results/head_start_canonical | 14 | 已产出（步骤 DONE 后才可信） |
| results/rescue_dose_response_canonical | 18 | 已产出（步骤 DONE 后才可信） |
| results/irreducibility_canonical | 20 | 已产出（步骤 DONE 后才可信） |
| results/rescue_dose_response | 24 | **m4 镜像，lane C 不写它**；canonical 走 results/rescue_dose_response_canonical（快照留 ~/rf_canonical_snapshots/20261102） |
| results/irreducibility | 20 | **m4 镜像，lane C 不写它**；canonical 走 results/irreducibility_canonical（快照留 ~/rf_canonical_snapshots/20261102） |

## 最近事件
- [2026-11-02T22:45:26Z] lane=C END B4B2 rc=0
- [2026-11-02T22:45:26Z] lane=C START HS :: 锚链 HS head_start_eval → results/head_start_canonical（k=0 锚点取 canonical ERA）
- [2026-11-02T22:50:01Z] lane=C END HS rc=0
- [2026-11-02T22:50:01Z] lane=C START C42 :: C4/C4.3 不可约性通道消融 irreducibility_eval → results/irreducibility_canonical（--stored-delta/--hs-curves 取同机 canonical）
- [2026-11-02T23:28:43Z] lane=C END C42 rc=0
- [2026-11-02T23:28:43Z] lane C FINISHED
