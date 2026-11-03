# LoRA-6B stretch 档 — 终止记录（2026-11-04）

## 决策

用户（m4air 编排侧）2026-11-04 拍板砍范围，终止 G4 微调五档中
LoRA-6B（stretch）档补跑；m3max 同日按序终止 watchdog → queue →
训练并确认全灭、无孤儿进程。本档为**干净终止 + 留档**，不删任何已完成产物。

## 理由（性价比不成立）

- **G4 五档门判已于 2026-10-31 验收**（tier5=multitask 口径，**不含
  LoRA-6B**）；无任何门判、结论或表格依赖此档。
- 实测节奏：单 job ~2.5 天量级（s42 wall 142,708s ≈ 39.6h，early stop@9；
  s43 跑了 ~34h 停在 epoch 7，~4.3h/epoch，距早停尚有数 epoch）。
- 15 job（5 cells × 3 seeds）完成 1 个，剩 14 个需**数周 m3 独占机时**；
  m3 需释放给后续任务（H 线，如 ProSST 折叠等）。

## 完成度：1/15 done + 1 partial

5 cells = K. pneumoniae meropenem / K. pneumoniae piperacillin-tazobactam /
E. coli aztreonam / E. coli ceftazidime / K. pneumoniae ertapenem；
seeds = 42/43/44；outer fold = random；driver =
`scripts/ft_01_lora_esmc600m.py --model esmc-6b`（tier 2 同驱动）。

| job | 状态 | 数字 |
|---|---|---|
| Kp × meropenem s42 | **done**（done marker + 非空产物，queue 契约完整通过） | early stop@epoch 9（5 epochs no improvement），best valid AUROC **0.9489@4**，test AUROC 0.9649 |
| Kp × meropenem s43 | **partial，epoch 7 处终止**（无 done marker；脚本只在 job 完成时落盘，故无 s43 results 目录与 ckpt——进度证据仅在其 append-only 任务日志） | best valid 0.9437@4（至 epoch 7：0.9411） |
| 其余 13 job（含 Kp×mero 的 s44 与其余 4 cells 全部 seeds） | 未启动 | — |

## 留档清单（均保持原样、不删）

- `logs/ft_lora6b_done/ftl6b_klebsiella-pneumoniae-meropenem_s42.done`
- `results/ft_lora6b/klebsiella-pneumoniae-meropenem/s42/`
  （metrics_random.csv / preds_random.csv / provenance_random.json）
- `models/ft_lora6b/klebsiella-pneumoniae-meropenem/seed42/` +
  `seed42_head.pt` + `seed42_meta.json`
- `logs/ft_lora6b_ftl6b_klebsiella-pneumoniae-meropenem_s42.log`（含 START/END 横幅）
- `logs/ft_lora6b_ftl6b_klebsiella-pneumoniae-meropenem_s43.log`（**s43 半成品
  进度证据：epoch 0–7，best 0.9437@4**，保留标注、不删不续）
- `logs/ft_lora6b_launch.log` / `logs/ft_lora6b_driver.log` /
  `logs/ft_lora6b_watchdog.log`（队列与看门狗运行轨迹）

## 使用限制（fail-closed）

**s42 单 seed 结果（valid 0.9489 / test 0.9649）仅作留档，不作任何统计
推断**——1 seed 不构成 3-seed 契约（主结果必须 3-seed mean±std + paired
bootstrap B=10,000 95% CI）。s43 partial 不作任何引用。本档数字不得进入
tier 表、五档 delta、TOST 或任何门判口径；methodology 五档行按
"LoRA-6B stretch 档：2026-11-04 决策终止"注记。

## 重启方法（若未来决定补跑）

marker 契约幂等：done marker **且** `metrics_random.csv` 存在非空 → 重跑
自动跳过（s42 不会被重训）；s43 无 marker，从头重跑。m3 上直接启动：

```bash
cd ~/amr-plm && nohup bash experiments/ft_queue_m3_lora6b.sh \
  > logs/ft_lora6b_launch.log 2>&1 &
nohup bash experiments/ft_lora6b_watchdog.sh > /dev/null 2>&1 &
```

（watchdog 每 1800s 检查、队列死亡即重启，直至 launch log 出现 ALL DONE
自行退出。终止时反向操作：先杀 watchdog，再杀 queue，最后杀训练，防止
看门狗把队列拉活。）

署名：m4air 决策 / m3max 执行 · 2026-11-04
