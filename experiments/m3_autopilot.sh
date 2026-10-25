#!/usr/bin/env bash
# m3max 本地自动驾驶 v2：tier4 双工队列（ft_worker2.sh）无人值守守卫。
# 职责：保 caffeinate / worker2 死亡按 marker 续跑 / FAIL 留证不自动重跑 /
#       ALL DONE 自动终收（paired-delta → 五档总表 + LOG → .venv-ci 双层门 → git push）。
# 状态目录 logs/autopilot/；全程记 logs/autopilot.log。只应在 m3 上跑。
set -u
cd "$(dirname "$0")/.."

PY=~/miniforge3/envs/amr/bin/python
DRIVER_LOG=logs/ft_worker2_driver.log
STATE=logs/autopilot
mkdir -p "$STATE"
exec >> logs/autopilot.log 2>&1
echo "[autopilot-v2] $(date '+%F %T') started (pid $$)"

# driver log 扫描指针：FAIL 判定只看本轮（autopilot 启动后）新增的行。
# 全历史 grep 会让任意一次历史 FAIL 永久误触发（修 2026-10 终审）。
DRIVER_POS=$(wc -l < "$DRIVER_LOG" 2>/dev/null || echo 0)
DRIVER_POS=${DRIVER_POS// /}

while true; do
  # ---- 0. caffeinate 保险 ----
  if ! pgrep -f "caffeinate -dims" >/dev/null 2>&1; then
    nohup caffeinate -dims >/dev/null 2>&1 &
    echo "[autopilot-v2] $(date '+%F %T') caffeinate restarted (pid $!)"
  fi

  # ---- 1. FAIL：留证，绝不自动重跑 ----
  # 判定优先看 worker2 的 FAIL 旗标文件；无旗标时只扫本轮 driver log 尾部
  # 新增行（不 grep 全历史，避免一次历史 FAIL 永久误触发）。
  cur_lines=$(wc -l < "$DRIVER_LOG" 2>/dev/null || echo 0)
  cur_lines=${cur_lines// /}
  fail_line=""
  if [ -f logs/ft_worker2_FAIL ]; then
    fail_line="(flag logs/ft_worker2_FAIL present)"
  elif [ "$cur_lines" -gt "$DRIVER_POS" ]; then
    fail_line=$(tail -n "+$((DRIVER_POS + 1))" "$DRIVER_LOG" 2>/dev/null \
                | grep "\[worker2\] FAIL" | tail -1)
  fi
  DRIVER_POS=$cur_lines
  if [ ! -f "$STATE/FAIL_FLAG" ] && [ -n "$fail_line" ]; then
    {
      echo "date: $(date '+%F %T')"
      echo "$fail_line"
      grep "\[worker2\] FAIL" "$DRIVER_LOG" 2>/dev/null | tail -1
      echo "--- newest task log tail ---"
      ls -t logs/ft_queue_ftt4_*.log 2>/dev/null | head -1 | xargs tail -40 2>/dev/null
    } > "$STATE/FAIL_FLAG"
    echo "[autopilot-v2] $(date '+%F %T') FAIL detected -> $STATE/FAIL_FLAG (no auto-restart)"
  fi

  # ---- 2. ALL DONE：自动终收（两段式，幂等）----
  if [ -f "$STATE/HARVEST_DONE" ]; then
    echo "[autopilot-v2] $(date '+%F %T') harvest done earlier; exiting"
    exit 0
  fi
  if grep -q "\[worker2\] ALL DONE" "$DRIVER_LOG" 2>/dev/null; then
    # 两段式终收：HARVEST_ATTEMPTED 先记尝试（commit 成功但 push 失败时
    # 下一轮重试）；只有 git push 成功才写 HARVEST_DONE。LOG prepend 幂等：
    # 同标题条目已存在则跳过，重试不会重复 prepend / 重复 commit。
    echo "$(date '+%F %T') harvest attempt" >> "$STATE/HARVEST_ATTEMPTED"
    echo "[autopilot-v2] $(date '+%F %T') ALL DONE detected; harvesting"
    if "$PY" scripts/24_ft_paired_delta.py --family ft_tier1 \
       && "$PY" scripts/24_ft_paired_delta.py --family ft_tier4 \
       && "$PY" - <<'EOF'
import pandas as pd
from pathlib import Path

REPO = Path(".").resolve()
tiers = {
    "tier1_frozen600m_head": "ft_tier1",
    "tier2_lora600m (ft01)": "ft01",
    "tier3_fullft300m (ft02)": "ft02",
    "tier4_fullft600m": "ft_tier4",
    "tier5_multitask (ft03)": "ft03",
}
header = [
    "# G4 微调经济学五档总表（终版）", "",
    "口径：presence 基线在 ft 测试人群重拟合，grouped paired bootstrap "
    "B=10,000，ΔCI_lo>0 为严格翻盘；每格取 presence 三模型中最优行。", "",
]
lines = list(header)
total_cells, total_wins = 0, 0
tier_stats = []
for tier, fam in tiers.items():
    csv = REPO / f"results/ft_paired_delta/paired_delta_{fam}_vs_presence.csv"
    if not csv.exists():
        lines += [f"## {tier}", "", "（缺数据）", ""]
        continue
    df = pd.read_csv(csv)
    ok = df[df.status == "OK"]
    best = ok.loc[ok.groupby(["species", "drug"]).auroc_presence.idxmax()]
    wins = 0
    lines += [f"## {tier}", "",
              "| 格 | ft AUROC | presence | Δ | CI_lo | CI_hi | 判定 |",
              "|---|---|---|---|---|---|---|"]
    for r in best.itertuples(index=False):
        verdict = ("翻盘" if r.delta_ci_lo > 0
                   else "显著劣于基线" if r.delta_ci_hi < 0 else "无显著差异/负")
        wins += int(r.delta_ci_lo > 0)
        cell = f"{r.species} {r.drug}"
        lines.append(f"| {cell} | {r.auroc_ft:.4f} | {r.auroc_presence:.4f} "
                     f"| {r.delta_auroc:+.4f} | {r.delta_ci_lo:+.4f} "
                     f"| {r.delta_ci_hi:+.4f} | {verdict} |")
    n = len(best)
    total_cells += n
    total_wins += wins
    tier_stats.append(f"{tier} {wins}/{n}")
    lines += ["", f"**{tier}：{wins}/{n} 翻盘**", ""]
lines += ["", f"# 五档合计：{total_wins}/{total_cells} 翻盘", ""]
(REPO / "experiments/g4_tiers_summary.md").write_text("\n".join(lines) + "\n")

today = pd.Timestamp.now()
TITLE = "G4 五档收官（m3max 自动驾驶终收，双工队列）"
entry = (
    f"## {today:%Y-%m-%d} · {TITLE}\n\n"
    "- **问题**：微调经济学五档最终判定（tier4 由 m3max 双工队列产出）。\n"
    f"- **Headline**：五档合计严格翻盘 **{total_wins}/{total_cells}** 格\n"
    "  （ΔCI_lo>0 口径，presence 重拟合 + grouped paired bootstrap B=10,000）。\n"
    f"- 分档：{'；'.join(tier_stats)}（翻盘/格数）。\n"
    "- 配套：五档总表 `experiments/g4_tiers_summary.md` 终版；逐格明细\n"
    "  `results/ft_paired_delta/paired_delta_*_vs_presence.csv`。\n"
    "- **产出机器署名**：tier4 m3max（双工 + autopilot 终收）。\n"
)
log = REPO / "experiments/LOG.md"
log_text = log.read_text()
if TITLE in log_text:
    print("[harvest] LOG entry already present (same title); prepend skipped")
else:
    log.write_text(entry + "\n" + log_text)
    print("[harvest] summary + LOG updated")
EOF
    then
      commit_ok=1
      git add experiments/g4_tiers_summary.md experiments/LOG.md
      if git diff --cached --quiet; then
        echo "[autopilot-v2] $(date '+%F %T') harvest: nothing new to commit (retrying push only)"
      elif ! git commit -m "docs: G4 five-tier FINAL table (m3max dual-worker autopilot harvest)"; then
        commit_ok=0
        echo "[autopilot-v2] $(date '+%F %T') harvest commit failed; will retry next round"
      fi
      if [ "$commit_ok" -eq 1 ]; then
        # 自动 push 前 .venv-ci 双层门（ruff + pytest -m "not slow"）：
        # 任一层红即跳过 push 并记日志（$STATE/push_gate.log），下一轮重试
        # （不写 HARVEST_DONE）。
        gate_ok=1
        echo "==== push gate $(date '+%F %T') ====" >> "$STATE/push_gate.log"
        if ! .venv-ci/bin/ruff check scripts experiments tests \
             >> "$STATE/push_gate.log" 2>&1; then
          gate_ok=0
          echo "[autopilot-v2] $(date '+%F %T') push gate ruff FAILED -> push skipped (see $STATE/push_gate.log)"
        elif ! .venv-ci/bin/pytest -q -m "not slow" \
             >> "$STATE/push_gate.log" 2>&1; then
          gate_ok=0
          echo "[autopilot-v2] $(date '+%F %T') push gate pytest FAILED -> push skipped (see $STATE/push_gate.log)"
        fi
        if [ "$gate_ok" -eq 0 ]; then
          echo "[autopilot-v2] $(date '+%F %T') harvest kept local; gate retry next round"
        elif git push; then
          touch "$STATE/HARVEST_DONE"
          echo "[autopilot-v2] $(date '+%F %T') harvest pushed; done"
        else
          echo "[autopilot-v2] $(date '+%F %T') harvest push failed; will retry next round (LOG prepend idempotent)"
        fi
      fi
    else
      echo "[autopilot-v2] $(date '+%F %T') paired-delta/summary failed; will retry next round"
    fi
  fi

  # ---- 3. worker2 死亡且无 FAIL/未完 → marker 续跑 ----
  if [ ! -f "$STATE/FAIL_FLAG" ] && [ ! -f "$STATE/HARVEST_DONE" ] \
     && ! pgrep -f "ft_worker2.sh" >/dev/null 2>&1 \
     && ! grep -q "\[worker2\] ALL DONE" "$DRIVER_LOG" 2>/dev/null; then
    sleep 120
    if ! pgrep -f "ft_worker2.sh" >/dev/null 2>&1; then
      echo "[autopilot-v2] $(date '+%F %T') worker2 gone; relaunching (marker resume)"
      nohup bash experiments/ft_worker2.sh > logs/ft_worker2_out.log 2>&1 &
      sleep 30
    fi
  fi

  sleep 600
done
