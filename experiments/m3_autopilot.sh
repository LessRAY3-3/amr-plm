#!/usr/bin/env bash
# m3max 本地自动驾驶：tier4 队列无人值守守卫（不依赖 m4）。
# 职责：保 caffeinate / 驱动死亡按 marker 续跑 / FAIL 留证不自动重跑 /
#       ALL DONE 自动终收（paired-delta → 总表 + LOG → git push）。
# 状态目录 logs/autopilot/；全程记 logs/autopilot.log。只应在 m3 上跑。
set -u
cd "$(dirname "$0")/.."

PY=~/miniforge3/envs/amr/bin/python
DRIVER_LOG=logs/ft_queue_m3_driver.log
STATE=logs/autopilot
mkdir -p "$STATE"
exec >> logs/autopilot.log 2>&1
echo "[autopilot] $(date '+%F %T') started (pid $$)"

while true; do
  # ---- 0. caffeinate 保险 ----
  if ! pgrep -f "caffeinate -dims" >/dev/null 2>&1; then
    nohup caffeinate -dims >/dev/null 2>&1 &
    echo "[autopilot] $(date '+%F %T') caffeinate restarted (pid $!)"
  fi

  # ---- 1. FAIL：留证，绝不自动重跑 ----
  if [ ! -f "$STATE/FAIL_FLAG" ] && grep -q "\[queue\] FAIL" "$DRIVER_LOG" 2>/dev/null; then
    {
      echo "date: $(date '+%F %T')"
      grep "\[queue\] FAIL" "$DRIVER_LOG" | tail -1
      echo "--- newest task log tail ---"
      ls -t logs/ft_queue_ftt*.log 2>/dev/null | head -1 | xargs tail -40 2>/dev/null
    } > "$STATE/FAIL_FLAG"
    echo "[autopilot] $(date '+%F %T') FAIL detected -> $STATE/FAIL_FLAG (no auto-restart)"
  fi

  # ---- 2. ALL DONE：自动终收（一次）----
  if [ -f "$STATE/HARVEST_DONE" ]; then
    echo "[autopilot] $(date '+%F %T') harvest done earlier; exiting"
    exit 0
  fi
  if grep -q "\[queue\] ALL DONE" "$DRIVER_LOG" 2>/dev/null; then
    echo "[autopilot] $(date '+%F %T') ALL DONE detected; harvesting"
    if "$PY" scripts/24_ft_paired_delta.py --family ft_tier1 \
       && "$PY" scripts/24_ft_paired_delta.py --family ft_tier4; then
      "$PY" - <<'EOF'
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
entry = (
    f"## {today:%Y-%m-%d} · G4 五档收官（m3max 自动驾驶终收）\n\n"
    "- **问题**：微调经济学五档（tier1 frozen-600M+head / tier2 LoRA-600M /\n"
    "  tier3 fullFT-300M / tier4 fullFT-600M / tier5 多任务序数头）最终判定。\n"
    f"- **Headline**：五档合计严格翻盘 **{total_wins}/{total_cells}** 格\n"
    "  （ΔCI_lo>0 口径，presence 重拟合 + grouped paired bootstrap B=10,000）。\n"
    "  tier4（fullFT-600M，m3max MPS + torch.compile）为最高档收官。\n"
    f"- 分档：{'；'.join(tier_stats)}（翻盘/格数）。\n"
    "- 配套：五档总表 `experiments/g4_tiers_summary.md` 终版；逐格明细\n"
    "  `results/ft_paired_delta/paired_delta_*_vs_presence.csv`。\n"
    "- **产出机器署名**：tier4 m3max（自动驾驶终收）；其余历史条目见前。\n"
)
log = REPO / "experiments/LOG.md"
log.write_text(entry + "\n" + log.read_text())
print("[harvest] summary + LOG updated")
EOF
      git add experiments/g4_tiers_summary.md experiments/LOG.md
      git commit -m "docs: G4 five-tier FINAL table (m3max autopilot harvest)" \
        && git push && touch "$STATE/HARVEST_DONE" \
        && echo "[autopilot] $(date '+%F %T') harvest pushed; done"
    else
      echo "[autopilot] $(date '+%F %T') paired-delta failed; will retry next round"
    fi
  fi

  # ---- 3. 驱动死亡且无 FAIL/未完 → marker 续跑 ----
  if [ ! -f "$STATE/FAIL_FLAG" ] && [ ! -f "$STATE/HARVEST_DONE" ] \
     && ! pgrep -f "ft_queue_m3.sh" >/dev/null 2>&1 \
     && ! grep -q "\[queue\] ALL DONE" "$DRIVER_LOG" 2>/dev/null; then
    # 确认不是任务间隙的瞬间：等一轮再确认
    sleep 120
    if ! pgrep -f "ft_queue_m3.sh" >/dev/null 2>&1; then
      echo "[autopilot] $(date '+%F %T') driver gone; relaunching (marker resume)"
      nohup bash experiments/ft_queue_m3.sh > "$DRIVER_LOG" 2>&1 &
      sleep 30
    fi
  fi

  sleep 600
done
