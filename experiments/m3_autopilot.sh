#!/usr/bin/env bash
# m3max 本地自动驾驶 v2：tier4 双工队列（ft_worker2.sh）无人值守守卫。
# 职责：保 caffeinate / worker2 死亡按 marker 续跑 / FAIL 留证不自动重跑 /
#       ALL DONE 自动终收（paired-delta → 五档总表 + LOG → .venv-ci 双层门 → git push）。
# 状态目录 logs/autopilot/；全程记 logs/autopilot.log。只应在 m3 上跑。
#
# 单实例：logs/autopilot/autopilot.lock（flock -n 优先；无 flock 走原子 mkdir +
# owner pid，死 owner 的 stale lock 抢占）。autopilot 与 worker2 不同锁——
# autopilot 负责拉起 worker2；worker2 与 ft_queue_m3.sh 共用它们自己的锁。
#
# 增量日志窗口：FAIL 与 ALL DONE 判定共用同一窗口（本 autopilot 启动后 driver log
# 新增的行）。旧 ALL DONE（窗口之前）绝不触发终收；本轮窗口见到 ALL DONE 后落
# STATE/ALL_DONE_SEEN 闩锁，harvest 失败下一轮重试（闩锁 + HARVEST_DONE 保证幂等）。
#
# FAIL 恢复（显式人工操作，绝不自动执行）：
#   1) 看 logs/ft_worker2_driver.log 与 logs/ft_queue_<job>.log 定位失败任务；
#   2) 修复后删除该任务 done marker（若有）与 0 字节残留产物；
#   3) rm -f logs/ft_worker2_FAIL logs/autopilot/FAIL_FLAG（显式清除旗标）；
#   4) 重新启动本脚本（按 done marker 续跑，绝不自动清旗标/删 marker）。
#
# 终收 fail-closed：五档 delta CSV（results/ft_paired_delta/paired_delta_*.csv）
# 缺任一档即非零退出——不写“缺数据”的终版总表、不 prepend LOG、不 commit/push。
# LOG 条目模板含 commit 字段（pending (base <hash>)），prepend 插在顶部 H1/约定块
# 之后的第一个 `## ` 条目之前（不埋 H1）。
#
# Config (env):
#   PYTHON                         解释器（默认 ~/miniforge3/envs/amr/bin/python）
#   AMR_LOCK_MODE                  auto|flock|mkdir（默认 auto；macOS 无 flock 走 mkdir）
#   M3_AUTOPILOT_SUPERVISE         1=托管 caffeinate/worker2（默认）；0=只跑判定/终收
#   M3_AUTOPILOT_MAX_LOOPS         >0 跑满 N 轮后退出（冒烟/测试用；默认 0=永远）
#   M3_AUTOPILOT_TICK_SLEEP        每轮间隔秒（默认 600）
#   M3_AUTOPILOT_WORKER_CONFIRM_SLEEP  worker2 死亡确认等待秒（默认 120）
#   M3_AUTOPILOT_DRIVER_POS        扫描窗口起点行号（默认=启动时 driver log 行数；
#                                  显式传 0 = 重扫全历史）
#   M3_AUTOPILOT_DRIVER_LOG        driver log（默认 logs/ft_worker2_driver.log）
#   M3_AUTOPILOT_STATE             状态目录（默认 logs/autopilot）
#
# Usage: bash experiments/m3_autopilot.sh   （-h/--help 打印帮助与 FAIL 恢复路径）
set -u
cd "$(dirname "$0")/.."

usage() {
  cat <<'USAGE'
m3_autopilot.sh — m3max tier4 双工队列无人值守守卫（单实例）

  bash experiments/m3_autopilot.sh        启动（nohup 略）
  bash experiments/m3_autopilot.sh -h     本帮助

FAIL 恢复（显式人工操作，绝不自动执行）：
  1) 看 logs/ft_worker2_driver.log 与 logs/ft_queue_<job>.log 定位失败任务；
  2) 修复后删除该任务 done marker（若有）与 0 字节残留产物；
  3) rm -f logs/ft_worker2_FAIL logs/autopilot/FAIL_FLAG（显式清除旗标）；
  4) 重新启动本脚本（按 done marker 续跑，绝不自动清旗标/删 marker）。

行为要点：
  - FAIL 留证不自动重跑；ALL DONE 才自动终收（paired-delta → 五档总表 + LOG
    → .venv-ci 双层门 → git push）。
  - FAIL 与 ALL DONE 判定共用同一增量日志窗口；旧 ALL DONE 不触发终收。
  - 五档 delta CSV 缺任一档 → 终收非零退出，不写终版总表、不入库。

Config (env): PYTHON, AMR_LOCK_MODE, M3_AUTOPILOT_SUPERVISE,
M3_AUTOPILOT_MAX_LOOPS, M3_AUTOPILOT_TICK_SLEEP,
M3_AUTOPILOT_WORKER_CONFIRM_SLEEP, M3_AUTOPILOT_DRIVER_POS,
M3_AUTOPILOT_DRIVER_LOG, M3_AUTOPILOT_STATE —— 详见脚本头部注释。
USAGE
}
case "${1:-}" in
  "") ;;
  -h|--help) usage; exit 0 ;;
  *) echo "m3_autopilot.sh: unknown argument '$1' (try --help)" >&2; exit 2 ;;
esac

PY="${PYTHON:-$HOME/miniforge3/envs/amr/bin/python}"
DRIVER_LOG="${M3_AUTOPILOT_DRIVER_LOG:-logs/ft_worker2_driver.log}"
STATE="${M3_AUTOPILOT_STATE:-logs/autopilot}"
TICK_SLEEP="${M3_AUTOPILOT_TICK_SLEEP:-600}"
CONFIRM_SLEEP="${M3_AUTOPILOT_WORKER_CONFIRM_SLEEP:-120}"
MAX_LOOPS="${M3_AUTOPILOT_MAX_LOOPS:-0}"
SUPERVISE="${M3_AUTOPILOT_SUPERVISE:-1}"
mkdir -p "$STATE"
exec >> logs/autopilot.log 2>&1
echo "[autopilot-v2] $(date '+%F %T') started (pid $$)"

# ---- single-instance lock (flock -n; atomic mkdir + pid fallback w/o flock) --
# mkdir fallback records the owner pid and steals the lock when that owner is
# dead (crash left a stale lock dir behind). AMR_LOCK_MODE pins the backend.
LOCK_MODE="${AMR_LOCK_MODE:-auto}"
LOCK="$STATE/autopilot.lock"
acquire_lock() {
  local mode="$LOCK_MODE" owner
  if [ "$mode" = auto ]; then
    if command -v flock >/dev/null 2>&1; then mode=flock; else mode=mkdir; fi
  fi
  case "$mode" in
    flock)
      exec 9>"$LOCK"
      if ! flock -n 9; then
        echo "[autopilot-v2] LOCK held ($LOCK) — another autopilot is running; exit"
        return 1
      fi
      ;;
    mkdir)
      if mkdir "$LOCK.d" 2>/dev/null; then
        printf '%s\n' "$$" >"$LOCK.d/pid"
      else
        owner="$(cat "$LOCK.d/pid" 2>/dev/null)"
        if [ -n "$owner" ] && kill -0 "$owner" 2>/dev/null; then
          echo "[autopilot-v2] LOCK held ($LOCK.d, owner pid $owner alive) — another autopilot is running; exit"
          return 1
        fi
        echo "[autopilot-v2] stale lock ($LOCK.d, owner pid ${owner:-unknown} dead) — stealing"
        rm -rf "$LOCK.d"
        if ! mkdir "$LOCK.d" 2>/dev/null; then
          echo "[autopilot-v2] LOCK race lost ($LOCK.d) — another autopilot is running; exit"
          return 1
        fi
        printf '%s\n' "$$" >"$LOCK.d/pid"
      fi
      trap 'rm -rf "$LOCK.d"' EXIT
      ;;
    *)
      echo "[autopilot-v2] bad AMR_LOCK_MODE '$mode' (want auto|flock|mkdir); exit"
      return 1
      ;;
  esac
  return 0
}
acquire_lock || exit 1

# ---- driver log 扫描指针：FAIL 与 ALL DONE 共用同一增量窗口 ----
# 全历史 grep 会让任意一次历史 FAIL / 旧 ALL DONE 永久误触发（修 2026-10 终审）。
# M3_AUTOPILOT_DRIVER_POS 显式指定窗口起点（0 = 重扫全历史）。
DRIVER_POS="${M3_AUTOPILOT_DRIVER_POS:-$(wc -l < "$DRIVER_LOG" 2>/dev/null || echo 0)}"
DRIVER_POS=${DRIVER_POS// /}

loops=0
while true; do
  loops=$((loops + 1))

  # ---- 0. caffeinate 保险 ----
  if [ "$SUPERVISE" = 1 ] && ! pgrep -f "caffeinate -dims" >/dev/null 2>&1; then
    nohup caffeinate -dims >/dev/null 2>&1 &
    echo "[autopilot-v2] $(date '+%F %T') caffeinate restarted (pid $!)"
  fi

  # ---- 增量窗口（FAIL 与 ALL DONE 判定共用）----
  cur_lines=$(wc -l < "$DRIVER_LOG" 2>/dev/null || echo 0)
  cur_lines=${cur_lines// /}
  window=""
  if [ "$cur_lines" -gt "$DRIVER_POS" ]; then
    window=$(tail -n "+$((DRIVER_POS + 1))" "$DRIVER_LOG" 2>/dev/null)
  fi
  DRIVER_POS=$cur_lines

  # ---- 1. FAIL：留证，绝不自动重跑 ----
  # 判定优先看 worker2 的 FAIL 旗标文件；无旗标时只看本增量窗口新增行。
  fail_line=""
  if [ -f logs/ft_worker2_FAIL ]; then
    fail_line="(flag logs/ft_worker2_FAIL present)"
  else
    fail_line=$(printf '%s\n' "$window" | grep "\[worker2\] FAIL" | tail -1)
  fi
  if [ ! -f "$STATE/FAIL_FLAG" ] && [ -n "$fail_line" ]; then
    {
      echo "date: $(date '+%F %T')"
      echo "$fail_line"
      printf '%s\n' "$window" | grep "\[worker2\] FAIL" | tail -1
      echo "--- newest task log tail ---"
      ls -t logs/ft_queue_ftt4_*.log 2>/dev/null | head -1 | xargs tail -40 2>/dev/null
    } > "$STATE/FAIL_FLAG"
    echo "[autopilot-v2] $(date '+%F %T') FAIL detected -> $STATE/FAIL_FLAG (no auto-restart)"
  fi

  # ---- 2. ALL DONE：同一增量窗口检测 -> 闩锁；自动终收（两段式，幂等）----
  if printf '%s\n' "$window" | grep -q "\[worker2\] ALL DONE"; then
    touch "$STATE/ALL_DONE_SEEN"
  fi
  if [ -f "$STATE/HARVEST_DONE" ]; then
    echo "[autopilot-v2] $(date '+%F %T') harvest done earlier; exiting"
    exit 0
  fi
  if [ -f "$STATE/ALL_DONE_SEEN" ]; then
    # 两段式终收：HARVEST_ATTEMPTED 先记尝试（commit 成功但 push 失败时
    # 下一轮重试）；只有 git push 成功才写 HARVEST_DONE。LOG prepend 幂等：
    # 同标题条目已存在则跳过，重试不会重复 prepend / 重复 commit。
    echo "$(date '+%F %T') harvest attempt" >> "$STATE/HARVEST_ATTEMPTED"
    echo "[autopilot-v2] $(date '+%F %T') ALL DONE seen; harvesting"
    HARVEST_COMMIT="$(git rev-parse --short HEAD 2>/dev/null || true)"
    [ -n "$HARVEST_COMMIT" ] || HARVEST_COMMIT="unknown"
    export HARVEST_COMMIT
    if "$PY" scripts/24_ft_paired_delta.py --family ft_tier1 \
       && "$PY" scripts/24_ft_paired_delta.py --family ft_tier4 \
       && "$PY" - <<'EOF'
import os
import sys
from pathlib import Path

import pandas as pd

REPO = Path(".").resolve()
tiers = {
    "tier1_frozen600m_head": "ft_tier1",
    "tier2_lora600m (ft01)": "ft01",
    "tier3_fullft300m (ft02)": "ft02",
    "tier4_fullft600m": "ft_tier4",
    "tier5_multitask (ft03)": "ft03",
}
REQUIRED_COLS = ["status", "species", "drug", "auroc_ft", "auroc_presence",
                 "delta_auroc", "delta_ci_lo", "delta_ci_hi"]

# fail-closed：缺任一档 delta CSV（或空/不可读/列缺失）即非零退出——绝不写
# “缺数据”的终版五档总表，也不 prepend LOG、不 commit/push。
problems = []
frames = {}
for tier, fam in tiers.items():
    csv = REPO / f"results/ft_paired_delta/paired_delta_{fam}_vs_presence.csv"
    if not csv.exists() or csv.stat().st_size == 0:
        problems.append(f"{tier}: missing/empty {csv}")
        continue
    try:
        df = pd.read_csv(csv)
    except Exception as exc:
        problems.append(f"{tier}: unreadable {csv} ({exc})")
        continue
    lack = sorted(set(REQUIRED_COLS) - set(df.columns))
    if lack:
        problems.append(f"{tier}: {csv} lacks columns {lack}")
        continue
    frames[tier] = df
if problems:
    for p in problems:
        print(f"[harvest] {p}", file=sys.stderr)
    print("[harvest] tier delta incomplete — refusing FINAL harvest "
          "(no summary, no LOG prepend)", file=sys.stderr)
    raise SystemExit(1)

header = [
    "# G4 微调经济学五档总表（终版）", "",
    "口径：presence 基线在 ft 测试人群重拟合，grouped paired bootstrap "
    "B=10,000，ΔCI_lo>0 为严格翻盘；每格取 presence 三模型中最优行。", "",
]
lines = list(header)
total_cells, total_wins = 0, 0
tier_stats = []
for tier, fam in tiers.items():
    df = frames[tier]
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
commit = os.environ.get("HARVEST_COMMIT", "unknown")
TITLE = "G4 五档收官（m3max 自动驾驶终收，双工队列）"
entry = (
    f"## {today:%Y-%m-%d} · {TITLE}\n\n"
    "- **问题**：微调经济学五档最终判定（tier4 由 m3max 双工队列产出）。\n"
    f"- **Headline**：五档合计严格翻盘 **{total_wins}/{total_cells}** 格\n"
    "  （ΔCI_lo>0 口径，presence 重拟合 + grouped paired bootstrap B=10,000）。\n"
    f"- 分档：{'；'.join(tier_stats)}（翻盘/格数）。\n"
    "- 配套：五档总表 `experiments/g4_tiers_summary.md` 终版；逐格明细\n"
    "  `results/ft_paired_delta/paired_delta_*_vs_presence.csv`。\n"
    f"- **commit**：pending (base {commit})\n"
    "- **产出机器署名**：tier4 m3max（双工 + autopilot 终收）。\n"
)
log = REPO / "experiments/LOG.md"
log_text = log.read_text()
if TITLE in log_text:
    print("[harvest] LOG entry already present (same title); prepend skipped")
else:
    # prepend 但不埋 H1：顶部 H1 + 维护约定块保持原位，新条目插到第一个
    # `## ` 条目之前（LOG.md Newest first）。
    log_lines = log_text.splitlines(keepends=True)
    idx = next((i for i, ln in enumerate(log_lines) if ln.startswith("## ")),
               len(log_lines))
    log_lines[idx:idx] = [entry, "\n"]
    log.write_text("".join(log_lines))
    print("[harvest] summary + LOG updated (entry after header block, H1 intact)")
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
  if [ "$SUPERVISE" = 1 ] && [ ! -f "$STATE/FAIL_FLAG" ] && [ ! -f "$STATE/HARVEST_DONE" ] \
     && [ ! -f "$STATE/ALL_DONE_SEEN" ] \
     && ! pgrep -f "ft_worker2.sh" >/dev/null 2>&1; then
    sleep "$CONFIRM_SLEEP"
    if ! pgrep -f "ft_worker2.sh" >/dev/null 2>&1; then
      echo "[autopilot-v2] $(date '+%F %T') worker2 gone; relaunching (marker resume)"
      nohup bash experiments/ft_worker2.sh > logs/ft_worker2_out.log 2>&1 &
      sleep 30
    fi
  fi

  if [ "$MAX_LOOPS" -gt 0 ] && [ "$loops" -ge "$MAX_LOOPS" ]; then
    echo "[autopilot-v2] $(date '+%F %T') max loops reached ($MAX_LOOPS); exiting"
    exit 0
  fi
  sleep "$TICK_SLEEP"
done
