#!/usr/bin/env bash
# m3max tier4 双工队列（2 workers 并发，marker resume，fail-stop）。
# 由 2026-10-20 双工 A/B 测试催生：2 并发吞吐 = 3.0 epoch/h vs 串行 2.14（1.4x）。
# 与 ft_queue_m3.sh 的差异：Phase B 任务两两并发；其余语义（marker/FAIL/merge）不变。
#
# 互斥：与 ft_queue_m3.sh 共用 logs/ft_queue_m3.lock（串行队列与双工队列是同一
# producer 的两种调度形态，绝不同时跑）。flock -n 优先；无 flock（macOS）走
# 原子 mkdir + owner pid，死 owner 的 stale lock 会被抢占而不是永久卡死。
#
# done marker 契约：仅当 <out-dir>/metrics_random.csv 非空才 touch；skip 前复验
# 产物，缺失/0 字节按 stale marker 重跑（见 run_one）。
#
# FAIL 恢复（显式人工操作，绝不自动执行）：
#   1) 看 logs/ft_worker2_driver.log 与 logs/ft_queue_<job>.log 定位失败任务；
#   2) 修复后删除该任务 done marker（若有）与 0 字节残留产物；
#   3) rm -f logs/ft_worker2_FAIL logs/autopilot/FAIL_FLAG（显式清除旗标）；
#   4) 重新启动本脚本或 m3_autopilot.sh（按 done marker 续跑）。
# FAIL 旗标存在时本脚本拒绝启动——恢复必须由人显式清旗标。
#
# Config (env): PYTHON=interpreter; AMR_LOCK_MODE=auto|flock|mkdir;
#   MAX_WORKERS (default 2); CONDA_DEFAULT_ENV already set -> skip conda.
set -uo pipefail
cd "$(dirname "$0")/.."

if [[ -z "${CONDA_DEFAULT_ENV:-}" ]]; then
  # shellcheck disable=SC1091
  source ~/miniforge3/etc/profile.d/conda.sh && conda activate amr
fi
PY="${PYTHON:-python}"
EXCL="data/processed/study_b_d179y_exclusion.csv"
LOGDIR="logs"
MARKDIR="$LOGDIR/ft_queue_m3_done"   # shared with ft_queue_m3.sh
DRIVER_LOG="$LOGDIR/ft_worker2_driver.log"
mkdir -p "$LOGDIR" "$MARKDIR"
MAX_WORKERS="${MAX_WORKERS:-2}"
ARTIFACT_NAME="metrics_random.csv"

# ---- single-instance lock — SHARED with ft_queue_m3.sh ----
# flock -n when available; atomic mkdir + owner-pid fallback w/o flock; a dead
# owner's stale lock is stolen. AMR_LOCK_MODE pins the backend.
LOCK_MODE="${AMR_LOCK_MODE:-auto}"
LOCK="$LOGDIR/ft_queue_m3.lock"
acquire_lock() {
  local mode="$LOCK_MODE" owner
  if [ "$mode" = auto ]; then
    if command -v flock >/dev/null 2>&1; then mode=flock; else mode=mkdir; fi
  fi
  case "$mode" in
    flock)
      exec 9>"$LOCK"
      if ! flock -n 9; then
        echo "[worker2] LOCK held ($LOCK) — another driver is running; exit" | tee -a "$DRIVER_LOG"
        return 1
      fi
      ;;
    mkdir)
      if mkdir "$LOCK.d" 2>/dev/null; then
        printf '%s\n' "$$" >"$LOCK.d/pid"
      else
        owner="$(cat "$LOCK.d/pid" 2>/dev/null)"
        if [ -n "$owner" ] && kill -0 "$owner" 2>/dev/null; then
          echo "[worker2] LOCK held ($LOCK.d, owner pid $owner alive) — another driver is running; exit" | tee -a "$DRIVER_LOG"
          return 1
        fi
        echo "[worker2] stale lock ($LOCK.d, owner pid ${owner:-unknown} dead) — stealing" | tee -a "$DRIVER_LOG"
        rm -rf "$LOCK.d"
        if ! mkdir "$LOCK.d" 2>/dev/null; then
          echo "[worker2] LOCK race lost ($LOCK.d) — another driver is running; exit" | tee -a "$DRIVER_LOG"
          return 1
        fi
        printf '%s\n' "$$" >"$LOCK.d/pid"
      fi
      trap 'rm -rf "$LOCK.d"' EXIT
      ;;
    *)
      echo "[worker2] bad AMR_LOCK_MODE '$mode' (want auto|flock|mkdir); exit" | tee -a "$DRIVER_LOG"
      return 1
      ;;
  esac
  return 0
}
acquire_lock || exit 1

# ---- FAIL 恢复必须显式：旗标在，拒绝启动（绝不自动清旗标）----
if [ -f "$LOGDIR/ft_worker2_FAIL" ]; then
  echo "[worker2] FAIL flag present ($LOGDIR/ft_worker2_FAIL) — refusing to start; recovery is explicit/manual (see script header): fix the failed job, clear flags by hand, rerun" | tee -a "$DRIVER_LOG"
  exit 1
fi

FT01_CELLS=(
  "Klebsiella pneumoniae|meropenem"
  "Klebsiella pneumoniae|piperacillin/tazobactam"
  "Escherichia coli|aztreonam"
  "Escherichia coli|ceftazidime"
  "Klebsiella pneumoniae|ertapenem"
)

slugify() { "$PY" -c 'import re,sys;print(re.sub(r"[^a-z0-9]+","-",(sys.argv[1]+"-"+sys.argv[2]).lower()).strip("-"))' "$1" "$2"; }

job_cmd() {  # name -> command array via echo (bash indirection kept simple)
  local name="$1"
  local slug="${name#ftt4_}"; slug="${slug%_s*}"
  local seed="${name##*_s}"
  local sp dr
  case "$slug" in
    klebsiella-pneumoniae-meropenem) sp="Klebsiella pneumoniae"; dr="meropenem";;
    klebsiella-pneumoniae-piperacillin-tazobactam) sp="Klebsiella pneumoniae"; dr="piperacillin/tazobactam";;
    escherichia-coli-aztreonam) sp="Escherichia coli"; dr="aztreonam";;
    escherichia-coli-ceftazidime) sp="Escherichia coli"; dr="ceftazidime";;
    klebsiella-pneumoniae-ertapenem) sp="Klebsiella pneumoniae"; dr="ertapenem";;
    *) echo "unknown slug $slug" >> "$DRIVER_LOG"; return 1;;
  esac
  echo "scripts/ft_02_fullft_esmc300m.py --seeds $seed --species \"$sp\" --drugs \"$dr\" --exclude-alleles $EXCL --full-finetune --model esmc-600m --no-save-backbone --batch-size 16 --grad-accum 1 --compile --out-dir results/ft_tier4/$slug/s$seed"
}

run_one() {
  local name="$1"
  local cmd slug artifact prev w rc
  slug="${name#ftt4_}"; slug="${slug%_s*}"
  # (a) job_cmd 失败（slug 不在 case 表）或空命令绝不能进 eval：空命令会跑
  # `python` 秒退 rc=0，产假 done marker 且不重跑（2026-10 终审修复）。
  if ! cmd="$(job_cmd "$name")" || [ -z "$cmd" ]; then
    echo "[worker2] FAIL $name — job_cmd produced no command (slug=$slug); queue stopped" | tee -a "$DRIVER_LOG"
    touch "$LOGDIR/ft_worker2_FAIL"
    exit 1
  fi
  # (c) eval 字符串拼接安全说明 + 基础防护（输入已知安全）：
  # cmd 全部来自 job_cmd 的固定 case 表——脚本路径字面量 + 表内 species/drug
  # 字面量 + 数字 seed（for seed in 42 43 44）；name/slug 源自 FT01_CELLS
  # 常量表与 slugify，无外部输入。防护属纵深防御而非信任边界：cmd 必须命中
  # 白名单脚本前缀且不含 shell 元字符才允许 eval。
  case "$cmd" in
    scripts/ft_02_fullft_esmc300m.py\ *) ;;
    *)
      echo "[worker2] FAIL $name — cmd not on whitelist prefix; queue stopped" | tee -a "$DRIVER_LOG"
      touch "$LOGDIR/ft_worker2_FAIL"
      exit 1;;
  esac
  _meta_re='[$`;&|<>()]'
  if [[ "$cmd" =~ $_meta_re ]]; then
    echo "[worker2] FAIL $name — metacharacters in cmd; queue stopped" | tee -a "$DRIVER_LOG"
    touch "$LOGDIR/ft_worker2_FAIL"
    exit 1
  fi
  artifact=""
  prev=""
  for w in $cmd; do
    if [ "$prev" = "--out-dir" ]; then artifact="$w/$ARTIFACT_NAME"; fi
    prev="$w"
  done
  if [ -z "$artifact" ]; then
    echo "[worker2] FAIL $name — cmd has no --out-dir; cannot verify artifact; queue stopped" | tee -a "$DRIVER_LOG"
    touch "$LOGDIR/ft_worker2_FAIL"
    exit 1
  fi
  if [ -f "$MARKDIR/$name.done" ]; then
    if [ -s "$artifact" ]; then
      return 0
    fi
    # stale/lying marker: artifact missing or 0 bytes -> drop it and rerun
    echo "[worker2] STALE $name — done marker present but $artifact missing/empty; rerun" | tee -a "$DRIVER_LOG"
    rm -f "$MARKDIR/$name.done"
  fi
  echo "[worker2] START $name $(date '+%F %T')" | tee -a "$DRIVER_LOG"
  # eval 会把参数按空格重新拼接解析：PY 绝对路径可能含空格（如 ~/kimi code/…），
  # 必须显式加引号，否则路径被拆成两个词、rc=127。
  eval "\"$PY\" $cmd" > "$LOGDIR/ft_queue_$name.log" 2>&1
  rc=$?
  echo "[worker2] END $name rc=$rc $(date '+%F %T')" | tee -a "$DRIVER_LOG"
  if [ $rc -ne 0 ]; then
    echo "[worker2] FAIL $name — queue stopped; fix, then rerun this script" | tee -a "$DRIVER_LOG"
    touch "$LOGDIR/ft_worker2_FAIL"
    exit $rc
  fi
  # rc=0 but 0-byte/missing artifact is a lying driver: never touch the marker
  if [ ! -s "$artifact" ]; then
    echo "[worker2] FAIL $name — rc=0 but $artifact missing/empty; done marker NOT written; queue stopped" | tee -a "$DRIVER_LOG"
    touch "$LOGDIR/ft_worker2_FAIL"
    exit 1
  fi
  touch "$MARKDIR/$name.done"
}

# ---- build pending list (Phase B only: tier1 already done) ----
PENDING=()
for cell in "${FT01_CELLS[@]}"; do
  sp="${cell%%|*}"; dr="${cell##*|}"
  slug="$(slugify "$sp" "$dr")"
  for seed in 42 43 44; do
    PENDING+=("ftt4_${slug}_s$seed")
  done
done

echo "[worker2] $(date '+%F %T') pending=${#PENDING[@]} max_workers=$MAX_WORKERS" | tee -a "$DRIVER_LOG"

for name in "${PENDING[@]}"; do
  # (b) 每次拉新任务前查 FAIL 旗标：旧逻辑只在等并发槽时查，FAIL 后低并发
  # （jobs < MAX_WORKERS）会继续拉新任务（2026-10 终审修复）。
  [ -f "$LOGDIR/ft_worker2_FAIL" ] && { wait; exit 1; }
  while [ "$(jobs -rp | wc -l)" -ge "$MAX_WORKERS" ]; do
    if ! wait -n 2>/dev/null; then
      # bash < 4.3 无 wait -n（macOS /bin/bash 是 3.2）：礼貌轮询而非忙等烧 CPU
      sleep 0.2
    fi
    [ -f "$LOGDIR/ft_worker2_FAIL" ] && { wait; exit 1; }
  done
  run_one "$name" &
done
wait

if [ ! -f "$LOGDIR/ft_worker2_FAIL" ]; then
  # Fail-closed merge: any empty glob aborts with non-zero exit and NO ALL DONE.
  "$PY" - <<'EOF' || { echo "[worker2] MERGE FAILED — empty glob or unreadable input; completion withheld" | tee -a "$DRIVER_LOG"; exit 1; }
import glob
import sys
from pathlib import Path

import pandas as pd

errors = []
for pat, out in [
    ("results/ft_tier4/*/s*/metrics_random.csv", "results/ft_tier4/metrics_random.csv"),
    ("results/ft_tier4/*/s*/preds_random.csv", "results/ft_tier4/preds_random.csv"),
]:
    files = sorted(glob.glob(pat))
    if not files:
        errors.append(f"empty glob: {pat} -> {out}")
        continue
    pd.concat([pd.read_csv(f) for f in files], ignore_index=True).to_csv(out, index=False)
    print(f"[merge] {len(files)} -> {out}")
if errors:
    for e in errors:
        print(f"[merge] ERROR {e}", file=sys.stderr)
    print(f"[merge] FAILED: {len(errors)} empty glob(s)", file=sys.stderr)
    sys.exit(1)
EOF
  echo "[worker2] ALL DONE $(date '+%F %T')" | tee -a "$DRIVER_LOG"
fi
