#!/usr/bin/env bash
# Stage-6 controlled fine-tuning queue — win4070 (RTX 4070 8G), serial nohup.
#
# Jobs (single GPU, never parallel — AGENTS.md win4070 role):
#   1) ft_03 multitask: 3 seeds x D179Y allele-subset exclusion ON
#      (+ CASE_ONLY CAZ-AVI heads for the RQ5 joint table)
#   2) ft_01 LoRA-600M: 5 cells x 3 seeds, exclusion ON
#   3) ft_02 fullFT-300M: 5 cells x 3 seeds, exclusion ON
# Resume = rerun this script: a job is skipped only when its done marker AND
# its expected artifact (<out-dir>/metrics_random.csv) are present and the
# artifact is non-empty; a stale marker with a missing/0-byte artifact is
# dropped and the job reruns. On the first failure the queue stops (fix,
# delete nothing, rerun) — no done marker is ever written for a failed /
# empty-artifact job.
# Single-instance: lock under logs/ (flock -n when available; atomic mkdir +
# owner-pid fallback for macOS which has no flock(1); a dead owner's stale
# lock is stolen, not left wedged).
# Task logs append per attempt (banner line), so a rerun never destroys the
# previous FAIL scene.
# Merge is fail-closed: any empty merge glob aborts with non-zero exit and the
# queue does NOT print ALL DONE (ALL DONE is the autopilot/manual harvest
# trigger).
#
# Config (env): PYTHON=interpreter; AMR_LOCK_MODE=auto|flock|mkdir;
#   CONDA_DEFAULT_ENV already set -> conda activate skipped.
#
# Usage:  nohup bash experiments/ft_queue.sh > logs/ft_queue_driver.log 2>&1 &
set -uo pipefail
cd "$(dirname "$0")/.."

if [[ -z "${CONDA_DEFAULT_ENV:-}" ]]; then
  # shellcheck disable=SC1091
  source ~/miniforge3/etc/profile.d/conda.sh && conda activate amr
fi
PY="${PYTHON:-python}"
EXCL="data/processed/study_b_d179y_exclusion.csv"
LOGDIR="logs"
MARKDIR="$LOGDIR/ft_queue_done"
mkdir -p "$LOGDIR" "$MARKDIR"
DRIVER_LOG="$LOGDIR/ft_queue_driver.log"
# Expected per-job artifact: every tier driver writes metrics_<fold>.csv per
# seed; these queues never pass --outer-fold, so the fold is always "random".
ARTIFACT_NAME="metrics_random.csv"

# ---- single-instance lock (flock -n; atomic mkdir + pid fallback w/o flock) --
# mkdir fallback records the owner pid and steals the lock when that owner is
# dead (crash left a stale lock dir behind). AMR_LOCK_MODE pins the backend.
LOCK_MODE="${AMR_LOCK_MODE:-auto}"
LOCK="$LOGDIR/ft_queue.lock"
acquire_lock() {
  local mode="$LOCK_MODE" owner
  if [ "$mode" = auto ]; then
    if command -v flock >/dev/null 2>&1; then mode=flock; else mode=mkdir; fi
  fi
  case "$mode" in
    flock)
      exec 9>"$LOCK"
      if ! flock -n 9; then
        echo "[queue] LOCK held ($LOCK) — another driver is running; exit" | tee -a "$DRIVER_LOG"
        return 1
      fi
      ;;
    mkdir)
      if mkdir "$LOCK.d" 2>/dev/null; then
        printf '%s\n' "$$" >"$LOCK.d/pid"
      else
        owner="$(cat "$LOCK.d/pid" 2>/dev/null)"
        if [ -n "$owner" ] && kill -0 "$owner" 2>/dev/null; then
          echo "[queue] LOCK held ($LOCK.d, owner pid $owner alive) — another driver is running; exit" | tee -a "$DRIVER_LOG"
          return 1
        fi
        echo "[queue] stale lock ($LOCK.d, owner pid ${owner:-unknown} dead) — stealing" | tee -a "$DRIVER_LOG"
        rm -rf "$LOCK.d"
        if ! mkdir "$LOCK.d" 2>/dev/null; then
          echo "[queue] LOCK race lost ($LOCK.d) — another driver is running; exit" | tee -a "$DRIVER_LOG"
          return 1
        fi
        printf '%s\n' "$$" >"$LOCK.d/pid"
      fi
      trap 'rm -rf "$LOCK.d"' EXIT
      ;;
    *)
      echo "[queue] bad AMR_LOCK_MODE '$mode' (want auto|flock|mkdir); exit" | tee -a "$DRIVER_LOG"
      return 1
      ;;
  esac
  return 0
}
acquire_lock || exit 1

# ---- ft_03 panel cells (controlled scope; RQ3 flip tests + case anchors) ----
# Kp meropenem / Kp pip-tazo: embedding LOST to presence under G2 (flip test
# anchors); Ec aztreonam / Ec ceftazidime / Kp ertapenem: the 3 cells with
# significant frozen-embedding reversal (paired delta CI_lo>0, genome_clonal).
FT01_CELLS=(
  "Klebsiella pneumoniae|meropenem"
  "Klebsiella pneumoniae|piperacillin/tazobactam"
  "Escherichia coli|aztreonam"
  "Escherichia coli|ceftazidime"
  "Klebsiella pneumoniae|ertapenem"
)

job_artifact() {  # scan args for --out-dir; echo the expected artifact path
  local prev="" a
  for a in "$@"; do
    if [ "$prev" = "--out-dir" ]; then
      printf '%s/%s\n' "$a" "$ARTIFACT_NAME"
      return 0
    fi
    prev="$a"
  done
  return 1
}

run_job() {
  local name="$1"; shift
  local artifact t0 t1 rc job_log
  if ! artifact="$(job_artifact "$@")"; then
    echo "[queue] FAIL $name — job args carry no --out-dir; cannot verify artifact" | tee -a "$DRIVER_LOG"
    exit 1
  fi
  if [[ -f "$MARKDIR/$name.done" ]]; then
    if [[ -s "$artifact" ]]; then
      echo "[queue] SKIP $name (done marker present; $artifact non-empty)" | tee -a "$DRIVER_LOG"
      return 0
    fi
    # stale/lying marker: artifact missing or 0 bytes -> drop it and rerun
    echo "[queue] STALE $name — done marker present but $artifact missing/empty; rerun" | tee -a "$DRIVER_LOG"
    rm -f "$MARKDIR/$name.done"
  fi
  t0=$(date +%s)
  echo "[queue] START $name $(date '+%Y-%m-%dT%H:%M:%S%z')" | tee -a "$DRIVER_LOG"
  job_log="$LOGDIR/ft_queue_$name.log"
  # append per attempt: the previous FAIL scene stays in the log
  echo "==== attempt $(date '+%Y-%m-%dT%H:%M:%S%z') pid=$$ : $* ====" >>"$job_log"
  "$PY" "$@" >>"$job_log" 2>&1
  rc=$?
  t1=$(date +%s)
  if [[ $rc -ne 0 ]]; then
    echo "[queue] END $name rc=$rc wall=$((t1 - t0))s $(date '+%Y-%m-%dT%H:%M:%S%z')" | tee -a "$DRIVER_LOG"
    echo "[queue] FAIL $name — queue stopped; fix, delete nothing, rerun this script to resume" \
      | tee -a "$DRIVER_LOG"
    exit "$rc"
  fi
  # rc=0 but 0-byte/missing artifact is a lying driver: never touch the marker
  if [[ ! -s "$artifact" ]]; then
    echo "[queue] FAIL $name — rc=0 but $artifact missing/empty; done marker NOT written" | tee -a "$DRIVER_LOG"
    echo "[queue] FAIL $name — queue stopped; fix, delete nothing, rerun this script to resume" \
      | tee -a "$DRIVER_LOG"
    exit 1
  fi
  # done marker 先于 END 日志行：marker 是断点续传的唯一依据。先打 END 再
  # touch 的话，两行之间崩溃会让续跑把已完成任务整个重跑（GPU 小时级损失）；
  # 反向窗口（touch 后、END 前崩溃）只丢一行日志，任务不重跑。
  touch "$MARKDIR/$name.done"
  echo "[queue] END $name rc=$rc wall=$((t1 - t0))s $(date '+%Y-%m-%dT%H:%M:%S%z')" | tee -a "$DRIVER_LOG"
}

# ---- Phase 1: ft_03 multitask (one process per seed = resume unit) ----
for seed in 42 43 44; do
  run_job "ft03_s$seed" scripts/ft_03_multitask_ordinal.py \
    --seeds "$seed" \
    --exclude-alleles "$EXCL" \
    --extra-drugs "ceftazidime/avibactam" \
    --out-dir "results/ft03/s$seed"
done

# ---- Phase 2: ft_01 LoRA-600M 5 cells x 3 seeds ----
for cell in "${FT01_CELLS[@]}"; do
  sp="${cell%%|*}"
  dr="${cell##*|}"
  slug="$("$PY" -c 'import re,sys;print(re.sub(r"[^a-z0-9]+", "-", (sys.argv[1] + "-" + sys.argv[2]).lower()).strip("-"))' "$sp" "$dr")"
  for seed in 42 43 44; do
    run_job "ft01_${slug}_s$seed" scripts/ft_01_lora_esmc600m.py \
      --seeds "$seed" \
      --species "$sp" --drugs "$dr" \
      --exclude-alleles "$EXCL" --confirm-lora-targets \
      --out-dir "results/ft01/$slug/s$seed"
  done
done

# ---- Phase 3: ft_02 fullFT-300M 5 cells x 3 seeds (G4 tier 3; 2026-10-17 补排) ----
for cell in "${FT01_CELLS[@]}"; do
  sp="${cell%%|*}"
  dr="${cell##*|}"
  slug="$("$PY" -c 'import re,sys;print(re.sub(r"[^a-z0-9]+", "-", (sys.argv[1] + "-" + sys.argv[2]).lower()).strip("-"))' "$sp" "$dr")"
  for seed in 42 43 44; do
    run_job "ft02_${slug}_s$seed" scripts/ft_02_fullft_esmc300m.py \
      --seeds "$seed" \
      --species "$sp" --drugs "$dr" \
      --exclude-alleles "$EXCL" --no-save-backbone \
      --out-dir "results/ft02/$slug/s$seed"
  done
done

# ---- Merge per-seed / per-cell outputs into per-fold tables ----
# Fail-closed: any empty glob aborts with non-zero exit and NO ALL DONE line
# (ALL DONE is the autopilot/manual harvest trigger — never emit it on a
# partial merge).
"$PY" - <<'EOF' || { echo "[queue] MERGE FAILED — empty glob or unreadable input; completion withheld" | tee -a "$DRIVER_LOG"; exit 1; }
import glob
import sys
from pathlib import Path

import pandas as pd

PAIRS = [
    ("results/ft03/s*/metrics_random.csv", "results/ft03/metrics_random.csv"),
    ("results/ft03/s*/preds_random.csv", "results/ft03/preds_random.csv"),
    ("results/ft03/s*/joint_cazavi_meropenem_random.csv",
     "results/ft03/joint_cazavi_meropenem_random.csv"),
    ("results/ft03/s*/joint_summary_random.csv", "results/ft03/joint_summary_random.csv"),
    ("results/ft01/*/s*/metrics_random.csv", "results/ft01/metrics_random.csv"),
    ("results/ft01/*/s*/preds_random.csv", "results/ft01/preds_random.csv"),
    ("results/ft02/*/s*/metrics_random.csv", "results/ft02/metrics_random.csv"),
    ("results/ft02/*/s*/preds_random.csv", "results/ft02/preds_random.csv"),
]
errors = []
for pattern, out in PAIRS:
    files = sorted(glob.glob(pattern))
    if not files:
        errors.append(f"empty glob: {pattern} -> {out}")
        continue
    df = pd.concat([pd.read_csv(f) for f in files], ignore_index=True)
    Path(out).parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(out, index=False)
    print(f"[merge] {len(files)} files -> {out} rows={len(df)}")
if errors:
    for e in errors:
        print(f"[merge] ERROR {e}", file=sys.stderr)
    print(f"[merge] FAILED: {len(errors)} empty glob(s)", file=sys.stderr)
    sys.exit(1)
EOF

echo "[queue] ALL DONE $(date '+%Y-%m-%dT%H:%M:%S%z')" | tee -a "$DRIVER_LOG"
