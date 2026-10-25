#!/usr/bin/env bash
# Stage-6 controlled fine-tuning queue — win4070 (RTX 4070 8G), serial nohup.
#
# Jobs (single GPU, never parallel — AGENTS.md win4070 role):
#   1) ft_03 multitask: 3 seeds x D179Y allele-subset exclusion ON
#      (+ CASE_ONLY CAZ-AVI heads for the RQ5 joint table)
#   2) ft_01 LoRA-600M: 5 cells x 3 seeds, exclusion ON
# Resume = rerun this script: every job with logs/ft_queue_done/<name>.done
# is skipped; on the first failure the queue stops (fix, delete nothing, rerun).
# Single-instance: flock -n lock under logs/ (a second driver exits at once).
# Task logs append per attempt (banner line), so a rerun never destroys the
# previous FAIL scene.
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

# ---- single-instance lock (flock -n; atomic mkdir fallback without flock) ----
LOCK="$LOGDIR/ft_queue.lock"
if command -v flock >/dev/null 2>&1; then
  exec 9>"$LOCK"
  if ! flock -n 9; then
    echo "[queue] LOCK held ($LOCK) — another driver is running; exit" | tee -a "$DRIVER_LOG"
    exit 1
  fi
else
  if ! mkdir "$LOCK.d" 2>/dev/null; then
    echo "[queue] LOCK held ($LOCK.d) — another driver is running; exit" | tee -a "$DRIVER_LOG"
    exit 1
  fi
  trap 'rmdir "$LOCK.d" 2>/dev/null' EXIT
fi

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

run_job() {
  local name="$1"; shift
  if [[ -f "$MARKDIR/$name.done" ]]; then
    echo "[queue] SKIP $name (done marker present)" | tee -a "$DRIVER_LOG"
    return 0
  fi
  local t0 t1 rc job_log
  t0=$(date +%s)
  echo "[queue] START $name $(date -Is)" | tee -a "$DRIVER_LOG"
  job_log="$LOGDIR/ft_queue_$name.log"
  # append per attempt: the previous FAIL scene stays in the log
  echo "==== attempt $(date -Is) pid=$$ : $* ====" >>"$job_log"
  "$PY" "$@" >>"$job_log" 2>&1
  rc=$?
  t1=$(date +%s)
  if [[ $rc -ne 0 ]]; then
    echo "[queue] END $name rc=$rc wall=$((t1 - t0))s $(date -Is)" | tee -a "$DRIVER_LOG"
    echo "[queue] FAIL $name — queue stopped; rerun this script to resume" \
      | tee -a "$DRIVER_LOG"
    exit "$rc"
  fi
  # done marker 先于 END 日志行：marker 是断点续传的唯一依据。先打 END 再
  # touch 的话，两行之间崩溃会让续跑把已完成任务整个重跑（GPU 小时级损失）；
  # 反向窗口（touch 后、END 前崩溃）只丢一行日志，任务不重跑。
  touch "$MARKDIR/$name.done"
  echo "[queue] END $name rc=$rc wall=$((t1 - t0))s $(date -Is)" | tee -a "$DRIVER_LOG"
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
# merge 失败不得打 ALL DONE（ALL DONE 是 autopilot/人肉终收的触发条件）
"$PY" - <<'EOF' || exit 1
import glob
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
for pattern, out in PAIRS:
    files = sorted(glob.glob(pattern))
    if not files:
        print(f"[merge] SKIP {pattern} (no files)")
        continue
    df = pd.concat([pd.read_csv(f) for f in files], ignore_index=True)
    Path(out).parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(out, index=False)
    print(f"[merge] {len(files)} files -> {out} rows={len(df)}")
EOF

echo "[queue] ALL DONE $(date -Is)" | tee -a "$DRIVER_LOG"
