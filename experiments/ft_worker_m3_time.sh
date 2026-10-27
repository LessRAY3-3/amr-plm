#!/usr/bin/env bash
# Stage-6 G4 time-fold economics tiers — 2-worker m3max scheduler.
#
# Scheduler twin of experiments/ft_queue_m3_time.sh (P1 补跑, rerun_plan §5):
# the SAME task universe (tier1 5 cells x 3 seeds, then tier4 5 cells x 3
# seeds), the SAME per-job argv (hyperparameters untouched — tier4 keeps
# --batch-size 16 --grad-accum 1 --compile), and the SAME hardened contract
# from experiments/ft_queue_fold_lib.sh (lock, stale-marker rerun, fail-stop,
# fail-closed merge, ALL DONE only after verified success). Only the scheduler
# changes: MAX_WORKERS=2 dispatch for throughput (2026-10-20 duplex A/B:
# 1.4x epoch/h), tier1 dispatched first with tier4 pipelining in behind it.
# Never writes the random trees (results/ft01|ft02|ft03|ft_tier1|ft_tier4,
# models/<same>), the family fold, or the frozen splits.
#
# Shared state with the serial queue (the two are alternative schedulers for
# one producer — never run both at once, same pattern as ft_worker2.sh vs
# ft_queue_m3.sh):
#   lock      logs/ft_queue_m3_time.lock   (flock -n; atomic mkdir + owner-pid
#             fallback on macOS; a dead owner's stale lock is stolen)
#   markers   logs/ft_queue_m3_time_done/<job>.done  (skip only when marker
#             AND a non-empty metrics_time.csv are present; a stale marker is
#             dropped and the job reruns — jobs the serial queue already
#             finished are skipped as-is)
#   job logs  logs/ft_queue_m3_time_<job>.log  (append per attempt, one file
#             per job — independent streams, shared with the serial queue)
# Worker-only: driver log logs/ft_worker_m3_time_driver.log; rc dir
# logs/ft_worker_m3_time_rc (per-job exit codes for fail-stop; removed on
# exit, recreated on each start).
#
# Fail-stop: the first non-zero job exit stops dispatch; in-flight jobs are
# drained (their results are kept, their markers written as usual); the
# worker exits with THAT rc — the drain's `wait` never masks it. No merge and
# NO ALL DONE on failure. The merge runs only after every job succeeded and
# reuses fq_run_merge's fail-closed NO_DATA contract (empty glob / bad
# evidence -> non-zero, completion withheld).
#
# bash 3.2 (m3max /bin/bash) has no `wait -n`: completions are detected via
# per-job rc files with a polite 0.2s poll — never a busy-wait spin.
#
# Switching from the running serial queue while keeping the in-flight
# training child (see also the handoff notes in the PR description):
#   1) kill ONLY the ft_queue_m3_time.sh parent pid (`pgrep -fl
#      ft_queue_m3_time.sh`); never the process group and never
#      ft_02_fullft_esmc300m.py. The parent's EXIT trap releases the lock;
#      the training child is orphaned and keeps running.
#   2) wait for that child to exit, verify its
#      results/ft_tier{1,4}_time/<slug>/s<seed>/metrics_time.csv is
#      non-empty, then `touch logs/ft_queue_m3_time_done/<job>.done` by hand
#      — the dead parent can no longer write the marker, and starting the
#      worker before the marker exists would launch the same job twice.
#      (If the parent was SIGKILLed and left logs/ft_queue_m3_time.lock.d,
#      the stale lock is stolen automatically — no manual cleanup needed.)
#   3) start this worker:
#        nohup bash experiments/ft_worker_m3_time.sh \
#          > logs/ft_worker_m3_time_launch.log 2>&1 &
#
# Config (env): MAX_WORKERS (default 2; 1 = serial fallback), PYTHON=
#   interpreter (validated), AMR_LOCK_MODE=auto|flock|mkdir, DRY_RUN=1
#   (= --dry-run: validate inputs, print every command, write nothing — no
#   lock, no marker, no log, no directory).
#
# Usage (m3max, MPS shared — never run other heavy jobs alongside):
#   nohup bash experiments/ft_worker_m3_time.sh > logs/ft_worker_m3_time_launch.log 2>&1 &
#   bash experiments/ft_worker_m3_time.sh --dry-run    # input + command smoke
set -uo pipefail
cd "$(dirname "$0")/.."

FOLD="time"
QUEUE_NAME="ft_queue_m3_time"   # shared with ft_queue_m3_time.sh: lock, markers, job logs
WORKER_NAME="ft_worker_m3_time"
QUEUE_DESC="G4 time-fold 2-worker m3max queue (scheduler twin of ft_queue_m3_time.sh)."
HELP_JOBS="  Phase A) tier 1 frozen-600M+head (G4 tier 1): 5 G4 cells x 3 seeds (dispatched first)
  Phase B) tier 4 fullFT-600M (G4 tier 4):      5 G4 cells x 3 seeds (pipelined behind tier1)"
HELP_RUN="  cd ~/amr-plm && nohup bash experiments/ft_worker_m3_time.sh > logs/ft_worker_m3_time_launch.log 2>&1 &"
# shellcheck source=ft_queue_fold_lib.sh
source "$(dirname "$0")/ft_queue_fold_lib.sh"

# Help text overridden: the lib's hardcodes "serial"; this scheduler is
# 2-worker and shares lock/markers with the serial queue. Resolved at call
# time by fq_parse_args, so defining it after sourcing is enough.
fq_print_help() {
  cat <<EOF
Usage: bash $0 [--dry-run] [--help]

${QUEUE_DESC}

Frozen outer fold: --outer-fold ${FOLD}  (data/processed/splits/${FOLD}.npz)

Jobs (2-way concurrent scheduler over the SAME universe as ft_queue_m3_time.sh):
${HELP_JOBS}
With two workers tier4 jobs may start while tier1 jobs are still running
(pipeline); every job argv is identical to the serial queue — training
hyperparameters are never changed by the scheduler.

Every job is invoked with explicit flags only (never path defaults):
  --outer-fold ${FOLD}
  --exclude-alleles data/processed/study_b_d179y_exclusion.csv
  --seeds <single seed>              (one process per seed = resume unit)
  --out-dir  results/<tier>_${FOLD}[/<cell>]/s<seed>
  --ckpt-dir models/<tier>_${FOLD}

Concurrency:
  MAX_WORKERS=2 (default)   MAX_WORKERS=1 falls back to serial scheduling
  bash 3.2 has no 'wait -n': idle wait is a polite 0.2s poll (never busy)

Shared with experiments/ft_queue_m3_time.sh (mutually exclusive schedulers):
  lock      logs/${QUEUE_NAME}.lock   (flock -n; atomic mkdir + owner-pid
              fallback; a dead owner's stale lock is stolen, not wedged)
  markers   logs/${QUEUE_NAME}_done/<job>.done   (skip only when the marker
              AND a non-empty metrics_${FOLD}.csv are present; a stale marker
              is dropped and the job reruns)
  job logs  logs/${QUEUE_NAME}_<job>.log   (append per attempt; one file per job)
Worker-only driver log: logs/${WORKER_NAME}_driver.log

Reliability (same hardened contract as experiments/ft_queue_fold_lib.sh):
  - first failure stops dispatch; in-flight jobs drain; the worker exits with
    that rc (the drain never masks it); no merge and NO ALL DONE on failure
  - merge runs only after every job succeeded; fail-closed over
    metrics_${FOLD}.csv / preds_${FOLD}.csv: empty glob or bad NO_DATA
    evidence aborts non-zero and ALL DONE is withheld
  - ALL DONE appears only after every job AND the merge verified
  - --out-dir/--ckpt-dir are fail-closed guarded: the random trees
    (results/ft01|ft02|ft03|ft_tier1|ft_tier4 and matching models/ trees)
    and the family fold are never written

Options:
  --dry-run    validate inputs + print every job command; no training, no
               merge, and no marker/lock/log/directory writes
               (same via env DRY_RUN=1)
  -h, --help   this text

Env: MAX_WORKERS (default 2; 1 = serial), PYTHON=interpreter (validated),
     AMR_LOCK_MODE=auto|flock|mkdir, DRY_RUN=1.

Run for real:
${HELP_RUN}
Dry-run first:
  bash $0 --dry-run
EOF
}

fq_parse_args "$@"

# MAX_WORKERS must be a positive integer — fail closed before any write.
MAX_WORKERS="${MAX_WORKERS:-2}"
case "$MAX_WORKERS" in
  ''|*[!0-9]*)
    echo "[worker] FAIL — MAX_WORKERS must be a positive integer (got '${MAX_WORKERS}')" >&2
    exit 2
    ;;
esac
if [ "$MAX_WORKERS" -lt 1 ]; then
  echo "[worker] FAIL — MAX_WORKERS must be >= 1 (got '${MAX_WORKERS}')" >&2
  exit 2
fi

fq_init || exit 1
DRIVER_LOG="$LOGDIR/${WORKER_NAME}_driver.log"
fq_validate_inputs scripts/ft_02_fullft_esmc300m.py || exit 1

# ---- G4 tier-1/4 shared 5-cell panel (same as ft_queue_m3_time.sh) ----
FT01_CELLS=(
  "Klebsiella pneumoniae|meropenem"
  "Klebsiella pneumoniae|piperacillin/tazobactam"
  "Escherichia coli|aztreonam"
  "Escherichia coli|ceftazidime"
  "Klebsiella pneumoniae|ertapenem"
)

# Job universe: tier1 (15) first, then tier4 (15) — build order IS dispatch
# order, so tier1先行 and tier4 pipelines in behind freed slots.
JOB_NAMES=()
JOB_TIER=()
JOB_CELL=()
JOB_SEED=()

build_jobs() {
  local tier cell_i cell sp dr slug seed
  for tier in 1 4; do
    cell_i=0
    for cell in "${FT01_CELLS[@]}"; do
      sp="${cell%%|*}"
      dr="${cell##*|}"
      slug="$(fq_slug "$sp" "$dr")"
      for seed in 42 43 44; do
        if [ "$tier" = 1 ]; then
          JOB_NAMES+=("ftt1_${slug}_s$seed")
        else
          JOB_NAMES+=("ftt4_${slug}_s$seed")
        fi
        JOB_TIER+=("$tier")
        JOB_CELL+=("$cell_i")
        JOB_SEED+=("$seed")
      done
      cell_i=$((cell_i + 1))  # cell index advances once per cell (3 seeds each)
    done
  done
}
build_jobs
TOTAL=${#JOB_NAMES[@]}

# run_job_at <index> — argv is byte-identical to ft_queue_m3_time.sh (same
# flags, same order): fq_run_job applies the shared skip/stale/marker/path
# guard contract to exactly the commands the serial queue would run.
run_job_at() {
  local idx="$1" tier cell sp dr slug seed name
  tier="${JOB_TIER[$idx]}"
  cell="${FT01_CELLS[${JOB_CELL[$idx]}]}"
  sp="${cell%%|*}"
  dr="${cell##*|}"
  slug="$(fq_slug "$sp" "$dr")"
  seed="${JOB_SEED[$idx]}"
  name="${JOB_NAMES[$idx]}"
  if [ "$tier" = 1 ]; then
    fq_run_job "$name" scripts/ft_02_fullft_esmc300m.py \
      --seeds "$seed" \
      --outer-fold "$FOLD" \
      --species "$sp" --drugs "$dr" \
      --exclude-alleles "$EXCL" \
      --frozen-head-only --model esmc-600m --no-save-backbone \
      --out-dir "results/ft_tier1_${FOLD}/$slug/s$seed" \
      --ckpt-dir "models/ft_tier1_${FOLD}"
  else
    fq_run_job "$name" scripts/ft_02_fullft_esmc300m.py \
      --seeds "$seed" \
      --outer-fold "$FOLD" \
      --species "$sp" --drugs "$dr" \
      --exclude-alleles "$EXCL" \
      --full-finetune --model esmc-600m --no-save-backbone \
      --batch-size 16 --grad-accum 1 --compile \
      --out-dir "results/ft_tier4_${FOLD}/$slug/s$seed" \
      --ckpt-dir "models/ft_tier4_${FOLD}"
  fi
}

fq_acquire_lock || exit 1

if [ "$DRY_RUN" = 1 ]; then
  echo "[dry-run]   worker-driver-log=$DRIVER_LOG  max_workers=$MAX_WORKERS (default 2; 1 = serial)"
  j=0
  while [ "$j" -lt "$TOTAL" ]; do
    run_job_at "$j"
    j=$((j + 1))
  done
  fq_run_merge \
    "results/ft_tier1_${FOLD}:*/s*" \
    "results/ft_tier4_${FOLD}:*/s*"
  fq_finish
  exit 0
fi

# ---- real run: per-job rc files drive completion detection (bash 3.2 has
# no `wait -n`; kill -0 cannot distinguish a finished zombie) ----
RCDIR="$LOGDIR/${WORKER_NAME}_rc"
rm -rf "$RCDIR"
mkdir -p "$RCDIR"
# fq_acquire_lock (mkdir mode) installed an EXIT trap for $LOCK.d; extend it
# so both the lock dir and the rc dir are cleaned on every exit path.
trap 'rm -rf "$RCDIR"; rm -rf "$LOCK.d"' EXIT

RUNNING=""        # space-separated job names currently in flight
FAIL_RC=0         # first non-zero job exit wins; the drain never overwrites it
FAIL_NAME=""

# dispatch_next <index> — forks a subshell per job. The nested subshell
# contains fq_run_job's `exit` (a bare exit would kill the outer wrapper
# before it could record the rc); the outer wrapper always writes the rc file.
dispatch_next() {
  local idx="$1" name child
  name="${JOB_NAMES[$idx]}"
  echo "[worker] DISPATCH $name $(date '+%Y-%m-%dT%H:%M:%S%z')" | tee -a "$DRIVER_LOG"
  (
    rc=0
    ( run_job_at "$idx" ) || rc=$?
    printf '%s\n' "$rc" >"$RCDIR/$name.rc"
  ) &
  child=$!
  printf '%s\n' "$child" >"$RCDIR/$name.pid"
  RUNNING="${RUNNING:+$RUNNING }$name"
}

# reap_finished — poll completions: an rc file means the subshell recorded
# its exit status; wait that pid to reap it. A dead/zombie subshell that
# never wrote an rc file (external kill) fails closed as rc=1.
reap_finished() {
  local name pid rc state new=""
  for name in $RUNNING; do
    if [ -f "$RCDIR/$name.rc" ]; then
      pid="$(cat "$RCDIR/$name.pid" 2>/dev/null || true)"
      rc="$(cat "$RCDIR/$name.rc" 2>/dev/null || true)"
      if [ -n "$pid" ]; then
        wait "$pid" 2>/dev/null || true
      fi
      case "$rc" in ''|*[!0-9]*) rc=1 ;; esac
      if [ "$rc" -ne 0 ] && [ "$FAIL_RC" -eq 0 ]; then
        FAIL_RC="$rc"
        FAIL_NAME="$name"
      fi
      continue
    fi
    pid="$(cat "$RCDIR/$name.pid" 2>/dev/null || true)"
    if [ -n "$pid" ]; then
      state="$(ps -o state= -p "$pid" 2>/dev/null | tr -d '[:space:]')"
      case "$state" in
        Z*)
          wait "$pid" 2>/dev/null || true
          if [ "$FAIL_RC" -eq 0 ]; then
            FAIL_RC=1
            FAIL_NAME="$name"
          fi
          continue
          ;;
      esac
    fi
    new="${new:+$new }$name"
  done
  RUNNING="$new"
}

echo "[worker] $(date '+%Y-%m-%dT%H:%M:%S%z') pending=$TOTAL max_workers=$MAX_WORKERS lock=$LOCK markers=$MARKDIR" \
  | tee -a "$DRIVER_LOG"

i=0
while :; do
  reap_finished
  if [ "$FAIL_RC" -ne 0 ] && [ -z "$RUNNING" ]; then
    break  # fail-stop: first failure recorded, in-flight jobs drained
  fi
  if [ -z "$RUNNING" ] && [ "$i" -ge "$TOTAL" ]; then
    break  # every job finished (success/skip)
  fi
  dispatched=0
  if [ "$FAIL_RC" -eq 0 ]; then
    count=0
    for _n in $RUNNING; do count=$((count + 1)); done
    while [ "$i" -lt "$TOTAL" ] && [ "$count" -lt "$MAX_WORKERS" ]; do
      dispatch_next "$i"
      i=$((i + 1))
      count=$((count + 1))
      dispatched=1
    done
  fi
  if [ "$dispatched" = 1 ]; then
    continue  # check the fresh jobs immediately, then fall into the poll sleep
  fi
  sleep 0.2  # polite poll — never busy-wait (bash 3.2 has no `wait -n`)
done

if [ "$FAIL_RC" -ne 0 ]; then
  echo "[worker] FAIL ${FAIL_NAME:-unknown} rc=$FAIL_RC — dispatch stopped, in-flight jobs drained;" \
    "fix the failed job, delete nothing, rerun this script to resume (per-job markers)" \
    | tee -a "$DRIVER_LOG"
  exit "$FAIL_RC"
fi

# Merge only after every job succeeded. Fail-closed: any empty glob or bad
# NO_DATA evidence exits non-zero here (fq_run_merge), before fq_finish —
# ALL DONE is never printed on a partial merge.
fq_run_merge \
  "results/ft_tier1_${FOLD}:*/s*" \
  "results/ft_tier4_${FOLD}:*/s*"

fq_finish
