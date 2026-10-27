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
# Resume fast-path (anti-flake): a job whose done marker AND non-empty
# metrics_time.csv already exist is skipped IN THE PARENT before any fork
# (precheck_skip) — no subshell, no rc file, same [queue] SKIP line as
# fq_run_job, so a completed job can never be re-exposed to the async-rc
# poll. Forked jobs publish their rc file atomically (write tmp + mv): a
# plain `printf > file` opens with O_TRUNC first, and the 0.2s poll could
# catch that empty window and misread it as rc=1 — a false fail-stop on a
# job that actually succeeded (rare full-suite flake, 2026-10-27).
#
# SKIP_JOBS handoff — switch from the running serial queue WITHOUT waiting
# for the in-flight training child (operator-confirmed exclusion list):
#   1) kill ONLY the old ft_queue_m3_time.sh parent pid (`pgrep -fl
#      ft_queue_m3_time.sh`) and the old watcher; never the process group and
#      never ft_02_fullft_esmc300m.py. The parent's EXIT trap releases the
#      lock; the training child is orphaned and keeps running elsewhere.
#   2) start this worker immediately with the in-flight job(s) named in
#      SKIP_JOBS (space-separated exact job names), e.g.:
#        SKIP_JOBS="ftt1_klebsiella-pneumoniae-meropenem_s42" \
#        nohup bash experiments/ft_worker_m3_time.sh \
#          > logs/ft_worker_m3_time_launch.log 2>&1 &
#      Excluded jobs are never dispatched from the first slot, the worker
#      never verifies their artifacts and never writes their markers; the
#      other 29 jobs run 2-wide as usual. Unknown or duplicate SKIP_JOBS
#      names fail closed (exit 2) before any write.
#   3) merge gate: after every dispatched job succeeds, if any SKIP_JOBS
#      marker is still missing the worker FAILS non-zero with a prompt to
#      touch it — no merge, no ALL DONE (so the worker can never merge
#      ahead of the still-running child; it fails fast instead of busy-
#      waiting). After the orphan child exits: verify its metrics_time.csv
#      is non-empty, `touch logs/ft_queue_m3_time_done/<job>.done`, rerun
#      this script — with every SKIP_JOBS marker present the final merge
#      runs and ALL DONE prints.
#      (If a parent died without its lock trap and left
#      logs/ft_queue_m3_time.lock.d, the stale lock is stolen automatically.)
#
# Config (env): MAX_WORKERS (default 2; 1 = serial fallback), SKIP_JOBS
#   (space-separated exact job names — operator-confirmed in-flight
#   exclusions; empty = none), PYTHON=interpreter (validated),
#   AMR_LOCK_MODE=auto|flock|mkdir, DRY_RUN=1 (= --dry-run: validate
#   inputs, print every command and the SKIP_JOBS exclusions, write
#   nothing — no lock, no marker, no log, no directory).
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

SKIP_JOBS handoff (env, space-separated exact job names; default empty):
  Operator-confirmed in-flight jobs left behind by a killed serial-queue
  parent — their training child is still running elsewhere. Excluded jobs:
    - are NEVER dispatched (not even in the first slot); the worker never
      verifies their artifacts and never writes their markers
    - are printed prominently in --dry-run and in the driver log
    - unknown or duplicate names fail closed (exit 2) before any write
  Final merge gate: after every dispatched job succeeds, any SKIP_JOBS
  marker still missing makes the worker fail non-zero with a prompt to
  touch logs/${QUEUE_NAME}_done/<job>.done (only after verifying the
  child's metrics_${FOLD}.csv is non-empty) — no merge and no ALL DONE
  until every SKIP_JOBS marker exists. The worker fails fast; it never
  busy-waits on the in-flight child.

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
  - merge runs only after every dispatched job succeeded AND every SKIP_JOBS
    marker is present; fail-closed over metrics_${FOLD}.csv / preds_${FOLD}.csv:
    empty glob or bad NO_DATA evidence aborts non-zero and ALL DONE is withheld
  - ALL DONE appears only after every job AND the merge verified
  - --out-dir/--ckpt-dir are fail-closed guarded: the random trees
    (results/ft01|ft02|ft03|ft_tier1|ft_tier4 and matching models/ trees)
    and the family fold are never written

Options:
  --dry-run    validate inputs + print every job command; no training, no
               merge, and no marker/lock/log/directory writes
               (same via env DRY_RUN=1)
  -h, --help   this text

Env: SKIP_JOBS (space-separated exact job names; default empty), MAX_WORKERS
     (default 2; 1 = serial), PYTHON=interpreter (validated),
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

# build_job_args <index> — fills JOB_ARGS with the exact ft_queue_m3_time.sh
# argv (same flags, same order). Single construction shared by run_job_at
# (fork path) and precheck_skip (fork-free path) so the two can never drift.
JOB_ARGS=()
build_job_args() {
  local idx="$1" tier cell sp dr slug seed
  tier="${JOB_TIER[$idx]}"
  cell="${FT01_CELLS[${JOB_CELL[$idx]}]}"
  sp="${cell%%|*}"
  dr="${cell##*|}"
  slug="$(fq_slug "$sp" "$dr")"
  seed="${JOB_SEED[$idx]}"
  if [ "$tier" = 1 ]; then
    JOB_ARGS=(
      scripts/ft_02_fullft_esmc300m.py
      --seeds "$seed"
      --outer-fold "$FOLD"
      --species "$sp" --drugs "$dr"
      --exclude-alleles "$EXCL"
      --frozen-head-only --model esmc-600m --no-save-backbone
      --out-dir "results/ft_tier1_${FOLD}/$slug/s$seed"
      --ckpt-dir "models/ft_tier1_${FOLD}"
    )
  else
    JOB_ARGS=(
      scripts/ft_02_fullft_esmc300m.py
      --seeds "$seed"
      --outer-fold "$FOLD"
      --species "$sp" --drugs "$dr"
      --exclude-alleles "$EXCL"
      --full-finetune --model esmc-600m --no-save-backbone
      --batch-size 16 --grad-accum 1 --compile
      --out-dir "results/ft_tier4_${FOLD}/$slug/s$seed"
      --ckpt-dir "models/ft_tier4_${FOLD}"
    )
  fi
}

# run_job_at <index> — fq_run_job applies the shared skip/stale/marker/path
# guard contract to exactly the commands the serial queue would run.
run_job_at() {
  local idx="$1"
  build_job_args "$idx"
  fq_run_job "${JOB_NAMES[$idx]}" "${JOB_ARGS[@]}"
}

# precheck_skip <index> — fork-free skip, evaluated in the PARENT before any
# fork: a job the serial queue already completed (marker present AND
# non-empty metrics artifact — the exact fq_run_job skip condition) never
# forks at all: no training, no rc file, no exposure to the async-rc poll.
# Prints the same [queue] SKIP line fq_run_job would. Anything short of that
# (missing marker, stale/empty artifact) falls through to dispatch_next, where
# fq_run_job remains the authority (stale-marker drop + rerun, path guard).
precheck_skip() {
  local idx="$1" name artifact
  name="${JOB_NAMES[$idx]}"
  [ -f "$MARKDIR/$name.done" ] || return 1
  build_job_args "$idx"
  artifact="$(fq_job_artifact "${JOB_ARGS[@]}")" || return 1
  [ -s "$artifact" ] || return 1
  echo "[queue] SKIP $name (done marker present; $artifact non-empty)" | tee -a "$DRIVER_LOG"
  return 0
}

# SKIP_JOBS — operator-confirmed in-flight exclusions (space-separated
# exact job names). Validated against the 30-job universe BEFORE fq_init so
# an unknown/duplicate name fails with zero writes. Excluded jobs are never
# dispatched, never artifact-checked, and never marker-touched by the worker;
# the final merge is gated on their markers (checked after the dispatch loop).
SKIP_JOBS="${SKIP_JOBS:-}"
SKIP_LIST=""
for _sname in $SKIP_JOBS; do
  _known=0
  for _jn in "${JOB_NAMES[@]}"; do
    if [ "$_jn" = "$_sname" ]; then
      _known=1
      break
    fi
  done
  if [ "$_known" -ne 1 ]; then
    echo "[worker] FAIL — SKIP_JOBS unknown job name: '${_sname}'" \
      "(not in the 30-job time-fold universe)" >&2
    exit 2
  fi
  for _seen in $SKIP_LIST; do
    if [ "$_seen" = "$_sname" ]; then
      echo "[worker] FAIL — SKIP_JOBS duplicate job name: '${_sname}'" >&2
      exit 2
    fi
  done
  SKIP_LIST="${SKIP_LIST:+$SKIP_LIST }${_sname}"
done
is_skipped() {  # is_skipped <job-name> -> 0 when excluded by SKIP_JOBS
  local _n="$1" _s
  for _s in $SKIP_LIST; do
    [ "$_s" = "$_n" ] && return 0
  done
  return 1
}
SKIP_COUNT=0
for _sc in $SKIP_LIST; do SKIP_COUNT=$((SKIP_COUNT + 1)); done

fq_init || exit 1
DRIVER_LOG="$LOGDIR/${WORKER_NAME}_driver.log"
fq_validate_inputs scripts/ft_02_fullft_esmc300m.py || exit 1

fq_acquire_lock || exit 1

if [ "$DRY_RUN" = 1 ]; then
  echo "[dry-run]   worker-driver-log=$DRIVER_LOG  max_workers=$MAX_WORKERS (default 2; 1 = serial)  skip_jobs=$SKIP_COUNT"
  if [ -n "$SKIP_LIST" ]; then
    echo "[dry-run] SKIP_JOBS: $SKIP_COUNT job(s) excluded from dispatch (operator-confirmed in-flight;" \
      "worker never verifies their artifacts/markers; final merge gated on their markers):"
    for _sname in $SKIP_LIST; do
      echo "[dry-run]   SKIP-JOB $_sname"
    done
  fi
  j=0
  while [ "$j" -lt "$TOTAL" ]; do
    run_job_at "$j"
    if is_skipped "${JOB_NAMES[$j]}"; then
      echo "[dry-run]   ^ ${JOB_NAMES[$j]} EXCLUDED by SKIP_JOBS — will NOT be dispatched;" \
        "final merge waits for its marker"
    fi
    j=$((j + 1))
  done
  if [ -n "$SKIP_LIST" ]; then
    echo "[dry-run] (commands above for SKIP-JOB names are informational; dispatch skips them)"
  fi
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
# before it could record the rc); the outer wrapper publishes the rc file
# ATOMICALLY (write tmp + mv): a plain `printf > file` opens with O_TRUNC
# first, and a 0.2s poll could observe the empty window and misread it as
# rc=1 — a false fail-stop on a job that actually succeeded (the rare
# full-suite flake). rename(2) is atomic, so readers only ever see a
# complete .rc or no file at all.
dispatch_next() {
  local idx="$1" name child
  name="${JOB_NAMES[$idx]}"
  echo "[worker] DISPATCH $name $(date '+%Y-%m-%dT%H:%M:%S%z')" | tee -a "$DRIVER_LOG"
  (
    rc=0
    ( run_job_at "$idx" ) || rc=$?
    printf '%s\n' "$rc" >"$RCDIR/$name.rc.tmp"
    mv -f "$RCDIR/$name.rc.tmp" "$RCDIR/$name.rc"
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

echo "[worker] $(date '+%Y-%m-%dT%H:%M:%S%z') pending=$TOTAL max_workers=$MAX_WORKERS excluded_skips=$SKIP_COUNT lock=$LOCK markers=$MARKDIR" \
  | tee -a "$DRIVER_LOG"
if [ "$SKIP_COUNT" -gt 0 ]; then
  echo "[worker] SKIP_JOBS: $SKIP_COUNT job(s) excluded from dispatch (operator-confirmed in-flight under" \
    "the old parent; NOT dispatched; worker never verifies their artifacts/markers; final merge gated on their markers):" \
    | tee -a "$DRIVER_LOG"
  for _sname in $SKIP_LIST; do
    echo "[worker]   SKIP-JOB $_sname" | tee -a "$DRIVER_LOG"
  done
fi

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
      if is_skipped "${JOB_NAMES[$i]}"; then
        i=$((i + 1))  # SKIP_JOBS: advance without dispatching (no marker/artifact touch)
        continue
      fi
      if precheck_skip "$i"; then
        i=$((i + 1))  # already completed (marker + non-empty artifact): no fork, no slot
        continue
      fi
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

# SKIP_JOBS merge gate: every excluded job must carry its operator-written
# marker before merging — marker presence only, never an artifact check (the
# worker must not verify or forge these jobs' outputs; their training child
# may still be writing). Fail fast with a prompt instead of busy-waiting on
# the child; ALL DONE stays withheld until every SKIP_JOBS marker exists.
if [ "$SKIP_COUNT" -gt 0 ]; then
  _missing=""
  for _sname in $SKIP_LIST; do
    if [ ! -f "$MARKDIR/$_sname.done" ]; then
      _missing="${_missing:+$_missing }$_sname"
    fi
  done
  if [ -n "$_missing" ]; then
    echo "[worker] FAIL — SKIP_JOBS marker(s) still missing: $_missing" | tee -a "$DRIVER_LOG"
    echo "[worker] the in-flight training child must finish first: verify its" \
      "results/ft_tier{1,4}_time/<slug>/s<seed>/metrics_time.csv is non-empty, then run:" \
      | tee -a "$DRIVER_LOG"
    echo "[worker]   touch $MARKDIR/<job>.done   (one per name above), rerun this script to merge;" \
      "no ALL DONE until every SKIP_JOBS marker exists" | tee -a "$DRIVER_LOG"
    exit 1
  fi
fi

# Merge only after every dispatched job succeeded AND every SKIP_JOBS marker
# is present. Fail-closed: any empty glob or bad NO_DATA evidence exits
# non-zero here (fq_run_merge), before fq_finish — ALL DONE is never printed
# on a partial merge.
fq_run_merge \
  "results/ft_tier1_${FOLD}:*/s*" \
  "results/ft_tier4_${FOLD}:*/s*"

fq_finish
