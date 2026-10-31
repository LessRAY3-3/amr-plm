#!/usr/bin/env bash
# Stage-6 G4 五档经济学 — LoRA-6B stretch 档 m3max MPS 专用（64G 统一内存）。
#
# Tier 5 stretch（proposal §6 五档；methodology「LoRA-6B（stretch）」行）：
#   scripts/ft_01_lora_esmc600m.py --model esmc-6b  (same driver as tier 2)
# 5 G4 cells x 3 seeds (42/43/44), D179Y/Ω-loop exclusion ON, outer fold =
# random（默认，与 tier2 random 队列同口径；argv 对齐 ft_queue.sh Phase 2
# LoRA-600M，仅追加 --model esmc-6b 与独立 out/ckpt 树）。
#
# Never writes the tier-2 trees (results/ft01, models/ft01) or any other
# tier's trees; out = results/ft_lora6b/<cell>/s<seed>, ckpt = models/ft_lora6b.
#
# Reliability semantics (same hardened contract as experiments/ft_queue.sh /
# ft_queue_fold_lib.sh; random-fold standalone like ft_queue_m3.sh):
#   - single-instance lock logs/ft_lora6b.lock (flock -n; atomic mkdir + owner
#     pid fallback; a dead owner's stale lock is stolen, not left wedged)
#   - resume = rerun this script: a job is skipped only when its done marker
#     AND its expected artifact (<out-dir>/metrics_random.csv) are present and
#     the artifact is non-empty; a stale marker with a missing/0-byte artifact
#     is dropped and the job reruns
#   - on the first failure the queue stops (fix, delete nothing, rerun); a
#     failed / empty-artifact job never gets a done marker
#   - merge is fail-closed over results/ft_lora6b metrics/preds: any empty
#     glob aborts with non-zero exit and ALL DONE is withheld
#   - ALL DONE appears only after every job AND the merge verified
#   - task logs append per attempt (banner line); done marker is touched
#     BEFORE the END log line (crash window loses one log line, not a job)
#
# MPS shared — never run other heavy jobs alongside this queue.
#
# Config (env): PYTHON=interpreter; AMR_LOCK_MODE=auto|flock|mkdir;
#   CONDA_DEFAULT_ENV already set -> conda activate skipped.
#
# Usage (m3max):
#   cd ~/amr-plm && nohup bash experiments/ft_queue_m3_lora6b.sh \
#     > logs/ft_lora6b_launch.log 2>&1 &
#   bash experiments/ft_queue_m3_lora6b.sh --dry-run   # input + command smoke
set -uo pipefail
cd "$(dirname "$0")/.."

# --dry-run / DRY_RUN=1: validate inputs + print every job command; no conda,
# no lock, no marker/log/directory writes, no training, no merge (fold_lib
# dry-run contract, ft_queue_fold_lib.sh:46-49).
DRY_RUN="${DRY_RUN:-0}"
case "$DRY_RUN" in 1|true|TRUE|yes|YES) DRY_RUN=1 ;; *) DRY_RUN=0 ;; esac
for arg in "$@"; do
  case "$arg" in
    --dry-run) DRY_RUN=1 ;;
    -h|--help)
      sed -n '2,37p' "$0" | sed 's/^# \{0,1\}//'
      exit 0
      ;;
    *)
      echo "[queue] unknown option: $arg (try --help)" >&2
      exit 2
      ;;
  esac
done

if [ "$DRY_RUN" != 1 ]; then
  if [[ -z "${CONDA_DEFAULT_ENV:-}" ]]; then
    # shellcheck disable=SC1091
    source ~/miniforge3/etc/profile.d/conda.sh && conda activate amr
  fi
fi
PY="${PYTHON:-python}"
if [ "$DRY_RUN" = 1 ]; then
  # planning resolution only: never activate conda, never exec the interpreter
  for cand in "$HOME/miniforge3/envs/amr/bin/python" "$(command -v python 2>/dev/null)" ".venv/bin/python"; do
    if [ -n "$cand" ] && [ -x "$cand" ]; then PY="$cand"; break; fi
  done
fi
EXCL="data/processed/study_b_d179y_exclusion.csv"
# 2026-10-31: cap the MPS allocator at 1x RAM. The default high watermark
# (1.7x) let the LoRA-6B job balloon to 65G and thrash in swap without ever
# finishing an epoch. LOW must stay below HIGH (both are required).
# Infrastructure-only knob — no numerics change.
export PYTORCH_MPS_HIGH_WATERMARK_RATIO=1.0
export PYTORCH_MPS_LOW_WATERMARK_RATIO=0.7
LOGDIR="logs"
MARKDIR="$LOGDIR/ft_lora6b_done"
if [ "$DRY_RUN" != 1 ]; then
  mkdir -p "$LOGDIR" "$MARKDIR"
fi
DRIVER_LOG="$LOGDIR/ft_lora6b_driver.log"
# Expected per-job artifact: ft_01 writes metrics_random.csv per seed
# (--outer-fold defaults to random; this queue never overrides it).
ARTIFACT_NAME="metrics_random.csv"

# ---- single-instance lock (flock -n; atomic mkdir + pid fallback w/o flock) --
LOCK_MODE="${AMR_LOCK_MODE:-auto}"
LOCK="$LOGDIR/ft_lora6b.lock"
acquire_lock() {
  local mode="$LOCK_MODE" owner
  if [ "$DRY_RUN" = 1 ]; then
    echo "[dry-run] WOULD TAKE LOCK $LOCK (flock -n; mkdir+pid fallback with stale steal)"
    return 0
  fi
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
          echo "[queue] LOCK held ($LOCK.d, owner pid $owner alive) — another driver is running; exit" \
            | tee -a "$DRIVER_LOG"
          return 1
        fi
        echo "[queue] stale lock ($LOCK.d, owner pid ${owner:-unknown} dead) — stealing" \
          | tee -a "$DRIVER_LOG"
        rm -rf "$LOCK.d"
        if ! mkdir "$LOCK.d" 2>/dev/null; then
          echo "[queue] LOCK race lost ($LOCK.d) — another driver is running; exit" \
            | tee -a "$DRIVER_LOG"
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

# ---- validate training inputs (presence check; fail-closed in both modes) ---
MISSING=0
for f in \
  "$EXCL" \
  "data/processed/splits/random.npz" \
  "data/processed/allele_seqs.fa" \
  "data/processed/amrfinder_variants.csv" \
  "data/processed/audit_v3/g1_counts_with_clones.csv" \
  "data/processed/audit_v3/labels_genome_drug.csv" \
  "scripts/ft_01_lora_esmc600m.py"
do
  if [ ! -s "$f" ]; then
    echo "[queue] MISSING input: $f (absent or 0-byte)" >&2
    MISSING=1
  fi
done
if [ "$MISSING" -ne 0 ]; then
  if [ "$DRY_RUN" = 1 ]; then
    echo "[queue] input validation FAILED (fold=random) — aborting dry-run" >&2
  else
    echo "[queue] input validation FAILED (fold=random) — aborting before any job" | tee -a "$DRIVER_LOG"
  fi
  exit 1
fi
echo "[queue] inputs OK (fold=random, exclusion=$EXCL, model=esmc-6b, splits=data/processed/splits/random.npz)"

# ---- G4 tier panel (same 5 cells as ft_queue.sh / ft_queue_m3.sh) ----------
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
    if [ "$DRY_RUN" = 1 ]; then
      echo "[queue] FAIL $name — job args carry no --out-dir; cannot verify artifact" >&2
    else
      echo "[queue] FAIL $name — job args carry no --out-dir; cannot verify artifact" | tee -a "$DRIVER_LOG"
    fi
    exit 1
  fi
  if [ "$DRY_RUN" = 1 ]; then
    printf '[dry-run] WOULD RUN %s: ' "$name"
    printf '%q ' "$PY" "$@"
    printf '\n'
    printf '[dry-run]   out-dir=%s  artifact=%s  ckpt-dir=%s  job-log=%s/ft_lora6b_%s.log\n' \
      "$(fq_arg_out "$@")" "$artifact" "$(fq_arg_ckpt "$@")" "$LOGDIR" "$name"
    return 0
  fi
  if [[ -f "$MARKDIR/$name.done" ]]; then
    if [[ -s "$artifact" ]]; then
      echo "[queue] SKIP $name (done marker present; $artifact non-empty)" | tee -a "$DRIVER_LOG"
      return 0
    fi
    # stale/lying marker: artifact missing or 0 bytes -> drop it and rerun
    echo "[queue] STALE $name — done marker present but $artifact missing/empty; rerun" \
      | tee -a "$DRIVER_LOG"
    rm -f "$MARKDIR/$name.done"
  fi
  t0=$(date +%s)
  echo "[queue] START $name $(date "+%Y-%m-%dT%H:%M:%S%z")" | tee -a "$DRIVER_LOG"
  job_log="$LOGDIR/ft_lora6b_$name.log"
  # append per attempt: the previous FAIL scene stays in the log
  echo "==== attempt $(date "+%Y-%m-%dT%H:%M:%S%z") pid=$$ : $* ====" >>"$job_log"
  "$PY" "$@" >>"$job_log" 2>&1
  rc=$?
  t1=$(date +%s)
  if [[ $rc -ne 0 ]]; then
    echo "[queue] END $name rc=$rc wall=$((t1 - t0))s $(date "+%Y-%m-%dT%H:%M:%S%z")" | tee -a "$DRIVER_LOG"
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
  echo "[queue] END $name rc=$rc wall=$((t1 - t0))s $(date "+%Y-%m-%dT%H:%M:%S%z")" | tee -a "$DRIVER_LOG"
}

fq_arg_out() {  # echo value of --out-dir in "$@"
  local prev="" a
  for a in "$@"; do
    if [ "$prev" = "--out-dir" ]; then printf '%s\n' "$a"; return 0; fi
    prev="$a"
  done
  return 1
}

fq_arg_ckpt() {  # echo value of --ckpt-dir in "$@"
  local prev="" a
  for a in "$@"; do
    if [ "$prev" = "--ckpt-dir" ]; then printf '%s\n' "$a"; return 0; fi
    prev="$a"
  done
  return 1
}

# ---- LoRA-6B stretch: 5 cells x 3 seeds (argv = tier2 LoRA + --model esmc-6b) --
# slug = historical Python re.sub one-liner, via tr/sed only (dry-run needs no
# training interpreter; identical output — fq_slug in ft_queue_fold_lib.sh).
slug_of() {
  printf '%s-%s' "$1" "$2" \
    | tr '[:upper:]' '[:lower:]' \
    | sed -e 's/[^a-z0-9][^a-z0-9]*/-/g' -e 's/^-//' -e 's/-$//'
}
for cell in "${FT01_CELLS[@]}"; do
  sp="${cell%%|*}"
  dr="${cell##*|}"
  slug="$(slug_of "$sp" "$dr")"
  for seed in 42 43 44; do
    run_job "ftl6b_${slug}_s$seed" scripts/ft_01_lora_esmc600m.py \
      --seeds "$seed" \
      --species "$sp" --drugs "$dr" \
      --model esmc-6b \
      --batch-size 16 --grad-accum 1 \
      --exclude-alleles "$EXCL" --confirm-lora-targets \
      --out-dir "results/ft_lora6b/$slug/s$seed" \
      --ckpt-dir "models/ft_lora6b"
  done
done

if [ "$DRY_RUN" = 1 ]; then
  echo "[dry-run] DRY-RUN OK (ft_queue_m3_lora6b, fold=random) — inputs and command shapes valid;"
  echo "[dry-run]   no training, no merge, no done marker, no completion line"
  exit 0
fi

# ---- Merge per-seed / per-cell outputs into per-fold tables -----------------
# Fail-closed: any empty glob aborts with non-zero exit and NO ALL DONE line
# (ALL DONE is the autopilot/manual harvest trigger — never emit it on a
# partial merge).
"$PY" - <<'EOF' || { echo "[queue] MERGE FAILED — empty glob or unreadable input; completion withheld" | tee -a "$DRIVER_LOG"; exit 1; }
import glob
import sys
from pathlib import Path

import pandas as pd

PAIRS = [
    ("results/ft_lora6b/*/s*/metrics_random.csv", "results/ft_lora6b/metrics_random.csv"),
    ("results/ft_lora6b/*/s*/preds_random.csv", "results/ft_lora6b/preds_random.csv"),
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

echo "[queue] ALL DONE $(date "+%Y-%m-%dT%H:%M:%S%z")" | tee -a "$DRIVER_LOG"
