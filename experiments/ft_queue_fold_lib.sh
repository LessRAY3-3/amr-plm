#!/usr/bin/env bash
# Shared machinery for the G4 family/time fold queues (2026-10-26 补跑, P1):
#   ft_queue_family.sh / ft_queue_time.sh            (win4070: ft03 + ft01 + ft02)
#   ft_queue_m3_family.sh / ft_queue_m3_time.sh      (m3max:   tier1 + tier4)
#
# Sourced only — never executed on its own. The sourcing script must set
#   FOLD=family|time, QUEUE_NAME=ft_queue[_m3]_<fold>, QUEUE_DESC, HELP_JOBS,
#   HELP_RUN
# before sourcing, then call in order:
#   fq_parse_args "$@" -> fq_init -> fq_validate_inputs <driver scripts...>
#   -> fq_acquire_lock -> fq_run_job ... -> fq_run_merge <root:subglob> ...
#   -> fq_finish
#
# Hardened semantics are copied from experiments/ft_queue.sh (加固版模板,
# ft_queue.sh:45-233) and must not be weakened:
#   - single-instance lock (flock -n; atomic mkdir + owner-pid fallback for
#     macOS without flock(1); a dead owner's stale lock is stolen)
#   - done marker only after the expected artifact (<out-dir>/metrics_<fold>.csv)
#     exists and is non-empty; a stale marker (missing/0-byte artifact) is
#     dropped and the job reruns; SKIP only when marker AND non-empty artifact
#   - first failure stops the queue; no done marker for a failed /
#     empty-artifact job
#   - merge is fail-closed over metrics_<fold>.csv / preds_<fold>.csv only:
#     any empty glob aborts with non-zero exit and ALL DONE is withheld;
#     a <=1-byte preds_<fold>.csv is legal no-predictions ONLY with evidence
#     (sibling metrics_<fold>.csv readable, >=1 row, every status exactly
#     NO_DATA): it is excluded from the concat (count + paths printed), and a
#     root whose preds are all NO_DATA gets a header-only merged preds table
#     (standard columns — never a 1-byte file); empty CSV / missing metrics /
#     non-NO_DATA statuses / empty glob still abort non-zero. metrics merge
#     stays strict (plain concat, no NO_DATA special case)
#   - ALL DONE is printed only after every job and the merge verified; it is
#     the autopilot/manual harvest trigger (never emitted on partial success)
#   - task logs append per attempt (banner line) so a rerun never destroys the
#     previous FAIL scene; done marker is touched BEFORE the END log line
#
# Fold isolation (G4 family/time 补全; 绝不覆盖 random 结果与 frozen splits):
# every job passes --outer-fold $FOLD plus explicit --exclude-alleles, writes
# under results/<tier>_<fold>/ and models/<tier>_<fold>; fq_assert_job_paths
# fails closed if --out-dir/--ckpt-dir could land in the random trees
# (results/ft01|ft02|ft03|ft_tier1|ft_tier4, models/<same>) or if the ckpt
# tree does not match the out tree. MARKDIR and the lock are per queue:
# logs/<QUEUE_NAME>_done and logs/<QUEUE_NAME>.lock (independent of the random
# queues' logs/ft_queue[_m3].lock and of the other fold's lock).
#
# --dry-run (or DRY_RUN=1): validate inputs and every job's command shape,
# print the exact commands and paths that would run, invoke no training and no
# merge, and write no marker/log/lock/directory (zero side effects). Dry-run
# never activates conda and never executes the training interpreter — slugs
# come from fq_slug (tr/sed).
#
# Config (env): PYTHON=interpreter (validated; real runs prove it starts);
#   AMR_LOCK_MODE=auto|flock|mkdir; DRY_RUN=1 forces dry-run. Without an
#   explicit PYTHON: dry-run plans with an existing conda env python or the
#   repo .venv/bin/python; real runs resolve via the remote conda env
#   (~/miniforge3 `amr`, skipped when CONDA_DEFAULT_ENV is already set) and
#   fail non-zero when conda or the interpreter is missing. bash 3.2 compatible
#   (m3max ships /bin/bash 3.2).
set -uo pipefail

# ---------------------------------------------------------------- help / args

fq_print_help() {
  cat <<EOF
Usage: bash $0 [--dry-run] [--help]

${QUEUE_DESC}

Frozen outer fold: --outer-fold ${FOLD}  (data/processed/splits/${FOLD}.npz)

Jobs (serial — one training process at a time):
${HELP_JOBS}

Every job is invoked with explicit flags only (never path defaults):
  --outer-fold ${FOLD}
  --exclude-alleles data/processed/study_b_d179y_exclusion.csv
  --seeds <single seed>              (one process per seed = resume unit)
  --out-dir  results/<tier>_${FOLD}[/<cell>]/s<seed>
  --ckpt-dir models/<tier>_${FOLD}
The random trees (results/ft01|ft02|ft03|ft_tier1|ft_tier4 and the matching
models/ trees) are NEVER written; a job whose --out-dir/--ckpt-dir could land
there is rejected before it runs.

Reliability semantics (same hardened contract as experiments/ft_queue.sh):
  - single-instance lock logs/${QUEUE_NAME}.lock (flock -n; atomic mkdir + pid
    fallback; a dead owner's stale lock is stolen, not left wedged)
  - resume = rerun this script: a job is skipped only when its done marker AND
    its expected artifact metrics_${FOLD}.csv under --out-dir are present and
    the artifact is non-empty; a stale marker with a missing/0-byte artifact
    is dropped and the job reruns
  - on the first failure the queue stops (fix, delete nothing, rerun); a
    failed / empty-artifact job never gets a done marker
  - merge reads only the per-job metrics_${FOLD}.csv / preds_${FOLD}.csv under
    results/<tier>_${FOLD}; any empty glob aborts with non-zero exit and
    ALL DONE is withheld; a <=1-byte preds_${FOLD}.csv is accepted only as
    evidenced NO_DATA (sibling metrics rows all status=NO_DATA) — excluded
    from the merge with count+paths printed, and an all-NO_DATA root gets a
    header-only merged preds_${FOLD}.csv (standard columns, never 1 byte);
    empty CSV / bad evidence still abort non-zero
  - ALL DONE appears only after every job AND the merge verified; it is the
    autopilot/manual harvest trigger

Paths:
  done markers  logs/${QUEUE_NAME}_done/<job>.done
  driver log    logs/${QUEUE_NAME}_driver.log
  per-job log   logs/${QUEUE_NAME}_<job>.log   (append per attempt)
  lock          logs/${QUEUE_NAME}.lock

Options:
  --dry-run    validate inputs + every job command, print what would run;
               no training, no merge, and no marker/lock/log/directory writes
               (same via env DRY_RUN=1)
  -h, --help   this text

Env: PYTHON=interpreter (validated); AMR_LOCK_MODE=auto|flock|mkdir; DRY_RUN=1.
     Without PYTHON: real runs use the remote conda env 'amr'
     (CONDA_DEFAULT_ENV already set -> conda activate skipped); dry-run plans
     with a conda env python or the repo .venv/bin/python and never activates
     conda.

Run for real:
${HELP_RUN}
Dry-run first:
  bash $0 --dry-run
EOF
}

fq_parse_args() {
  DRY_RUN="${DRY_RUN:-0}"
  case "$DRY_RUN" in
    1|true|TRUE|yes|YES) DRY_RUN=1 ;;
    *) DRY_RUN=0 ;;
  esac
  local arg
  for arg in "$@"; do
    case "$arg" in
      --dry-run) DRY_RUN=1 ;;
      -h|--help)
        fq_print_help
        exit 0
        ;;
      *)
        echo "[queue] unknown option: $arg (try --help)" >&2
        exit 2
        ;;
    esac
  done
}

# ---------------------------------------------------------------- init / inputs

# fq_slug <species> <drug> -> lowercase [a-z0-9] slug, identical to the
# historical Python re.sub(r"[^a-z0-9]+", "-", (sp + "-" + dr).lower()).strip("-")
# one-liner the queues used to compute slugs with. tr/sed only: string handling
# never needs the training interpreter (dry-run must work without one).
fq_slug() {
  printf '%s-%s' "$1" "$2" \
    | tr '[:upper:]' '[:lower:]' \
    | sed -e 's/[^a-z0-9][^a-z0-9]*/-/g' -e 's/^-//' -e 's/-$//'
}

# Resolve and validate the training interpreter into $PY.
#   explicit PYTHON=... -> validated (must resolve to an executable; real runs
#                          also prove it starts via --version)
#   no PYTHON, dry-run  -> no conda activation, no interpreter execution:
#                          existing conda env python (~/miniforge3/envs/amr),
#                          else PATH python, else repo .venv/bin/python
#                          (planning fallback so m4air can smoke-test)
#   no PYTHON, real run -> the remote conda env: source
#                          ~/miniforge3/etc/profile.d/conda.sh and
#                          conda activate amr (skipped when CONDA_DEFAULT_ENV is
#                          already set), then require a working 'python'.
#                          Missing conda or missing/broken interpreter is a
#                          clear non-zero failure — never a mid-queue surprise.
fq_resolve_py() {
  local cand
  if [ -n "${PYTHON:-}" ]; then
    cand="$PYTHON"
    case "$cand" in
      */*) ;;
      *) cand="$(command -v "$PYTHON" 2>/dev/null)" ;;
    esac
    if [ -z "$cand" ] || [ ! -x "$cand" ]; then
      echo "[queue] FAIL — PYTHON='${PYTHON}' is not an executable interpreter" >&2
      return 1
    fi
    if [ "$DRY_RUN" != 1 ] && ! "$cand" --version >/dev/null 2>&1; then
      echo "[queue] FAIL — PYTHON='${PYTHON}' does not run; fix the interpreter" >&2
      return 1
    fi
    PY="$cand"
    return 0
  fi
  if [ "$DRY_RUN" = 1 ]; then
    # planning only: never activate conda, never execute the interpreter
    for cand in "$HOME/miniforge3/envs/amr/bin/python" "$(command -v python 2>/dev/null)" ".venv/bin/python"; do
      if [ -n "$cand" ] && [ -x "$cand" ]; then
        PY="$cand"
        return 0
      fi
    done
    echo "[queue] FAIL — dry-run found no training interpreter (tried" \
      "~/miniforge3/envs/amr/bin/python, PATH python, .venv/bin/python); set PYTHON=..." >&2
    return 1
  fi
  # real run: the remote conda environment
  if [ -z "${CONDA_DEFAULT_ENV:-}" ]; then
    if [ ! -f "$HOME/miniforge3/etc/profile.d/conda.sh" ]; then
      echo "[queue] FAIL — conda init script missing: ~/miniforge3/etc/profile.d/conda.sh" \
        "(real runs need the miniforge3 'amr' env; or set PYTHON=... explicitly)" >&2
      return 1
    fi
    # shellcheck disable=SC1091
    if ! source "$HOME/miniforge3/etc/profile.d/conda.sh"; then
      echo "[queue] FAIL — could not source ~/miniforge3/etc/profile.d/conda.sh" >&2
      return 1
    fi
    if ! conda activate amr; then
      echo "[queue] FAIL — 'conda activate amr' failed" >&2
      return 1
    fi
  fi
  cand="$(command -v python 2>/dev/null)"
  if [ -z "$cand" ]; then
    echo "[queue] FAIL — no 'python' on PATH (CONDA_DEFAULT_ENV=${CONDA_DEFAULT_ENV:-unset});" \
      "set PYTHON=... explicitly" >&2
    return 1
  fi
  if ! "$cand" --version >/dev/null 2>&1; then
    echo "[queue] FAIL — resolved interpreter '$cand' does not run; fix the environment" >&2
    return 1
  fi
  PY="$cand"
  return 0
}

fq_init() {
  if [ -z "${FOLD:-}" ] || [ -z "${QUEUE_NAME:-}" ]; then
    echo "[queue] lib misuse: FOLD and QUEUE_NAME must be set before sourcing" >&2
    exit 2
  fi
  EXCL="data/processed/study_b_d179y_exclusion.csv"
  LOGDIR="logs"
  MARKDIR="$LOGDIR/${QUEUE_NAME}_done"
  LOCK="$LOGDIR/${QUEUE_NAME}.lock"
  DRIVER_LOG="$LOGDIR/${QUEUE_NAME}_driver.log"
  ARTIFACT_NAME="metrics_${FOLD}.csv"
  fq_resolve_py || return 1
  if [ "$DRY_RUN" = 1 ]; then
    echo "[dry-run] plan: fold=$FOLD queue=$QUEUE_NAME (no writes below are performed)"
    echo "[dry-run]   done markers=$MARKDIR/<job>.done  lock=$LOCK  driver-log=$DRIVER_LOG"
    echo "[dry-run]   interpreter=$PY (planning resolution; real runs use explicit PYTHON= or the conda env)"
    return 0  # zero side effects: no mkdir, no log, no lock
  fi
  mkdir -p "$LOGDIR" "$MARKDIR"
}

# Validate every training input (rerun_plan_2026-10-26.md §5.2 presence check)
# and the driver scripts a queue will launch. Fails closed in both modes.
fq_validate_inputs() {
  local missing=0 f
  local inputs=(
    "$EXCL"
    "data/processed/splits/${FOLD}.npz"
    "data/processed/allele_seqs.fa"
    "data/processed/amrfinder_variants.csv"
    "data/processed/audit_v3/g1_counts_with_clones.csv"
    "data/processed/audit_v3/labels_genome_drug.csv"
  )
  for f in "${inputs[@]}" "$@"; do
    if [ ! -s "$f" ]; then
      echo "[queue] MISSING input: $f (absent or 0-byte)" >&2
      missing=1
    fi
  done
  if [ "$missing" -ne 0 ]; then
    echo "[queue] input validation FAILED (fold=$FOLD) — aborting before any job" >&2
    return 1
  fi
  echo "[queue] inputs OK (fold=$FOLD, exclusion=$EXCL, splits=data/processed/splits/${FOLD}.npz)"
  return 0
}

# ---------------------------------------------------------------- lock

# flock -n when available; atomic mkdir + owner-pid fallback for macOS which
# has no flock(1). A dead owner's stale lock is stolen, not left wedged.
# AMR_LOCK_MODE pins the backend (auto|flock|mkdir).
fq_acquire_lock() {
  local mode="${AMR_LOCK_MODE:-auto}" owner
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

# ---------------------------------------------------------------- jobs

fq_arg() {  # fq_arg <flag> "$@" -> value of that flag
  local want="$1" prev="" a
  shift
  for a in "$@"; do
    if [ "$prev" = "$want" ]; then
      printf '%s\n' "$a"
      return 0
    fi
    prev="$a"
  done
  return 1
}

fq_job_artifact() {  # scan args for --out-dir; echo the expected artifact path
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

# Fail-closed command-shape guard: the job must name this fold, the D179Y
# exclusion, a single seed, and out/ckpt trees under results/<tier>_<FOLD>
# with matching tier stems — which makes writing the random trees impossible.
fq_assert_job_paths() {
  local name="$1" bad=0 outdir ckptdir foldv exclv seedsv stem ckstem
  shift
  if ! foldv="$(fq_arg --outer-fold "$@")" || [ "$foldv" != "$FOLD" ]; then
    echo "[queue] FAIL $name — --outer-fold must be exactly '$FOLD' (got '${foldv:-<none>}')" >&2
    bad=1
  fi
  if ! exclv="$(fq_arg --exclude-alleles "$@")" || [ "$exclv" != "$EXCL" ]; then
    echo "[queue] FAIL $name — --exclude-alleles must be exactly '$EXCL' (got '${exclv:-<none>}')" >&2
    bad=1
  fi
  if ! seedsv="$(fq_arg --seeds "$@")"; then
    echo "[queue] FAIL $name — missing --seeds (one process per seed required)" >&2
    bad=1
  else
    case "$seedsv" in
      ''|*[!0-9]*)
        echo "[queue] FAIL $name — --seeds must be a single seed (got '$seedsv')" >&2
        bad=1
        ;;
    esac
  fi
  outdir="$(fq_arg --out-dir "$@")" || outdir=""
  ckptdir="$(fq_arg --ckpt-dir "$@")" || ckptdir=""
  if [ -z "$outdir" ]; then
    echo "[queue] FAIL $name — job args carry no --out-dir; cannot verify artifact" >&2
    bad=1
  else
    case "$outdir" in
      results/*) ;;
      *)
        echo "[queue] FAIL $name — --out-dir must live under results/ (got '$outdir')" >&2
        bad=1
        ;;
    esac
    case "$outdir" in
      *..*)
        echo "[queue] FAIL $name — --out-dir must not contain '..' (got '$outdir')" >&2
        bad=1
        ;;
    esac
    stem="${outdir#results/}"
    stem="${stem%%/*}"
    case "$stem" in
      *"_${FOLD}") ;;
      *)
        echo "[queue] FAIL $name — --out-dir must live under results/<tier>_${FOLD}/ (got '$outdir')" >&2
        bad=1
        ;;
    esac
  fi
  if [ -z "$ckptdir" ]; then
    echo "[queue] FAIL $name — job args carry no --ckpt-dir (fold runs must pin the model tree)" >&2
    bad=1
  else
    ckstem="${ckptdir#models/}"
    ckstem="${ckstem%%/*}"
    if [ "$ckptdir" = "$ckstem" ] || [ -z "$ckstem" ]; then
      echo "[queue] FAIL $name — --ckpt-dir must live under models/ (got '$ckptdir')" >&2
      bad=1
    elif [ -n "$stem" ] && [ "$ckstem" != "$stem" ]; then
      echo "[queue] FAIL $name — --ckpt-dir '$ckptdir' must match the out tree stem '$stem'" >&2
      bad=1
    fi
  fi
  return "$bad"
}

fq_run_job() {
  local name="$1" artifact t0 t1 rc job_log
  shift
  if ! artifact="$(fq_job_artifact "$@")"; then
    if [ "$DRY_RUN" = 1 ]; then
      echo "[queue] FAIL $name — job args carry no --out-dir; cannot verify artifact" >&2
    else
      echo "[queue] FAIL $name — job args carry no --out-dir; cannot verify artifact" \
        | tee -a "$DRIVER_LOG"
    fi
    exit 1
  fi
  if ! fq_assert_job_paths "$name" "$@"; then
    if [ "$DRY_RUN" = 1 ]; then
      echo "[queue] FAIL $name — job command shape rejected; dry-run aborted" >&2
    else
      echo "[queue] FAIL $name — job command shape rejected; queue stopped" | tee -a "$DRIVER_LOG"
    fi
    exit 1
  fi
  if [ "$DRY_RUN" = 1 ]; then
    printf '[dry-run] WOULD RUN %s: ' "$name"
    printf '%q ' "$PY" "$@"
    printf '\n'
    printf '[dry-run]   out-dir=%s  artifact=%s  ckpt-dir=%s  job-log=%s/%s_%s.log\n' \
      "$(fq_arg --out-dir "$@")" "$artifact" "$(fq_arg --ckpt-dir "$@")" \
      "$LOGDIR" "$QUEUE_NAME" "$name"
    return 0
  fi
  if [ -f "$MARKDIR/$name.done" ]; then
    if [ -s "$artifact" ]; then
      echo "[queue] SKIP $name (done marker present; $artifact non-empty)" | tee -a "$DRIVER_LOG"
      return 0
    fi
    # stale/lying marker: artifact missing or 0 bytes -> drop it and rerun
    echo "[queue] STALE $name — done marker present but $artifact missing/empty; rerun" \
      | tee -a "$DRIVER_LOG"
    rm -f "$MARKDIR/$name.done"
  fi
  t0=$(date +%s)
  echo "[queue] START $name $(date '+%Y-%m-%dT%H:%M:%S%z')" | tee -a "$DRIVER_LOG"
  job_log="$LOGDIR/${QUEUE_NAME}_$name.log"
  # append per attempt: the previous FAIL scene stays in the log
  echo "==== attempt $(date '+%Y-%m-%dT%H:%M:%S%z') pid=$$ : $* ====" >>"$job_log"
  "$PY" "$@" >>"$job_log" 2>&1
  rc=$?
  t1=$(date +%s)
  if [ "$rc" -ne 0 ]; then
    echo "[queue] END $name rc=$rc wall=$((t1 - t0))s $(date '+%Y-%m-%dT%H:%M:%S%z')" \
      | tee -a "$DRIVER_LOG"
    echo "[queue] FAIL $name — queue stopped; fix, delete nothing, rerun this script to resume" \
      | tee -a "$DRIVER_LOG"
    exit "$rc"
  fi
  # rc=0 but 0-byte/missing artifact is a lying driver: never touch the marker
  if [ ! -s "$artifact" ]; then
    echo "[queue] FAIL $name — rc=0 but $artifact missing/empty; done marker NOT written" \
      | tee -a "$DRIVER_LOG"
    echo "[queue] FAIL $name — queue stopped; fix, delete nothing, rerun this script to resume" \
      | tee -a "$DRIVER_LOG"
    exit 1
  fi
  # done marker 先于 END 日志行：marker 是断点续传的唯一依据。先打 END 再
  # touch 的话，两行之间崩溃会让续跑把已完成任务整个重跑（GPU 小时级损失）；
  # 反向窗口（touch 后、END 前崩溃）只丢一行日志，任务不重跑。
  touch "$MARKDIR/$name.done"
  echo "[queue] END $name rc=$rc wall=$((t1 - t0))s $(date '+%Y-%m-%dT%H:%M:%S%z')" \
    | tee -a "$DRIVER_LOG"
}

# ---------------------------------------------------------------- merge / finish

# fq_run_merge <root>:<subglob> [...] — merge only metrics_<fold>.csv and
# preds_<fold>.csv under each results/<tier>_<fold> root. Fail-closed: any
# empty glob aborts with non-zero exit and NO ALL DONE line (ALL DONE is the
# autopilot/manual harvest trigger — never emit it on a partial merge).
# preds exception (evidenced NO_DATA only): a <=1-byte preds_<fold>.csv is a
# legal no-predictions artifact only when the sibling metrics_<fold>.csv is
# readable with >=1 row and every status exactly NO_DATA (the Kp-not-evaluable
# cell shape the real drivers emit: empty pred_rows -> 1-byte CSV). Such files
# are excluded from the concat; their count and paths are printed; a root
# whose preds are all NO_DATA gets a header-only merged table with the
# standard prediction columns (never a 1-byte file). Empty CSV, missing/
# empty metrics, non-NO_DATA statuses, or an empty glob still abort non-zero.
# metrics merge stays strict: plain concat, no NO_DATA special case.
fq_run_merge() {
  local spec root sub
  if [ "$DRY_RUN" = 1 ]; then
    echo "[dry-run] WOULD MERGE (fail-closed: empty glob -> non-zero, completion withheld):"
    for spec in "$@"; do
      root="${spec%%:*}"
      sub="${spec#*:}"
      echo "[dry-run]   ${root}/${sub}/metrics_${FOLD}.csv -> ${root}/metrics_${FOLD}.csv"
      echo "[dry-run]   ${root}/${sub}/preds_${FOLD}.csv -> ${root}/preds_${FOLD}.csv"
    done
    return 0
  fi
  # Fail-closed: any empty glob or bad NO_DATA evidence aborts non-zero with
  # NO ALL DONE line.
  "$PY" - "$FOLD" "$@" <<'EOF' || { echo "[queue] MERGE FAILED — empty glob, bad NO_DATA evidence, or unreadable input; completion withheld" | tee -a "$DRIVER_LOG"; exit 1; }
import glob
import sys
from pathlib import Path

import pandas as pd

# Standard prediction columns (scripts/ft_01|ft_02|ft_03 pred_rows): used only
# for the all-NO_DATA header-only merged table — never write a 1-byte preds.
PRED_COLS = [
    "outer_fold",
    "seed",
    "species",
    "drug",
    "genome_id",
    "group_id",
    "carries_excluded_allele",
    "y_true",
    "y_prob",
]

fold = sys.argv[1]
errors = []
for spec in sys.argv[2:]:
    root, sub = spec.split(":", 1)
    base = root.rstrip("/").rsplit("/", 1)[-1]
    if "/" not in root or not base.endswith("_" + fold):
        errors.append(f"refusing non-fold merge root: {spec}")
        continue
    for name in (f"metrics_{fold}.csv", f"preds_{fold}.csv"):
        pattern = f"{root}/{sub}/{name}"
        files = sorted(glob.glob(pattern))
        if not files:
            errors.append(f"empty glob: {pattern} -> {root}/{name}")
            continue
        if name.startswith("preds_"):
            # Evidenced-NO_DATA contract (see header comment): a <=1-byte preds
            # file is legal only with sibling metrics rows all status=NO_DATA.
            # Anything else stays a hard error — never silently dropped.
            err_before = len(errors)
            frames, nodata = [], []
            for f in files:
                if Path(f).stat().st_size > 1:
                    frames.append(pd.read_csv(f))
                    continue
                mfile = Path(f).parent / f"metrics_{fold}.csv"
                if not mfile.is_file():
                    errors.append(f"1-byte preds {f}: missing metrics evidence {mfile}")
                    continue
                mdf = pd.read_csv(mfile)
                if "status" not in mdf.columns:
                    errors.append(f"1-byte preds {f}: {mfile} has no 'status' column")
                    continue
                if len(mdf) == 0:
                    errors.append(f"1-byte preds {f}: {mfile} has 0 rows (no NO_DATA evidence)")
                    continue
                if not mdf["status"].eq("NO_DATA").all():
                    other = sorted({str(s) for s in mdf["status"] if s != "NO_DATA"})
                    errors.append(
                        f"1-byte preds {f}: {mfile} statuses not all NO_DATA (others: {other})"
                    )
                    continue
                nodata.append(f)
            if len(errors) > err_before:
                continue  # fail-closed: never write a partial preds merge
            if nodata:
                print(f"[merge] NO_DATA preds excluded from {root}/{name}: {len(nodata)} file(s)")
                for p in nodata:
                    print(f"[merge]   NO_DATA {p}")
            if frames:
                df = pd.concat(frames, ignore_index=True)
            else:
                # all preds under this root are evidenced NO_DATA: emit the
                # standard header only (0 rows) instead of a 1-byte file
                df = pd.DataFrame(columns=PRED_COLS)
                print(f"[merge] all {len(nodata)} preds NO_DATA -> header-only empty table")
        else:
            # metrics merge stays strict: plain concat, no NO_DATA special case
            df = pd.concat([pd.read_csv(f) for f in files], ignore_index=True)
        out = Path(root) / name
        out.parent.mkdir(parents=True, exist_ok=True)
        df.to_csv(out, index=False)
        print(f"[merge] {len(files)} files -> {out} rows={len(df)}")
if errors:
    for e in errors:
        print(f"[merge] ERROR {e}", file=sys.stderr)
    print(f"[merge] FAILED: {len(errors)} empty glob(s)/bad NO_DATA evidence", file=sys.stderr)
    sys.exit(1)
EOF
}

fq_finish() {
  if [ "$DRY_RUN" = 1 ]; then
    echo "[queue] DRY-RUN OK ($QUEUE_NAME fold=$FOLD) — inputs and command shapes valid;" \
      "no training, no merge, no done marker, no completion line"
    return 0
  fi
  echo "[queue] ALL DONE $(date '+%Y-%m-%dT%H:%M:%S%z')" | tee -a "$DRIVER_LOG"
}
