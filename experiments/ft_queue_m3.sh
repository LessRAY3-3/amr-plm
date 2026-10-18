#!/usr/bin/env bash
# Stage-6 G4 经济学欠账两档 — m3max MPS 专用（64G 统一内存 + Apple MPS）。
#
# Jobs (serial nohup; MPS shared — never run other heavy jobs alongside):
#   Phase A) tier 1 frozen-600M+head: 5 cells x 3 seeds, exclusion ON
#   Phase B) tier 4 fullFT-600M:      5 cells x 3 seeds, exclusion ON
# Resume = rerun this script: every job with logs/ft_queue_m3_done/<name>.done
# is skipped; on the first failure the queue stops (fix, delete nothing, rerun).
#
# Usage (m3max only):
#   cd ~/amr-plm && nohup bash experiments/ft_queue_m3.sh \
#     > logs/ft_queue_m3_driver.log 2>&1 &
set -uo pipefail
cd "$(dirname "$0")/.."

if [[ -z "${CONDA_DEFAULT_ENV:-}" ]]; then
  # shellcheck disable=SC1091
  source ~/miniforge3/etc/profile.d/conda.sh && conda activate amr
fi
PY="${PYTHON:-python}"
EXCL="data/processed/study_b_d179y_exclusion.csv"
LOGDIR="logs"
MARKDIR="$LOGDIR/ft_queue_m3_done"
mkdir -p "$LOGDIR" "$MARKDIR"
DRIVER_LOG="$LOGDIR/ft_queue_m3_driver.log"

# ---- G4 tier-1/4 shared 5-cell panel (same as ft_queue.sh FT01_CELLS) ----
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
  local t0 t1 rc
  t0=$(date +%s)
  echo "[queue] START $name $(date "+%Y-%m-%dT%H:%M:%S%z")" | tee -a "$DRIVER_LOG"
  "$PY" "$@" >"$LOGDIR/ft_queue_$name.log" 2>&1
  rc=$?
  t1=$(date +%s)
  echo "[queue] END $name rc=$rc wall=$((t1 - t0))s $(date "+%Y-%m-%dT%H:%M:%S%z")" | tee -a "$DRIVER_LOG"
  if [[ $rc -ne 0 ]]; then
    echo "[queue] FAIL $name — queue stopped; rerun this script to resume" \
      | tee -a "$DRIVER_LOG"
    exit "$rc"
  fi
  touch "$MARKDIR/$name.done"
}

# ---- Phase A: tier 1 frozen-600M+head 5 cells x 3 seeds (G4 tier 1) ----
for cell in "${FT01_CELLS[@]}"; do
  sp="${cell%%|*}"
  dr="${cell##*|}"
  slug="$("$PY" -c 'import re,sys;print(re.sub(r"[^a-z0-9]+", "-", (sys.argv[1] + "-" + sys.argv[2]).lower()).strip("-"))' "$sp" "$dr")"
  for seed in 42 43 44; do
    run_job "ftt1_${slug}_s$seed" scripts/ft_02_fullft_esmc300m.py \
      --seeds "$seed" \
      --species "$sp" --drugs "$dr" \
      --exclude-alleles "$EXCL" \
      --frozen-head-only --model esmc-600m --no-save-backbone \
      --out-dir "results/ft_tier1/$slug/s$seed"
  done
done

# ---- Phase B: tier 4 fullFT-600M 5 cells x 3 seeds (G4 tier 4) ----
for cell in "${FT01_CELLS[@]}"; do
  sp="${cell%%|*}"
  dr="${cell##*|}"
  slug="$("$PY" -c 'import re,sys;print(re.sub(r"[^a-z0-9]+", "-", (sys.argv[1] + "-" + sys.argv[2]).lower()).strip("-"))' "$sp" "$dr")"
  for seed in 42 43 44; do
    run_job "ftt4_${slug}_s$seed" scripts/ft_02_fullft_esmc300m.py \
      --seeds "$seed" \
      --species "$sp" --drugs "$dr" \
      --exclude-alleles "$EXCL" \
      --full-finetune --model esmc-600m --no-save-backbone \
      --batch-size 16 --grad-accum 1 --no-gradient-checkpointing \
      --out-dir "results/ft_tier4/$slug/s$seed"
  done
done

# ---- Merge per-seed / per-cell outputs into per-fold tables ----
"$PY" - <<'EOF'
import glob
from pathlib import Path

import pandas as pd

PAIRS = [
    ("results/ft_tier1/*/s*/metrics_random.csv", "results/ft_tier1/metrics_random.csv"),
    ("results/ft_tier1/*/s*/preds_random.csv", "results/ft_tier1/preds_random.csv"),
    ("results/ft_tier4/*/s*/metrics_random.csv", "results/ft_tier4/metrics_random.csv"),
    ("results/ft_tier4/*/s*/preds_random.csv", "results/ft_tier4/preds_random.csv"),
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

echo "[queue] ALL DONE $(date "+%Y-%m-%dT%H:%M:%S%z")" | tee -a "$DRIVER_LOG"
