#!/usr/bin/env bash
# m3max tier4 双工队列（2 workers 并发，marker resume，fail-stop）。
# 由 2026-10-20 双工 A/B 测试催生：2 并发吞吐 = 3.0 epoch/h vs 串行 2.14（1.4x）。
# 与 ft_queue_m3.sh 的差异：Phase B 任务两两并发；其余语义（marker/FAIL/merge）不变。
set -uo pipefail
cd "$(dirname "$0")/.."

source ~/miniforge3/etc/profile.d/conda.sh && conda activate amr
PY=python
EXCL="data/processed/study_b_d179y_exclusion.csv"
LOGDIR="logs"
MARKDIR="$LOGDIR/ft_queue_m3_done"
DRIVER_LOG="$LOGDIR/ft_worker2_driver.log"
mkdir -p "$LOGDIR" "$MARKDIR"
MAX_WORKERS=2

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
  [ -f "$MARKDIR/$name.done" ] && return 0
  local cmd; cmd="$(job_cmd "$name")"
  echo "[worker2] START $name $(date '+%F %T')" | tee -a "$DRIVER_LOG"
  eval "$PY" $cmd > "$LOGDIR/ft_queue_$name.log" 2>&1
  local rc=$?
  echo "[worker2] END $name rc=$rc $(date '+%F %T')" | tee -a "$DRIVER_LOG"
  if [ $rc -ne 0 ]; then
    echo "[worker2] FAIL $name — queue stopped; fix, then rerun this script" | tee -a "$DRIVER_LOG"
    touch "$LOGDIR/ft_worker2_FAIL"
    exit $rc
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
  while [ "$(jobs -rp | wc -l)" -ge "$MAX_WORKERS" ]; do
    wait -n || true
    [ -f "$LOGDIR/ft_worker2_FAIL" ] && { wait; exit 1; }
  done
  run_one "$name" &
done
wait

if [ ! -f "$LOGDIR/ft_worker2_FAIL" ]; then
  "$PY" - <<'EOF'
import glob
from pathlib import Path
import pandas as pd
for pat, out in [
    ("results/ft_tier4/*/s*/metrics_random.csv", "results/ft_tier4/metrics_random.csv"),
    ("results/ft_tier4/*/s*/preds_random.csv", "results/ft_tier4/preds_random.csv"),
]:
    files = sorted(glob.glob(pat))
    if files:
        pd.concat([pd.read_csv(f) for f in files], ignore_index=True).to_csv(out, index=False)
        print(f"[merge] {len(files)} -> {out}")
EOF
  echo "[worker2] ALL DONE $(date '+%F %T')" | tee -a "$DRIVER_LOG"
fi
