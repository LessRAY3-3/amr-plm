#!/usr/bin/env bash
# win4070 tier4 time-fold offload worker (2026-10-30, G4 time queue P1).
#
# Runs the ceftazidime + ertapenem tier4 fullFT-600M time jobs that
# experiments/ft_queue_m3_time.sh would otherwise run serially on m3max,
# with the IDENTICAL per-job argv (tier4: --full-finetune --model esmc-600m
# --batch-size 16 --grad-accum 1 --compile --no-save-backbone; EXCL
# contract unchanged). Scheduling only — no hyperparameter changes.
#
# After each seed finishes, results/ft_tier4_time/<slug>/s<seed>/ is rsynced
# to m3max and only then the queue done-marker
# logs/ft_queue_m3_time_done/ftt4_<slug>_s<seed>.done is created there, so
# the m3 serial queue (marker + non-empty metrics_time.csv skip contract)
# never re-runs a finished seed. Fail-stop: first non-zero job exit or
# failed sync stops the loop with evidence in the per-job log.
#
# Runs unattended: m4air is not needed for sync (4070 -> m3max direct ssh).
set -u
# 2026-10-31: allocator-only fix after ertapenem s42 fragmentation OOM
# (1.45 GiB reserved-but-unallocated; no argv/hyperparameter change).
export PYTORCH_CUDA_ALLOC_CONF=expandable_segments:True
cd ~/amr-plm || exit 1
M3="leisirui@leisiruideMacBook-Pro.local"
PY="$HOME/miniforge3/envs/amr/bin/python"
EXCL="data/processed/study_b_d179y_exclusion.csv"

sync_seed() {  # $1=slug $2=seed $3=jobname
  local i
  for i in 1 2 3 4 5; do
    rsync -az --timeout=120 "results/ft_tier4_time/$1/s$2/" \
      "$M3:amr-plm/results/ft_tier4_time/$1/s$2/" && break
    echo "[worker] SYNC retry $i for $3" >&2
    sleep 60
  done
  rsync -az --timeout=120 "results/ft_tier4_time/$1/s$2/" \
    "$M3:amr-plm/results/ft_tier4_time/$1/s$2/" || return 1
  ssh -o ConnectTimeout=15 "$M3" \
    "test -s amr-plm/results/ft_tier4_time/$1/s$2/metrics_time.csv && touch amr-plm/logs/ft_queue_m3_time_done/$3.done"
}

run_seed() {  # $1=slug $2=seed $3=species $4=drug $5=jobname
  local log="logs/ft_queue_time_$5.log"
  if ssh -o ConnectTimeout=15 "$M3" "test -f amr-plm/logs/ft_queue_m3_time_done/$5.done" 2>/dev/null; then
    echo "[worker] SKIP $5 (done marker already on m3) $(date -Iseconds)" >> "$log"
    return 0
  fi
  echo "[worker] START $5 $(date -Iseconds)" >> "$log"
  "$PY" scripts/ft_02_fullft_esmc300m.py \
    --seeds "$2" --outer-fold time \
    --species "$3" --drugs "$4" \
    --exclude-alleles "$EXCL" \
    --full-finetune --model esmc-600m --no-save-backbone \
    --batch-size 16 --grad-accum 1 --compile \
    --out-dir "results/ft_tier4_time/$1/s$2" \
    --ckpt-dir "models/ft_tier4_time" >> "$log" 2>&1
  local rc=$?
  echo "[worker] END $5 rc=$rc $(date -Iseconds)" >> "$log"
  [ "$rc" -eq 0 ] || exit "$rc"
  sync_seed "$1" "$2" "$5" || { echo "[worker] SYNC FAIL $5" >> "$log"; exit 1; }
  echo "[worker] SYNCED $5 $(date -Iseconds)" >> "$log"
}

# Wait for the smoke job (ceftazidime s42, launched 2026-10-30 23:18 CST).
SMOKE_PID=210669
while kill -0 "$SMOKE_PID" 2>/dev/null; do sleep 300; done
sync_seed escherichia-coli-ceftazidime 42 ftt4_escherichia-coli-ceftazidime_s42 \
  || { echo "[worker] SYNC FAIL smoke s42" >> logs/ft_queue_time_ftt4_escherichia-coli-ceftazidime_s42.log; exit 1; }
echo "[worker] SYNCED smoke s42 $(date -Iseconds)" >> logs/ft_queue_time_ftt4_escherichia-coli-ceftazidime_s42.log

run_seed escherichia-coli-ceftazidime 43 "Escherichia coli" ceftazidime ftt4_escherichia-coli-ceftazidime_s43
run_seed escherichia-coli-ceftazidime 44 "Escherichia coli" ceftazidime ftt4_escherichia-coli-ceftazidime_s44
run_seed klebsiella-pneumoniae-ertapenem 42 "Klebsiella pneumoniae" ertapenem ftt4_klebsiella-pneumoniae-ertapenem_s42
run_seed klebsiella-pneumoniae-ertapenem 43 "Klebsiella pneumoniae" ertapenem ftt4_klebsiella-pneumoniae-ertapenem_s43
run_seed klebsiella-pneumoniae-ertapenem 44 "Klebsiella pneumoniae" ertapenem ftt4_klebsiella-pneumoniae-ertapenem_s44
echo "[worker] ALL DONE $(date -Iseconds)"
