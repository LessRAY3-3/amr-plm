#!/usr/bin/env bash
# Second (tail-order) worker for the LoRA-6B stretch queue (2026-10-31).
#
# Throughput-only scheduling change, zero hyperparameter change: runs the
# TAIL cells of the ft_queue_m3_lora6b.sh task universe in reverse order
# (ertapenem x3, then ceftazidime x3) in parallel with the serial queue,
# which works head-first (meropenem -> pip-tazo -> aztreonam -> ceftazidime
# -> ertapenem). Coordination via the queue skip contract: a job is skipped
# when its done marker AND a non-empty results/ft_lora6b/<slug>/s<seed>/
# metrics_random.csv are present; on success this worker touches the same
# marker, so the serial queue skips whatever it finds finished. argv is
# byte-identical to the queue jobs (tier2 LoRA contract + --model esmc-6b).
# Fail-stop: first non-zero exit leaves evidence in the job log and stops
# this worker only (the serial queue keeps running and will cover any gap).
set -u
cd ~/amr-plm || exit 1
PY="$HOME/miniforge3/envs/amr/bin/python"
EXCL="data/processed/study_b_d179y_exclusion.csv"
# 2026-10-31: cap the MPS allocator at 1x RAM (same infra fix as the queue).
export PYTORCH_MPS_HIGH_WATERMARK_RATIO=1.0
export PYTORCH_MPS_LOW_WATERMARK_RATIO=0.7
MARKDIR="logs/ft_lora6b_done"
ARTIFACT_NAME="metrics_random.csv"

run_job() {  # $1=jobname $2=slug $3=seed $4=species $5=drug
  local name="$1" slug="$2" seed="$3" sp="$4" dr="$5"
  local out="results/ft_lora6b/$slug/s$seed"
  local log="logs/ft_lora6b_$name.log"
  if [[ -f "$MARKDIR/$name.done" && -s "$out/$ARTIFACT_NAME" ]]; then
    echo "[tail] SKIP $name (marker + artifact present) $(date -Iseconds)" >> "$log"
    return 0
  fi
  echo "[tail] START $name $(date -Iseconds)" >> "$log"
  "$PY" scripts/ft_01_lora_esmc600m.py \
    --seeds "$seed" \
    --species "$sp" --drugs "$dr" \
    --model esmc-6b \
    --batch-size 16 --grad-accum 1 \
    --exclude-alleles "$EXCL" --confirm-lora-targets \
    --out-dir "$out" \
    --ckpt-dir "models/ft_lora6b" >> "$log" 2>&1
  local rc=$?
  echo "[tail] END $name rc=$rc $(date -Iseconds)" >> "$log"
  [[ $rc -eq 0 && -s "$out/$ARTIFACT_NAME" ]] || exit 1
  touch "$MARKDIR/$name.done"
  echo "[tail] DONE-MARKED $name $(date -Iseconds)" >> "$log"
}

run_job "ftl6b_klebsiella-pneumoniae-ertapenem_s42" klebsiella-pneumoniae-ertapenem 42 "Klebsiella pneumoniae" ertapenem
run_job "ftl6b_klebsiella-pneumoniae-ertapenem_s43" klebsiella-pneumoniae-ertapenem 43 "Klebsiella pneumoniae" ertapenem
run_job "ftl6b_klebsiella-pneumoniae-ertapenem_s44" klebsiella-pneumoniae-ertapenem 44 "Klebsiella pneumoniae" ertapenem
run_job "ftl6b_escherichia-coli-ceftazidime_s42" escherichia-coli-ceftazidime 42 "Escherichia coli" ceftazidime
run_job "ftl6b_escherichia-coli-ceftazidime_s43" escherichia-coli-ceftazidime 43 "Escherichia coli" ceftazidime
run_job "ftl6b_escherichia-coli-ceftazidime_s44" escherichia-coli-ceftazidime 44 "Escherichia coli" ceftazidime
echo "[tail] ALL DONE $(date -Iseconds)"
