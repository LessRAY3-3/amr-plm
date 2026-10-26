#!/usr/bin/env bash
# Stage-6 G4 time-fold fine-tuning queue — win4070 (RTX 4070 8G), serial nohup.
#
# P1 补全 (rerun_plan_2026-10-26.md §5): the frozen `time` outer fold
# (train ≤2017 / test 2018–2023), which as-executed G4 (random only) never
# covered. Never writes the random trees (results/ft01|ft02|ft03,
# models/ft01|ft02|ft03) or the frozen splits.
#
# Jobs (single GPU, never parallel — AGENTS.md win4070 role):
#   1) ft_03 multitask: 3 seeds x D179Y allele-subset exclusion ON
#      (+ CASE_ONLY CAZ-AVI heads for the RQ5 joint table), one process per seed
#   2) ft_01 LoRA-600M: 5 cells x 3 seeds, exclusion ON, --confirm-lora-targets
#   3) ft_02 fullFT-300M: 5 cells x 3 seeds, exclusion ON, --no-save-backbone
# Every job passes --outer-fold time plus explicit --exclude-alleles,
# --out-dir results/<tier>_time/... and --ckpt-dir models/<tier>_time.
#
# Hardened queue semantics live in experiments/ft_queue_fold_lib.sh (same
# contract as experiments/ft_queue.sh: lock + stale-lock steal, done marker
# only over a non-empty artifact, stale-marker rerun, fail-stop, fail-closed
# merge over metrics_time.csv/preds_time.csv, ALL DONE only after verified
# success). Resume = rerun this script. Merge is fail-closed: any empty glob
# aborts with non-zero exit and the queue does NOT print ALL DONE.
#
# Config (env): PYTHON=interpreter (validated); AMR_LOCK_MODE=auto|flock|mkdir;
#   DRY_RUN=1 (= --dry-run: no conda activation, no interpreter exec).
#   Without PYTHON: real runs resolve via the remote conda env 'amr' (missing
#   conda/interpreter = clear non-zero failure); dry-run plans with a conda env
#   python or the repo .venv/bin/python. Slugs come from fq_slug (tr/sed), so
#   dry-run never needs the training interpreter.
#
# Usage (win4070, after the family queue completes):
#   nohup bash experiments/ft_queue_time.sh > logs/ft_queue_time_launch.log 2>&1 &
#   bash experiments/ft_queue_time.sh --dry-run    # input + command smoke
set -uo pipefail
cd "$(dirname "$0")/.."

FOLD="time"
QUEUE_NAME="ft_queue_time"
QUEUE_DESC="G4 time-fold serial fine-tuning queue for win4070 (ft03 + ft01 + ft02)."
HELP_JOBS="  1) ft_03 multitask (tier 5): 3 seeds x 19 heads (17 G1 + CAZ-AVI CASE_ONLY), one process per seed
  2) ft_01 LoRA-600M (tier 2): 5 G4 cells x 3 seeds
  3) ft_02 fullFT-300M (tier 3): 5 G4 cells x 3 seeds"
HELP_RUN="  cd ~/amr-plm && nohup bash experiments/ft_queue_time.sh > logs/ft_queue_time_launch.log 2>&1 &"
# shellcheck source=ft_queue_fold_lib.sh
source "$(dirname "$0")/ft_queue_fold_lib.sh"

fq_parse_args "$@"
fq_init || exit 1
fq_validate_inputs \
  scripts/ft_03_multitask_ordinal.py \
  scripts/ft_01_lora_esmc600m.py \
  scripts/ft_02_fullft_esmc300m.py || exit 1
fq_acquire_lock || exit 1

# ---- G4 5-cell panel (same as ft_queue.sh FT01_CELLS) ----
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

# ---- Phase 1: ft_03 multitask (one process per seed = resume unit) ----
for seed in 42 43 44; do
  fq_run_job "ft03_s$seed" scripts/ft_03_multitask_ordinal.py \
    --seeds "$seed" \
    --outer-fold "$FOLD" \
    --exclude-alleles "$EXCL" \
    --extra-drugs "ceftazidime/avibactam" \
    --out-dir "results/ft03_${FOLD}/s$seed" \
    --ckpt-dir "models/ft03_${FOLD}"
done

# ---- Phase 2: ft_01 LoRA-600M 5 cells x 3 seeds ----
for cell in "${FT01_CELLS[@]}"; do
  sp="${cell%%|*}"
  dr="${cell##*|}"
  slug="$(fq_slug "$sp" "$dr")"
  for seed in 42 43 44; do
    fq_run_job "ft01_${slug}_s$seed" scripts/ft_01_lora_esmc600m.py \
      --seeds "$seed" \
      --outer-fold "$FOLD" \
      --species "$sp" --drugs "$dr" \
      --exclude-alleles "$EXCL" --confirm-lora-targets \
      --out-dir "results/ft01_${FOLD}/$slug/s$seed" \
      --ckpt-dir "models/ft01_${FOLD}"
  done
done

# ---- Phase 3: ft_02 fullFT-300M 5 cells x 3 seeds (G4 tier 3) ----
for cell in "${FT01_CELLS[@]}"; do
  sp="${cell%%|*}"
  dr="${cell##*|}"
  slug="$(fq_slug "$sp" "$dr")"
  for seed in 42 43 44; do
    fq_run_job "ft02_${slug}_s$seed" scripts/ft_02_fullft_esmc300m.py \
      --seeds "$seed" \
      --outer-fold "$FOLD" \
      --species "$sp" --drugs "$dr" \
      --exclude-alleles "$EXCL" --no-save-backbone \
      --out-dir "results/ft02_${FOLD}/$slug/s$seed" \
      --ckpt-dir "models/ft02_${FOLD}"
  done
done

# ---- Merge per-seed / per-cell outputs into per-fold tables ----
# Reads only metrics_time.csv / preds_time.csv; empty glob -> non-zero and
# no ALL DONE.
fq_run_merge \
  "results/ft03_${FOLD}:s*" \
  "results/ft01_${FOLD}:*/s*" \
  "results/ft02_${FOLD}:*/s*"

fq_finish
