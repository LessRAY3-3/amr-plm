#!/usr/bin/env bash
# Stage-6 G4 time-fold economics tiers — m3max MPS 专用（64G 统一内存 + Apple MPS）。
#
# P1 补全 (rerun_plan_2026-10-26.md §5): the frozen `time` outer fold
# (train ≤2017 / test 2018–2023) for the two m3max tiers. Never writes the
# random trees (results/ft_tier1|ft_tier4, models/ft_tier1|ft_tier4) or the
# frozen splits.
#
# Jobs (serial nohup; single-process reliable path like ft_queue_m3.sh — no
# ft_worker2-style duplex, mutual exclusion is not traded for throughput;
# MPS shared — never run other heavy jobs alongside):
#   Phase A) tier 1 frozen-600M+head: 5 cells x 3 seeds, exclusion ON
#   Phase B) tier 4 fullFT-600M:      5 cells x 3 seeds, exclusion ON
# Every job passes --outer-fold time plus explicit --exclude-alleles,
# --out-dir results/ft_tier<N>_time/... and --ckpt-dir models/ft_tier<N>_time.
#
# Hardened queue semantics live in experiments/ft_queue_fold_lib.sh (same
# contract as experiments/ft_queue.sh: lock + stale-lock steal, done marker
# only over a non-empty artifact, stale-marker rerun, fail-stop, fail-closed
# merge over metrics_time.csv/preds_time.csv, ALL DONE only after verified
# success). Resume = rerun this script. Merge is fail-closed: any empty glob
# aborts with non-zero exit and the queue does NOT print ALL DONE.
#
# Locks/markers are per queue (logs/ft_queue_m3_time.*) so one operator can
# keep the family and time queues apart; run only ONE fold queue at a time on
# m3max (shared MPS).
#
# Config (env): PYTHON=interpreter (validated); AMR_LOCK_MODE=auto|flock|mkdir;
#   DRY_RUN=1 (= --dry-run: no conda activation, no interpreter exec).
#   Without PYTHON: real runs resolve via the remote conda env 'amr' (missing
#   conda/interpreter = clear non-zero failure); dry-run plans with a conda env
#   python or the repo .venv/bin/python. Slugs come from fq_slug (tr/sed), so
#   dry-run never needs the training interpreter.
#
# Usage (m3max, after the family queue completes):
#   nohup bash experiments/ft_queue_m3_time.sh > logs/ft_queue_m3_time_launch.log 2>&1 &
#   bash experiments/ft_queue_m3_time.sh --dry-run    # input + command smoke
set -uo pipefail
cd "$(dirname "$0")/.."

FOLD="time"
QUEUE_NAME="ft_queue_m3_time"
QUEUE_DESC="G4 time-fold serial tier1/tier4 queue for m3max (MPS)."
HELP_JOBS="  Phase A) tier 1 frozen-600M+head (G4 tier 1): 5 G4 cells x 3 seeds
  Phase B) tier 4 fullFT-600M (G4 tier 4):      5 G4 cells x 3 seeds"
HELP_RUN="  cd ~/amr-plm && nohup bash experiments/ft_queue_m3_time.sh > logs/ft_queue_m3_time_launch.log 2>&1 &"
# shellcheck source=ft_queue_fold_lib.sh
source "$(dirname "$0")/ft_queue_fold_lib.sh"

fq_parse_args "$@"
fq_init || exit 1
fq_validate_inputs scripts/ft_02_fullft_esmc300m.py || exit 1
fq_acquire_lock || exit 1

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

# ---- Phase A: tier 1 frozen-600M+head 5 cells x 3 seeds (G4 tier 1) ----
for cell in "${FT01_CELLS[@]}"; do
  sp="${cell%%|*}"
  dr="${cell##*|}"
  slug="$(fq_slug "$sp" "$dr")"
  for seed in 42 43 44; do
    fq_run_job "ftt1_${slug}_s$seed" scripts/ft_02_fullft_esmc300m.py \
      --seeds "$seed" \
      --outer-fold "$FOLD" \
      --species "$sp" --drugs "$dr" \
      --exclude-alleles "$EXCL" \
      --frozen-head-only --model esmc-600m --no-save-backbone \
      --out-dir "results/ft_tier1_${FOLD}/$slug/s$seed" \
      --ckpt-dir "models/ft_tier1_${FOLD}"
  done
done

# ---- Phase B: tier 4 fullFT-600M 5 cells x 3 seeds (G4 tier 4) ----
for cell in "${FT01_CELLS[@]}"; do
  sp="${cell%%|*}"
  dr="${cell##*|}"
  slug="$(fq_slug "$sp" "$dr")"
  for seed in 42 43 44; do
    fq_run_job "ftt4_${slug}_s$seed" scripts/ft_02_fullft_esmc300m.py \
      --seeds "$seed" \
      --outer-fold "$FOLD" \
      --species "$sp" --drugs "$dr" \
      --exclude-alleles "$EXCL" \
      --full-finetune --model esmc-600m --no-save-backbone \
      --batch-size 16 --grad-accum 1 --compile \
      --out-dir "results/ft_tier4_${FOLD}/$slug/s$seed" \
      --ckpt-dir "models/ft_tier4_${FOLD}"
  done
done

# ---- Merge per-seed / per-cell outputs into per-fold tables ----
# Reads only metrics_time.csv / preds_time.csv; empty glob -> non-zero and
# no ALL DONE.
fq_run_merge \
  "results/ft_tier1_${FOLD}:*/s*" \
  "results/ft_tier4_${FOLD}:*/s*"

fq_finish
