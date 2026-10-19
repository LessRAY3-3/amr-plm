#!/usr/bin/env bash
# C-line extended zero-shot driver: serial GPU queue (single-card red line).
set -euo pipefail
source ~/miniforge3/etc/profile.d/conda.sh
conda activate amr
cd ~/amr-plm
echo "[driver] start $(date -Is) gpu=RTX4070-8G serial"
python scripts/zs_03_ext_zero_shot.py score --model esmc-600m --assay all --device cuda
python scripts/zs_03_ext_zero_shot.py score --model esm2-650m --assay all --device cuda
python scripts/zs_03_ext_zero_shot.py stats --scores-dir results/zero_shot_extended --n-boot 1000 --seed 20261015
echo "[driver] ALL_DONE $(date -Is)"
