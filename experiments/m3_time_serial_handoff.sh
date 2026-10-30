#!/usr/bin/env bash
# Let in-flight jobs finish, then resume remaining m3 time jobs serially.
set -uo pipefail
cd "$(dirname "$0")/.."

for pid in "$@"; do
  while kill -0 "$pid" 2>/dev/null; do
    sleep 30
  done
done

for spec in \
  "ftt4_klebsiella-pneumoniae-piperacillin-tazobactam_s42:results/ft_tier4_time/klebsiella-pneumoniae-piperacillin-tazobactam/s42/metrics_time.csv" \
  "ftt4_klebsiella-pneumoniae-meropenem_s44:results/ft_tier4_time/klebsiella-pneumoniae-meropenem/s44/metrics_time.csv"
do
  job="${spec%%:*}"
  artifact="${spec#*:}"
  if [ ! -s "$artifact" ]; then
    echo "missing artifact: $artifact" >&2
    exit 1
  fi
  touch "logs/ft_queue_m3_time_done/${job}.done"
done

MAX_WORKERS=1 bash experiments/ft_worker_m3_time.sh >> logs/ft_worker_m3_time_serial.log 2>&1 &&
  ~/miniforge3/envs/amr/bin/python scripts/24_ft_paired_delta.py --family ft_tier1_time >> logs/ft_tier1_time_delta.log 2>&1 &&
  ~/miniforge3/envs/amr/bin/python scripts/24_ft_paired_delta.py --family ft_tier4_time >> logs/ft_tier4_time_delta.log 2>&1
