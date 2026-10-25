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
  local cmd slug
  slug="${name#ftt4_}"; slug="${slug%_s*}"
  # (a) job_cmd 失败（slug 不在 case 表）或空命令绝不能进 eval：空命令会跑
  # `python` 秒退 rc=0，产假 done marker 且不重跑（2026-10 终审修复）。
  if ! cmd="$(job_cmd "$name")" || [ -z "$cmd" ]; then
    echo "[worker2] FAIL $name — job_cmd produced no command (slug=$slug); queue stopped" | tee -a "$DRIVER_LOG"
    touch "$LOGDIR/ft_worker2_FAIL"
    exit 1
  fi
  # (c) eval 字符串拼接安全说明 + 基础防护（输入已知安全）：
  # cmd 全部来自 job_cmd 的固定 case 表——脚本路径字面量 + 表内 species/drug
  # 字面量 + 数字 seed（for seed in 42 43 44）；name/slug 源自 FT01_CELLS
  # 常量表与 slugify，无外部输入。防护属纵深防御而非信任边界：cmd 必须命中
  # 白名单脚本前缀且不含 shell 元字符才允许 eval。
  case "$cmd" in
    scripts/ft_02_fullft_esmc300m.py\ *) ;;
    *)
      echo "[worker2] FAIL $name — cmd not on whitelist prefix; queue stopped" | tee -a "$DRIVER_LOG"
      touch "$LOGDIR/ft_worker2_FAIL"
      exit 1;;
  esac
  _meta_re='[$`;&|<>()]'
  if [[ "$cmd" =~ $_meta_re ]]; then
    echo "[worker2] FAIL $name — metacharacters in cmd; queue stopped" | tee -a "$DRIVER_LOG"
    touch "$LOGDIR/ft_worker2_FAIL"
    exit 1
  fi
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
  # (b) 每次拉新任务前查 FAIL 旗标：旧逻辑只在等并发槽时查，FAIL 后低并发
  # （jobs < MAX_WORKERS）会继续拉新任务（2026-10 终审修复）。
  [ -f "$LOGDIR/ft_worker2_FAIL" ] && { wait; exit 1; }
  while [ "$(jobs -rp | wc -l)" -ge "$MAX_WORKERS" ]; do
    wait -n || true
    [ -f "$LOGDIR/ft_worker2_FAIL" ] && { wait; exit 1; }
  done
  run_one "$name" &
done
wait

if [ ! -f "$LOGDIR/ft_worker2_FAIL" ]; then
  "$PY" - <<'EOF' || exit 1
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
