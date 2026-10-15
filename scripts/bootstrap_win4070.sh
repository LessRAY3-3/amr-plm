#!/usr/bin/env bash
# win4070 "connect and run" boot script: stage-4 pLM embedding half, end to end.
#
# Idempotent — safe on every boot:
#   1  git pull --rebase --autostash
#   2  disk-fragment cleanup (assemblies / ESMFold2 HF cache / tmp junk)
#   3  rebuild data/processed/allele_seqs.fa  (BLDB cache first, then AMRFinder
#      AMRProt.fa fills missing alleles by name; missing list shrinks to 0)
#   4  embed_01  ESMC-600M allele embeddings (cuda bf16, VRAM-adaptive batch,
#      resume-skips a fresh cache)
#   5  embed_02  per-genome mean pooling -> genome features npz
#   6  20_embed_baseline  logreg/rf/xgb 3-seed on frozen audit_v3 splits
#   7  commit data changes and push
#
# Single GPU serial queue discipline (AGENTS.md): run this alone, never
# concurrently with other GPU jobs. Logs land in logs/ (gitignored).
#
# Usage (win4070, repo root):  bash scripts/bootstrap_win4070.sh
# Env overrides: PY=<python>  AMRPROT=<path/to/AMRProt.fa>
set -euo pipefail

REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$REPO"
LOG_DIR="$REPO/logs"
mkdir -p "$LOG_DIR"
LOG="$LOG_DIR/bootstrap_win4070_$(date +%Y%m%d_%H%M%S).log"

step() {
    echo
    echo "[$(date '+%F %T')] === $* ==="
}

{
    echo "bootstrap_win4070 start repo=$REPO host=$(hostname) log=$LOG"

    step "1/7 git pull --rebase --autostash"
    git pull --rebase --autostash

    step "2/7 cleanup disk fragments"
    nvidia-smi --query-gpu=name,memory.total --format=csv,noheader 2>/dev/null \
        || echo "(nvidia-smi unavailable right now)"
    rm -f "$HOME"/bvbrc_assemblies/*.fna
    rm -rf "$HOME/.cache/huggingface/hub/models--biohub--ESMFold2"
    rm -f /tmp/interconnect_test.bin
    rm -f "$HOME"/smoke_*.py
    echo "cleanup done"

    step "3/7 rebuild allele_seqs.fa (BLDB -> AMRProt fallback)"
    PY="${PY:-$REPO/.venv/bin/python}"
    if [[ ! -x "$PY" ]]; then
        PY="$(command -v python3)"
    fi
    echo "python: $PY"
    AMRPROT="${AMRPROT:-$HOME/miniforge3/envs/amr/share/amrfinderplus/data/latest/AMRProt.fa}"
    amrprot_args=()
    if [[ -f "$AMRPROT" ]]; then
        amrprot_args=(--amrprot "$AMRPROT")
        echo "AMRProt source: $AMRPROT"
    else
        echo "[warn] AMRProt.fa not found at $AMRPROT — BLDB-only build"
    fi
    "$PY" scripts/17b_embed_alleles.py "${amrprot_args[@]}"

    step "4/7 embed_01 ESMC-600M allele embeddings (cuda bf16, auto batch)"
    "$PY" scripts/embed_01_extract_esmc600m.py

    step "5/7 embed_02 genome mean-pool features"
    "$PY" scripts/embed_02_genome_pool.py

    step "6/7 20_embed_baseline (logreg/rf/xgb, 3 seeds, B=10000)"
    "$PY" scripts/20_embed_baseline.py

    step "7/7 commit + push"
    git add -- data/processed/allele_seqs.fa data/processed/missing_alleles.txt
    if ! git diff --cached --quiet; then
        git commit -m "chore(bootstrap): win4070 allele_seqs refresh via AMRProt.fa"
    else
        echo "allele_seqs/missing_alleles unchanged — nothing to commit"
    fi
    ahead="$(git rev-list --count '@{u}..HEAD' 2>/dev/null || echo '?')"
    if [[ "$ahead" != "0" ]]; then
        echo "pushing $ahead commit(s)"
        git push
    else
        echo "no local commits ahead of upstream — push skipped"
    fi

    echo
    echo "bootstrap_win4070 DONE $(date '+%F %T')"
} 2>&1 | tee -a "$LOG"
