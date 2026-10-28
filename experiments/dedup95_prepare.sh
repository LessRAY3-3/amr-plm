#!/usr/bin/env bash
# 95%-identity allele/protein-cluster sensitivity prep (AGENTS data rule 1:
# 95% near-duplicate dedup for training views; MMseqs2 clustering runs on
# m3max). Two separable stages so clustering and the split freeze can each be
# accepted on their own:
#   stage 1  mmseqs easy-linclust --min-seq-id 0.95 --cov-mode 1 -c 0.8 on
#            data/processed/allele_seqs.fa -> <out-dir>/allele95_cluster.tsv
#            (+ allele95_cluster.provenance.json with input sha256s, the exact
#            command, min_seq_id and the mmseqs version).
#   stage 2  scripts/15_make_splits.py --splits dedup95 into --split-out-dir
#            (default data/processed/splits_dedup95) — ONLY with --with-split.
#
# Usage:  bash experiments/dedup95_prepare.sh [--dry-run] [--with-split]
#           [--out-dir DIR] [--split-out-dir DIR] [--mmseqs BIN]
#           [--fasta PATH] [--variants PATH] [--labels PATH]
#
# --dry-run: preflight only (inputs present + non-empty, variants/labels
#   headers, mmseqs binary resolves and answers `version`, output-dir state)
#   and prints the exact commands each stage would run. Zero side effects:
#   no mkdir, no tmpdir, no clustering, no split — even with --with-split.
#
# Red lines (rerun_plan 2026-10-26 §8.1): never overwrite an existing
# allele95_cluster.tsv / provenance pair (a complete pair is REUSED as-is for
# a staged stage-2 run; a partial pair aborts — use a new versioned --out-dir
# instead); frozen splits and audit_v3 are read-only inputs. mmseqs work runs
# in a mktemp -d that a EXIT trap always removes, success or failure.
#
# Env: PYTHON=interpreter for stage 2 (default python); conda activate amr is
# attempted only when CONDA_DEFAULT_ENV is unset.
# Staged acceptance on m3:
#   bash experiments/dedup95_prepare.sh --dry-run
#   bash experiments/dedup95_prepare.sh              # stage 1 only
#   bash experiments/dedup95_prepare.sh --with-split # stage 2 reuses stage 1
set -euo pipefail
cd "$(dirname "$0")/.."

DRY_RUN=0
WITH_SPLIT=0
OUT_DIR="data/processed/dedup95"
SPLIT_OUT="data/processed/splits_dedup95"
MMSEQS_BIN="mmseqs"
FASTA="data/processed/allele_seqs.fa"
VARIANTS="data/processed/amrfinder_variants.csv"
LABELS="data/processed/audit_v3/labels_genome_drug.csv"
MIN_SEQ_ID="0.95"
COV_MODE="1"
COVERAGE="0.8"
CLUSTER_NAME="allele95_cluster.tsv"
PROV_NAME="allele95_cluster.provenance.json"

log() { echo "[dedup95] $*"; }
die() { echo "[dedup95] ERROR: $*" >&2; exit 1; }

usage() {
  sed -n '2,33p' "$0" | sed 's/^# \{0,1\}//'
}

while [[ $# -gt 0 ]]; do
  case "$1" in
    --dry-run) DRY_RUN=1; shift ;;
    --with-split) WITH_SPLIT=1; shift ;;
    --out-dir) [[ $# -ge 2 ]] || die "--out-dir needs a value"; OUT_DIR="$2"; shift 2 ;;
    --split-out-dir) [[ $# -ge 2 ]] || die "--split-out-dir needs a value"; SPLIT_OUT="$2"; shift 2 ;;
    --mmseqs) [[ $# -ge 2 ]] || die "--mmseqs needs a value"; MMSEQS_BIN="$2"; shift 2 ;;
    --fasta) [[ $# -ge 2 ]] || die "--fasta needs a value"; FASTA="$2"; shift 2 ;;
    --variants) [[ $# -ge 2 ]] || die "--variants needs a value"; VARIANTS="$2"; shift 2 ;;
    --labels) [[ $# -ge 2 ]] || die "--labels needs a value"; LABELS="$2"; shift 2 ;;
    -h|--help) usage; exit 0 ;;
    *) die "unknown argument: $1 (see --help)" ;;
  esac
done

CLUSTER_TSV="$OUT_DIR/$CLUSTER_NAME"
PROVENANCE="$OUT_DIR/$PROV_NAME"

sha256_of() {
  if command -v sha256sum >/dev/null 2>&1; then
    sha256sum "$1" | awk '{print $1}'
  elif command -v shasum >/dev/null 2>&1; then
    shasum -a 256 "$1" | awk '{print $1}'
  else
    die "need sha256sum or shasum for provenance"
  fi
}

# ---- preflight (always; dry-run stops right after this) --------------------
MMSEQS_RESOLVED=""
MMSEQS_VERSION=""
STAGE1="fresh"

for f in "$FASTA" "$VARIANTS" "$LABELS"; do
  [[ -s "$f" ]] || die "missing or empty required input: $f"
done
head -n 1 "$VARIANTS" | grep -q "gene_symbol" \
  || die "variants lack a gene_symbol column: $VARIANTS"
head -n 1 "$LABELS" | grep -q "genome_id" \
  || die "labels lack a genome_id column: $LABELS"

command -v "$MMSEQS_BIN" >/dev/null 2>&1 \
  || die "mmseqs2 binary unavailable: $MMSEQS_BIN (install mmseqs or pass --mmseqs)"
MMSEQS_RESOLVED="$(command -v "$MMSEQS_BIN")"
if ! MMSEQS_VERSION="$("$MMSEQS_RESOLVED" version 2>&1)"; then
  die "mmseqs version check failed: $MMSEQS_VERSION"
fi
MMSEQS_VERSION="${MMSEQS_VERSION%%$'\n'*}"
[[ -n "$MMSEQS_VERSION" ]] || die "mmseqs version check returned empty output"

# Output-dir state: a complete cluster+provenance pair is reused for the
# staged stage-2 run; a partial pair is a failed publication -> abort.
if [[ -e "$CLUSTER_TSV" || -e "$PROVENANCE" ]]; then
  if [[ -e "$CLUSTER_TSV" && -e "$PROVENANCE" ]]; then
    STAGE1="reuse"
  else
    die "incomplete dedup95 outputs in $OUT_DIR (need both $CLUSTER_NAME and $PROV_NAME); use a new --out-dir"
  fi
fi

CANONICAL="easy-linclust --min-seq-id $MIN_SEQ_ID --cov-mode $COV_MODE -c $COVERAGE"
SPLIT_CMD="${PYTHON:-python} scripts/15_make_splits.py --labels $LABELS --out-dir $SPLIT_OUT"
SPLIT_CMD="$SPLIT_CMD --splits dedup95 --cluster-tsv $CLUSTER_TSV --variants $VARIANTS"

if [[ $DRY_RUN -eq 1 ]]; then
  log "DRY RUN — preflight only, zero side effects"
  log "inputs: fasta=$FASTA variants=$VARIANTS labels=$LABELS"
  log "mmseqs: $MMSEQS_RESOLVED (version $MMSEQS_VERSION)"
  log "out-dir: $OUT_DIR (stage 1: $STAGE1)"
  if [[ "$STAGE1" == "reuse" ]]; then
    log "stage 1: would REUSE existing $CLUSTER_TSV (never overwritten)"
  else
    log "stage 1: would run: $MMSEQS_RESOLVED easy-linclust $FASTA <tmp>/allele95 <tmp>/tmp --min-seq-id $MIN_SEQ_ID --cov-mode $COV_MODE -c $COVERAGE"
    log "canonical: $CANONICAL"
    log "stage 1: would produce $CLUSTER_TSV (+ $PROVENANCE)"
  fi
  if [[ $WITH_SPLIT -eq 1 ]]; then
    log "stage 2: would run: $SPLIT_CMD"
  else
    log "stage 2: skipped (pass --with-split to freeze dedup95 into $SPLIT_OUT)"
  fi
  exit 0
fi

# ---- stage 1: 95% easy-linclust --------------------------------------------
if [[ "$STAGE1" == "reuse" ]]; then
  log "stage 1: reusing existing $CLUSTER_TSV + $PROVENANCE (never overwritten)"
else
  mkdir -p "$OUT_DIR" || die "cannot create output dir $OUT_DIR"
  TMP="$(mktemp -d "${TMPDIR:-/tmp}/amr_dedup95_XXXXXX")" || die "mktemp failed"
  cleanup() { rm -rf "$TMP"; }
  trap cleanup EXIT
  PREFIX="$TMP/allele95"
  log "stage 1: run: $MMSEQS_RESOLVED easy-linclust $FASTA $PREFIX $TMP/tmp --min-seq-id $MIN_SEQ_ID --cov-mode $COV_MODE -c $COVERAGE"
  log "canonical: $CANONICAL"
  "$MMSEQS_RESOLVED" easy-linclust "$FASTA" "$PREFIX" "$TMP/tmp" \
    --min-seq-id "$MIN_SEQ_ID" --cov-mode "$COV_MODE" -c "$COVERAGE" \
    || die "mmseqs easy-linclust failed"
  # easy-linclust takes an OUTPUT PREFIX; the native TSV is <prefix>_cluster.tsv.
  [[ -s "${PREFIX}_cluster.tsv" ]] || die "mmseqs did not produce ${PREFIX}_cluster.tsv"
  [[ ! -e "$CLUSTER_TSV" ]] || die "refusing to overwrite existing $CLUSTER_TSV"
  mv "${PREFIX}_cluster.tsv" "$CLUSTER_TSV" || die "failed to install $CLUSTER_TSV"
  OUT_SHA="$(sha256_of "$CLUSTER_TSV")"
  FASTA_SHA="$(sha256_of "$FASTA")"
  VAR_SHA="$(sha256_of "$VARIANTS")"
  LAB_SHA="$(sha256_of "$LABELS")"
  CREATED="$(date -u +%Y-%m-%dT%H:%M:%SZ)"
  cat > "$PROVENANCE" <<EOF
{
  "schema_version": 1,
  "tool": "mmseqs",
  "tool_version": "$MMSEQS_VERSION",
  "command": "$MMSEQS_RESOLVED easy-linclust $FASTA $PREFIX $TMP/tmp --min-seq-id $MIN_SEQ_ID --cov-mode $COV_MODE -c $COVERAGE",
  "canonical_command": "$CANONICAL",
  "min_seq_id": $MIN_SEQ_ID,
  "cov_mode": $COV_MODE,
  "coverage": $COVERAGE,
  "inputs": {
    "fasta": {"path": "$FASTA", "sha256": "$FASTA_SHA"},
    "variants": {"path": "$VARIANTS", "sha256": "$VAR_SHA"},
    "labels": {"path": "$LABELS", "sha256": "$LAB_SHA"}
  },
  "output": {"path": "$CLUSTER_TSV", "sha256": "$OUT_SHA"},
  "created_utc": "$CREATED"
}
EOF
  log "stage 1: wrote $CLUSTER_TSV (sha256 $OUT_SHA)"
  log "stage 1: wrote $PROVENANCE"
fi

# ---- stage 2 (opt-in): freeze the dedup95 split ----------------------------
if [[ $WITH_SPLIT -eq 1 ]]; then
  PY="${PYTHON:-python}"
  if [[ -z "${CONDA_DEFAULT_ENV:-}" && -z "${PYTHON:-}" ]]; then
    [[ -f "$HOME/miniforge3/etc/profile.d/conda.sh" ]] \
      || die "--with-split needs python (set PYTHON or CONDA_DEFAULT_ENV; no ~/miniforge3 found)"
    # shellcheck disable=SC1091
    source "$HOME/miniforge3/etc/profile.d/conda.sh"
    conda activate amr || die "conda activate amr failed"
  fi
  command -v "$PY" >/dev/null 2>&1 || die "python interpreter unavailable: $PY (set PYTHON)"
  log "stage 2: run: $SPLIT_CMD"
  "$PY" scripts/15_make_splits.py --labels "$LABELS" --out-dir "$SPLIT_OUT" \
    --splits dedup95 --cluster-tsv "$CLUSTER_TSV" --variants "$VARIANTS" \
    || die "15_make_splits.py --splits dedup95 failed"
  log "stage 2: froze dedup95 split into $SPLIT_OUT"
else
  log "stage 2: skipped (pass --with-split to run: $SPLIT_CMD)"
fi
log "ALL DONE"
