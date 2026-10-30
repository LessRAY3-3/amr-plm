#!/usr/bin/env bash
# Whole-genome ANI 99% minimal-purge prep (Mash successor of the MMseqs
# contig-clustering path): after scripts/04_download_assemblies.py has
# finished, verify the labels/fna set, sketch every genome with Mash and
# build an ANI 99% (distance <= 0.01) near-duplicate graph, then (opt-in)
# freeze the genome_dedup95_purged split at --min-seq-id 0.99. Two
# separable stages, each accepted on its own:
#   stage 0  fail-closed verification against the LABELS genome_id set
#            (--expected must equal its size, default 13502): the on-disk
#            fna set equals the labels set exactly, every file non-empty.
#            No manifest and no mmseqs — Mash sketches the files directly.
#   stage 1  mash triangle -l <list> -k 21 -s 1000 -p <threads> -E -d 0.01
#            -> keep only edges with distance <= 0.01 -> union-find
#            connected components -> rep/member genome99_cluster.tsv (rep
#            = lexicographically smallest genome_id of the component;
#            '.con.' contig accessions collapse onto their genome first)
#            + genome99_edges.tsv + genome99_inputs.list + provenance.
#   stage 2  scripts/15_make_splits.py --splits genome_dedup95_purged
#            --cluster-tsv ... --base-split ... --min-seq-id 0.99
#            — ONLY with --with-split.
#
# Usage:  bash experiments/genome_ani99_prepare.sh
#           [--dry-run] [--with-split] [--assemblies-dir DIR] [--mash BIN]
#           [--out-dir DIR] [--split-out-dir DIR] [--expected N]
#           [--base-split NAME] [--base-split-dir DIR] [--labels PATH]
#           [--threads N]
#
# Defaults: --assemblies-dir ~/bvbrc_assemblies
#           --mash third_party/mash/bin/mash
#           --out-dir data/processed/genome_ani99
#           --split-out-dir data/processed/splits_genome_ani99_purged
#           --expected 13502 --base-split random --threads 4
#           --labels data/processed/audit_v3/labels_genome_drug.csv
#
# --dry-run: read-only preflight — mash version, stage-2 script, labels,
#   fna count vs labels vs expected, missing/extra report — then the exact
#   commands each stage would run. Zero side effects: no mkdir, no tmpdir,
#   no sketching, no split. Missing mash binary / labels / assemblies dir
#   fails even in dry-run.
#
# Red lines: the output root is only created when absent; a complete
#   inputs+edges+cluster+provenance quadruple is REUSED as-is for a staged
#   stage-2 run; a partial quadruple aborts (failed publication — use a
#   new versioned --out-dir). Any verification failure aborts before
#   sketching (fail-closed). Mash work runs in a mktemp -d that an EXIT
#   trap always removes, success or failure.
#
# Env: PYTHON=interpreter for stage 2 (explicit PYTHON bypasses conda);
# conda activate amr is attempted only when CONDA_DEFAULT_ENV is unset.
# Staged acceptance:
#   bash experiments/genome_ani99_prepare.sh --dry-run
#   bash experiments/genome_ani99_prepare.sh               # stage 0+1
#   bash experiments/genome_ani99_prepare.sh --with-split  # stage 2 reuses
set -euo pipefail
cd "$(dirname "$0")/.."

DRY_RUN=0
WITH_SPLIT=0
ASSEMBLIES_DIR="${HOME}/bvbrc_assemblies"
MASH_BIN="third_party/mash/bin/mash"
OUT_DIR="data/processed/genome_ani99"
SPLIT_OUT="data/processed/splits_genome_ani99_purged"
SPLIT_BASE_DIR="data/processed/splits"
EXPECTED=13502
BASE_SPLIT="random"
THREADS=4
LABELS="data/processed/audit_v3/labels_genome_drug.csv"
KMER=21
SKETCH=1000
DIST_MAX="0.01"
INPUTS_NAME="genome99_inputs.list"
EDGES_NAME="genome99_edges.tsv"
CLUSTER_NAME="genome99_cluster.tsv"
PROV_NAME="genome99_cluster.provenance.json"

log() { echo "[genome_ani99] $*"; }
die() { echo "[genome_ani99] ERROR: $*" >&2; exit 1; }

usage() {
  sed -n '2,53p' "$0" | sed 's/^# \{0,1\}//'
}

while [[ $# -gt 0 ]]; do
  case "$1" in
    --dry-run) DRY_RUN=1; shift ;;
    --with-split) WITH_SPLIT=1; shift ;;
    --assemblies-dir) [[ $# -ge 2 ]] || die "--assemblies-dir needs a value"; ASSEMBLIES_DIR="$2"; shift 2 ;;
    --mash) [[ $# -ge 2 ]] || die "--mash needs a value"; MASH_BIN="$2"; shift 2 ;;
    --out-dir) [[ $# -ge 2 ]] || die "--out-dir needs a value"; OUT_DIR="$2"; shift 2 ;;
    --split-out-dir) [[ $# -ge 2 ]] || die "--split-out-dir needs a value"; SPLIT_OUT="$2"; shift 2 ;;
    --expected) [[ $# -ge 2 ]] || die "--expected needs a value"; EXPECTED="$2"; shift 2 ;;
    --base-split) [[ $# -ge 2 ]] || die "--base-split needs a value"; BASE_SPLIT="$2"; shift 2 ;;
    --base-split-dir) [[ $# -ge 2 ]] || die "--base-split-dir needs a value"; SPLIT_BASE_DIR="$2"; shift 2 ;;
    --labels) [[ $# -ge 2 ]] || die "--labels needs a value"; LABELS="$2"; shift 2 ;;
    --threads) [[ $# -ge 2 ]] || die "--threads needs a value"; THREADS="$2"; shift 2 ;;
    -h|--help) usage; exit 0 ;;
    *) die "unknown argument: $1 (see --help)" ;;
  esac
done

[[ "$EXPECTED" =~ ^[1-9][0-9]*$ ]] || die "--expected must be a positive integer, got: $EXPECTED"
[[ "$THREADS" =~ ^[1-9][0-9]*$ ]] || die "--threads must be a positive integer, got: $THREADS"
case "$ASSEMBLIES_DIR" in
  "~/"*) ASSEMBLIES_DIR="$HOME/${ASSEMBLIES_DIR#\~/}" ;;
esac

INPUTS_LIST="$OUT_DIR/$INPUTS_NAME"
EDGES_TSV="$OUT_DIR/$EDGES_NAME"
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

label_ids_stream() {
  awk -F',' '
    NR == 1 { for (i = 1; i <= NF; i++) if ($i == "genome_id") g = i; next }
    g && $g != "" { print $g }
  ' "$LABELS" | LC_ALL=C sort -u
}
fna_ids_stream() {
  # glob order follows the CURRENT LOCALE collation, not byte order — always
  # re-sort under LC_ALL=C so comm's sortedness check (also LC_ALL=C) holds
  local f base
  (
    shopt -s nullglob
    for f in "$ASSEMBLIES_DIR"/*.fna; do
      base="${f##*/}"
      printf '%s\n' "${base%.fna}"
    done
  ) | LC_ALL=C sort -u
}

# ---- preflight (always; dry-run stops right after this) --------------------
MASH_RESOLVED=""
MASH_VERSION=""
STAGE1="fresh"

[[ -d "$ASSEMBLIES_DIR" ]] || die "assemblies dir not found: $ASSEMBLIES_DIR"
[[ -s "$LABELS" ]] || die "missing or empty labels: $LABELS"
head -n 1 "$LABELS" | grep -q "genome_id" \
  || die "labels lack a genome_id column: $LABELS"
[[ -f scripts/15_make_splits.py ]] || die "missing scripts/15_make_splits.py (stage 2)"

command -v "$MASH_BIN" >/dev/null 2>&1 \
  || die "mash binary unavailable: $MASH_BIN (install mash or pass --mash)"
MASH_RESOLVED="$(command -v "$MASH_BIN")"
if ! MASH_VERSION="$("$MASH_RESOLVED" --version 2>&1)"; then
  die "mash version check failed: $MASH_VERSION"
fi
MASH_VERSION="${MASH_VERSION%%$'\n'*}"
[[ -n "$MASH_VERSION" ]] || die "mash version check returned empty output"

# Output-dir state: a complete inputs+edges+cluster+provenance quadruple is
# reused for the staged stage-2 run; a partial quadruple is a failed
# publication -> abort.
if [[ -e "$INPUTS_LIST" || -e "$EDGES_TSV" || -e "$CLUSTER_TSV" || -e "$PROVENANCE" ]]; then
  if [[ -e "$INPUTS_LIST" && -e "$EDGES_TSV" && -e "$CLUSTER_TSV" && -e "$PROVENANCE" ]]; then
    STAGE1="reuse"
  else
    die "incomplete genome_ani99 outputs in $OUT_DIR (need $INPUTS_NAME + $EDGES_NAME + $CLUSTER_NAME + $PROV_NAME); use a new --out-dir"
  fi
fi

shopt -s nullglob
FNA_GLOB=("$ASSEMBLIES_DIR"/*.fna)
shopt -u nullglob
N_FNA=${#FNA_GLOB[@]}
N_LABELED="$(label_ids_stream | wc -l | tr -d ' ')"

if [[ $DRY_RUN -eq 1 ]]; then
  N_MISS_FNA="$(LC_ALL=C comm -23 <(label_ids_stream) <(fna_ids_stream) | wc -l | tr -d ' ')"
  N_EXTRA_FNA="$(LC_ALL=C comm -13 <(label_ids_stream) <(fna_ids_stream) | wc -l | tr -d ' ')"
  log "DRY RUN — preflight only, zero side effects"
  log "assemblies: $ASSEMBLIES_DIR"
  log "fna on disk: $N_FNA (labels $N_LABELED, expected $EXPECTED)"
  log "labels: $N_LABELED unique genome_ids ($LABELS)"
  if [[ $N_LABELED -eq $EXPECTED && $N_MISS_FNA -eq 0 && $N_EXTRA_FNA -eq 0 ]]; then
    log "missing: none (labels == fna set)"
  else
    [[ $N_LABELED -eq $EXPECTED ]] \
      || log "MISMATCH: labels have $N_LABELED unique genome_ids, expected $EXPECTED"
    [[ $N_MISS_FNA -eq 0 ]] || log "MISSING: $N_MISS_FNA labels genome_id(s) without fna"
    [[ $N_EXTRA_FNA -eq 0 ]] || log "EXTRA: $N_EXTRA_FNA fna file(s) outside the labels set"
  fi
  log "mash: $MASH_RESOLVED (version $MASH_VERSION)"
  log "out-dir: $OUT_DIR (stage 1: $STAGE1)"
  if [[ "$STAGE1" == "reuse" ]]; then
    log "stage 1: would REUSE existing $CLUSTER_TSV (never overwritten)"
  else
    log "stage 1: would run: $MASH_RESOLVED triangle -l $OUT_DIR/$INPUTS_NAME -k $KMER -s $SKETCH -p $THREADS -E -d $DIST_MAX"
    log "canonical: triangle -k $KMER -s $SKETCH -E -d $DIST_MAX"
    log "stage 1: would produce $EDGES_TSV (distance <= $DIST_MAX), $CLUSTER_TSV (+ $PROV_NAME)"
  fi
  if [[ $WITH_SPLIT -eq 1 ]]; then
    log "stage 2: would run: ${PYTHON:-python} scripts/15_make_splits.py --labels $LABELS --out-dir $SPLIT_OUT --splits genome_dedup95_purged --cluster-tsv $CLUSTER_TSV --base-split $BASE_SPLIT --base-split-dir $SPLIT_BASE_DIR --min-seq-id 0.99"
  else
    log "stage 2: skipped (pass --with-split to freeze genome_dedup95_purged at 0.99 into $SPLIT_OUT)"
  fi
  exit 0
fi

# ---- stage 0: fail-closed verification (before any mkdir / sketching) ------
TMP="$(mktemp -d "${TMPDIR:-/tmp}/amr_genome_ani99_XXXXXX")" || die "mktemp failed"
cleanup() { rm -rf "$TMP"; }
trap cleanup EXIT

# strict labels validation; the unique id set is the acceptance set
awk -F',' '
  NR == 1 {
    for (i = 1; i <= NF; i++) if ($i == "genome_id") g = i
    if (!g) { print "labels lack a genome_id column" > "/dev/stderr"; exit 1 }
    next
  }
  g {
    id = $g
    gsub(/^[[:space:]]+|[[:space:]]+$/, "", id)
    if (id == "") { print "labels have a blank genome_id" > "/dev/stderr"; exit 1 }
    print id
  }
' "$LABELS" > "$TMP/label_ids_raw.txt" \
  || die "labels failed genome_id validation: $LABELS"
LC_ALL=C sort -u "$TMP/label_ids_raw.txt" > "$TMP/label_ids.txt"
N_LABELED="$(wc -l < "$TMP/label_ids.txt" | tr -d ' ')"
[[ "$N_LABELED" -eq "$EXPECTED" ]] \
  || die "labels have $N_LABELED unique genome_ids, expected $EXPECTED"

# on-disk fna set must equal the labels set exactly (loop in the current
# shell so die() is not trapped in a pipeline subshell)
: > "$TMP/fna_ids_raw.txt"
for f in "$ASSEMBLIES_DIR"/*.fna; do
  base="${f##*/}"
  id="${base%.fna}"
  [[ -s "$f" ]] || die "empty or unreadable fna: $f"
  printf '%s\n' "$id" >> "$TMP/fna_ids_raw.txt"
done
LC_ALL=C sort -u "$TMP/fna_ids_raw.txt" > "$TMP/fna_ids.txt"
STRAY="$(LC_ALL=C comm -13 "$TMP/label_ids.txt" "$TMP/fna_ids.txt" | head -n 5 | tr '\n' ' ')"
[[ -z "$STRAY" ]] \
  || die "fna files outside the labels set: $STRAY"
ABSENT="$(LC_ALL=C comm -23 "$TMP/label_ids.txt" "$TMP/fna_ids.txt" | head -n 5 | tr '\n' ' ')"
[[ -z "$ABSENT" ]] \
  || die "labels genome_ids without a non-empty <genome_id>.fna: $ABSENT"
log "stage 0: labels == fna set ($N_LABELED genomes, all non-empty)"

# ---- stage 1: Mash ANI 99% graph -> connected components -------------------
CANONICAL="triangle -k $KMER -s $SKETCH -E -d $DIST_MAX"
if [[ "$STAGE1" == "reuse" ]]; then
  log "stage 1: reusing existing $INPUTS_NAME + $EDGES_NAME + $CLUSTER_NAME + $PROV_NAME (never overwritten)"
else
  A_DIR="$(cd "$ASSEMBLIES_DIR" && pwd)"
  : > "$TMP/inputs.list"
  while IFS= read -r gid; do
    printf '%s\n' "$A_DIR/$gid.fna" >> "$TMP/inputs.list"
  done < "$TMP/label_ids.txt"
  log "stage 1: run: $MASH_RESOLVED triangle -l $TMP/inputs.list -k $KMER -s $SKETCH -p $THREADS -E -d $DIST_MAX"
  log "canonical: $CANONICAL"
  "$MASH_RESOLVED" triangle -l "$TMP/inputs.list" \
    -k "$KMER" -s "$SKETCH" -p "$THREADS" -E -d "$DIST_MAX" \
    > "$TMP/triangle.tsv" \
    || die "mash triangle failed"

  # keep only edges with distance <= 0.01; normalize each endpoint to its
  # genome id (basename, strip .fna, '.con.' contig accessions collapse onto
  # the genome prefix before '.con.')
  awk -F'\t' -v OFS='\t' -v thr="$DIST_MAX" '
    function base(x) {
      sub(/.*\//, "", x)
      sub(/\.fna$/, "", x)
      sub(/\.con\..*$/, "", x)
      return x
    }
    NF >= 3 && ($3 + 0) <= (thr + 0) { print base($1), base($2), $3 + 0 }
  ' "$TMP/triangle.tsv" > "$TMP/edges.tsv"
  N_EDGES="$(wc -l < "$TMP/edges.tsv" | tr -d ' ')"

  # union-find over the filtered edges; every labels id is a node (absent
  # ids stay singletons); an endpoint that maps to no labels genome aborts
  # (fail-closed: a wrong id space can never silently produce a wrong purge)
  awk -F'\t' -v OFS='\t' -v idsfile="$TMP/label_ids.txt" '
    function find(x) {
      while (parent[x] != x) { parent[x] = parent[parent[x]]; x = parent[x] }
      return x
    }
    BEGIN { while ((getline id < idsfile) > 0) parent[id] = id }
    {
      a = $1; b = $2
      if (!(a in parent)) {
        printf "edge references unknown genome id: %s\n", a > "/dev/stderr"
        fail = 1; exit 1
      }
      if (!(b in parent)) {
        printf "edge references unknown genome id: %s\n", b > "/dev/stderr"
        fail = 1; exit 1
      }
      ra = find(a); rb = find(b)
      if (ra != rb) parent[ra] = rb
    }
    END {
      if (fail) exit 1
      for (id in parent) print id, find(id)
    }
  ' "$TMP/edges.tsv" > "$TMP/pairs.tsv" \
    || die "mash edge list references unknown genome ids (not in the labels set)"
  # rep = lexicographically (LC_ALL=C) smallest genome_id of the component
  TAB=$'\t'
  LC_ALL=C sort -t"$TAB" -k2,2 -k1,1 "$TMP/pairs.tsv" > "$TMP/pairs.sorted.tsv"
  awk -F'\t' -v OFS='\t' '
    NR == 1 { root = $2; rep = $1; print rep, $1; next }
    $2 != root { root = $2; rep = $1 }
    { print rep, $1 }
  ' "$TMP/pairs.sorted.tsv" | LC_ALL=C sort -t"$TAB" -k1,1 -k2,2 > "$TMP/cluster.tsv"
  N_COMPONENTS="$(LC_ALL=C cut -f2 "$TMP/pairs.tsv" | LC_ALL=C sort -u | wc -l | tr -d ' ')"
  log "stage 1: $N_EDGES edge(s) <= $DIST_MAX -> $N_COMPONENTS component(s)"

  if [[ ! -e "$OUT_DIR" ]]; then
    mkdir -p "$OUT_DIR" || die "cannot create output dir $OUT_DIR"
  elif [[ ! -d "$OUT_DIR" ]]; then
    die "output path exists and is not a directory: $OUT_DIR"
  fi
  [[ ! -e "$INPUTS_LIST" ]] || die "refusing to overwrite existing $INPUTS_LIST"
  [[ ! -e "$EDGES_TSV" ]] || die "refusing to overwrite existing $EDGES_TSV"
  [[ ! -e "$CLUSTER_TSV" ]] || die "refusing to overwrite existing $CLUSTER_TSV"
  [[ ! -e "$PROVENANCE" ]] || die "refusing to overwrite existing $PROVENANCE"
  mv "$TMP/inputs.list" "$INPUTS_LIST" || die "failed to install $INPUTS_LIST"
  mv "$TMP/edges.tsv" "$EDGES_TSV" || die "failed to install $EDGES_TSV"
  mv "$TMP/cluster.tsv" "$CLUSTER_TSV" || die "failed to install $CLUSTER_TSV"
  LIST_SHA="$(sha256_of "$INPUTS_LIST")"
  EDGES_SHA="$(sha256_of "$EDGES_TSV")"
  OUT_SHA="$(sha256_of "$CLUSTER_TSV")"
  LAB_SHA="$(sha256_of "$LABELS")"
  CREATED="$(date -u +%Y-%m-%dT%H:%M:%SZ)"
  cat > "$PROVENANCE" <<EOF
{
  "schema_version": 1,
  "tool": "mash",
  "tool_version": "$MASH_VERSION",
  "command": "$MASH_RESOLVED triangle -l $INPUTS_LIST -k $KMER -s $SKETCH -p $THREADS -E -d $DIST_MAX",
  "canonical_command": "$CANONICAL",
  "kmer": $KMER,
  "sketch_size": $SKETCH,
  "distance_max": $DIST_MAX,
  "threads": $THREADS,
  "assemblies_dir": "$A_DIR",
  "expected": $EXPECTED,
  "n_fna": $N_LABELED,
  "n_edges": $N_EDGES,
  "n_components": $N_COMPONENTS,
  "inputs": {
    "labels": {"path": "$LABELS", "sha256": "$LAB_SHA"},
    "fna_list": {"path": "$INPUTS_NAME", "sha256": "$LIST_SHA", "n": $N_LABELED}
  },
  "outputs": {
    "edges": {"path": "$EDGES_NAME", "sha256": "$EDGES_SHA"},
    "cluster": {"path": "$CLUSTER_NAME", "sha256": "$OUT_SHA"}
  },
  "created_utc": "$CREATED"
}
EOF
  log "stage 1: wrote $INPUTS_LIST (n=$N_LABELED)"
  log "stage 1: wrote $EDGES_TSV (n_edges=$N_EDGES)"
  log "stage 1: wrote $CLUSTER_TSV (sha256 $OUT_SHA)"
  log "stage 1: wrote $PROVENANCE"
fi

# ---- stage 2 (opt-in): freeze the ANI99 purge at --min-seq-id 0.99 --------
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
  log "stage 2: run: $PY scripts/15_make_splits.py --labels $LABELS --out-dir $SPLIT_OUT --splits genome_dedup95_purged --cluster-tsv $CLUSTER_TSV --base-split $BASE_SPLIT --base-split-dir $SPLIT_BASE_DIR --min-seq-id 0.99"
  "$PY" scripts/15_make_splits.py --labels "$LABELS" --out-dir "$SPLIT_OUT" \
    --splits genome_dedup95_purged --cluster-tsv "$CLUSTER_TSV" \
    --base-split "$BASE_SPLIT" --base-split-dir "$SPLIT_BASE_DIR" \
    --min-seq-id 0.99 \
    || die "15_make_splits.py --splits genome_dedup95_purged --min-seq-id 0.99 failed"
  log "stage 2: froze genome_dedup95_purged (ANI99) split into $SPLIT_OUT (base-split $BASE_SPLIT)"
else
  log "stage 2: skipped (pass --with-split to run)"
fi
log "ALL DONE"
