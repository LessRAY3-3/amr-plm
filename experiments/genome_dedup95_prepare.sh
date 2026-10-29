#!/usr/bin/env bash
# Whole-genome 95%-identity near-duplicate prep (genome_dedup95_purged):
# after scripts/04_download_assemblies.py has finished, verify the download
# is complete and intact, then run MMseqs2 easy-linclust on the genome FASTAs
# and (opt-in) freeze the genome_dedup95_purged split. Two separable stages,
# each accepted on its own:
#   stage 0  fail-closed verification against the LABELS genome_id set
#            (the working set; --expected must equal its size, default
#            13502): every labels id has a latest-ok manifest row and a
#            non-empty <genome_id>.fna, the on-disk fna set equals the
#            labels set exactly (extra fna rejected — clustering only the
#            labels genomes), and sha256 (default full, streamed per file)
#            matches the manifest row. The manifest is an append-only raw
#            log and MAY hold extra latest-ok ids from an earlier full
#            download (e.g. 22866); extra manifest rows without an fna do
#            not affect acceptance and are never clustered.
#   stage 1  mmseqs easy-linclust on the EXPANDED <tmp>/fna_in/*.fna file
#            list (staged symlinks only — never the raw dir, which also
#            holds manifest.tsv / .download_done, and never a directory
#            input, which MMseqs2 18 rejects as wrong type Generic) with
#            --min-seq-id 0.95 --cov-mode 1 -c 0.8 --threads <N>
#            -> <out-dir>/genome95_cluster.tsv + genome95_inputs.tsv
#            (input inventory) + genome95_cluster.provenance.json.
#   stage 2  scripts/15_make_splits.py --splits genome_dedup95_purged
#            --cluster-tsv ... --base-split ... — ONLY with --with-split.
#
# Usage:  bash experiments/genome_dedup95_prepare.sh
#           [--dry-run] [--with-split] [--assemblies-dir DIR] [--mmseqs BIN]
#           [--out-dir DIR] [--split-out-dir DIR] [--expected N]
#           [--base-split NAME] [--base-split-dir DIR] [--labels PATH]
#           [--threads N] [--hash-mode full|sample] [--sample N]
#
# Defaults: --assemblies-dir ~/bvbrc_assemblies
#           --mmseqs third_party/mmseqs-18-8cc5c/mmseqs/bin/mmseqs
#           --out-dir data/processed/genome_dedup95
#           --split-out-dir data/processed/splits_genome_dedup95_purged
#           --expected 13502 --base-split random --threads 4
#           --labels data/processed/audit_v3/labels_genome_drug.csv
#           --hash-mode full (sample = --sample evenly-strided files, default 32)
#
# --dry-run: read-only preflight — mmseqs version, stage-2 script, labels,
#   manifest, current .fna count vs expected, whether anything is missing —
#   then the exact commands each stage would run. Zero side effects: no
#   mkdir, no tmpdir, no hashing, no clustering, no split. Missing
#   mmseqs binary / labels / manifest fails even in dry-run.
#
# Red lines: the output root is only created when absent; a complete
#   cluster+inputs+provenance triple is REUSED as-is for a staged stage-2
#   run; a partial triple aborts (failed publication — use a new versioned
#   --out-dir). Any verification failure aborts before clustering
#   (fail-closed). mmseqs work runs in a mktemp -d that an EXIT trap
#   always removes, success or failure.
#
# Env: PYTHON=interpreter for stage 2 (explicit PYTHON bypasses conda);
# conda activate amr is attempted only when CONDA_DEFAULT_ENV is unset.
# Staged acceptance on m3:
#   bash experiments/genome_dedup95_prepare.sh --dry-run
#   bash experiments/genome_dedup95_prepare.sh               # stage 0+1
#   bash experiments/genome_dedup95_prepare.sh --with-split  # stage 2 reuses
set -euo pipefail
cd "$(dirname "$0")/.."

DRY_RUN=0
WITH_SPLIT=0
ASSEMBLIES_DIR="${HOME}/bvbrc_assemblies"
MMSEQS_BIN="third_party/mmseqs-18-8cc5c/mmseqs/bin/mmseqs"
OUT_DIR="data/processed/genome_dedup95"
SPLIT_OUT="data/processed/splits_genome_dedup95_purged"
SPLIT_BASE_DIR="data/processed/splits"
EXPECTED=13502
BASE_SPLIT="random"
THREADS=4
LABELS="data/processed/audit_v3/labels_genome_drug.csv"
HASH_MODE="full"
SAMPLE=32
MIN_SEQ_ID="0.95"
COV_MODE="1"
COVERAGE="0.8"
CLUSTER_NAME="genome95_cluster.tsv"
INPUTS_NAME="genome95_inputs.tsv"
PROV_NAME="genome95_cluster.provenance.json"

log() { echo "[genome_dedup95] $*"; }
die() { echo "[genome_dedup95] ERROR: $*" >&2; exit 1; }

usage() {
  sed -n '2,59p' "$0" | sed 's/^# \{0,1\}//'
}

while [[ $# -gt 0 ]]; do
  case "$1" in
    --dry-run) DRY_RUN=1; shift ;;
    --with-split) WITH_SPLIT=1; shift ;;
    --assemblies-dir) [[ $# -ge 2 ]] || die "--assemblies-dir needs a value"; ASSEMBLIES_DIR="$2"; shift 2 ;;
    --mmseqs) [[ $# -ge 2 ]] || die "--mmseqs needs a value"; MMSEQS_BIN="$2"; shift 2 ;;
    --out-dir) [[ $# -ge 2 ]] || die "--out-dir needs a value"; OUT_DIR="$2"; shift 2 ;;
    --split-out-dir) [[ $# -ge 2 ]] || die "--split-out-dir needs a value"; SPLIT_OUT="$2"; shift 2 ;;
    --expected) [[ $# -ge 2 ]] || die "--expected needs a value"; EXPECTED="$2"; shift 2 ;;
    --base-split) [[ $# -ge 2 ]] || die "--base-split needs a value"; BASE_SPLIT="$2"; shift 2 ;;
    --base-split-dir) [[ $# -ge 2 ]] || die "--base-split-dir needs a value"; SPLIT_BASE_DIR="$2"; shift 2 ;;
    --labels) [[ $# -ge 2 ]] || die "--labels needs a value"; LABELS="$2"; shift 2 ;;
    --threads) [[ $# -ge 2 ]] || die "--threads needs a value"; THREADS="$2"; shift 2 ;;
    --hash-mode) [[ $# -ge 2 ]] || die "--hash-mode needs a value"; HASH_MODE="$2"; shift 2 ;;
    --sample) [[ $# -ge 2 ]] || die "--sample needs a value"; SAMPLE="$2"; shift 2 ;;
    -h|--help) usage; exit 0 ;;
    *) die "unknown argument: $1 (see --help)" ;;
  esac
done

[[ "$EXPECTED" =~ ^[1-9][0-9]*$ ]] || die "--expected must be a positive integer, got: $EXPECTED"
[[ "$THREADS" =~ ^[1-9][0-9]*$ ]] || die "--threads must be a positive integer, got: $THREADS"
[[ "$HASH_MODE" == "full" || "$HASH_MODE" == "sample" ]] \
  || die "--hash-mode must be full or sample, got: $HASH_MODE"
[[ "$SAMPLE" =~ ^[1-9][0-9]*$ ]] || die "--sample must be a positive integer, got: $SAMPLE"
case "$ASSEMBLIES_DIR" in
  "~/"*) ASSEMBLIES_DIR="$HOME/${ASSEMBLIES_DIR#\~/}" ;;
esac

CLUSTER_TSV="$OUT_DIR/$CLUSTER_NAME"
INPUTS_TSV="$OUT_DIR/$INPUTS_NAME"
PROVENANCE="$OUT_DIR/$PROV_NAME"
MANIFEST="$ASSEMBLIES_DIR/manifest.tsv"

sha256_of() {
  if command -v sha256sum >/dev/null 2>&1; then
    sha256sum "$1" | awk '{print $1}'
  elif command -v shasum >/dev/null 2>&1; then
    shasum -a 256 "$1" | awk '{print $1}'
  else
    die "need sha256sum or shasum for verification/provenance"
  fi
}

# latest row per genome_id wins (manifest.tsv is an append-only csv log);
# print the unique ids whose latest status is ok as id\tsha256\tbytes.
manifest_ok_rows() {
  awk -F',' '
    NR == 1 {
      for (i = 1; i <= NF; i++) {
        if ($i == "genome_id") g = i
        else if ($i == "sha256") s = i
        else if ($i == "bytes") b = i
        else if ($i == "status") t = i
      }
      next
    }
    g && $g != "" { sha[$g] = $s; by[$g] = $b; st[$g] = $t }
    END { for (id in st) if (st[id] == "ok") printf "%s\t%s\t%s\n", id, sha[id], by[id] }
  ' "$MANIFEST" | LC_ALL=C sort
}

# ---- preflight (always; dry-run stops right after this) --------------------
MMSEQS_RESOLVED=""
MMSEQS_VERSION=""
STAGE1="fresh"

[[ -d "$ASSEMBLIES_DIR" ]] || die "assemblies dir not found: $ASSEMBLIES_DIR"
[[ -s "$MANIFEST" ]] || die "missing or empty manifest: $MANIFEST"
[[ -s "$LABELS" ]] || die "missing or empty labels: $LABELS"
head -n 1 "$LABELS" | grep -q "genome_id" \
  || die "labels lack a genome_id column: $LABELS"
[[ -f scripts/15_make_splits.py ]] || die "missing scripts/15_make_splits.py (stage 2)"

command -v "$MMSEQS_BIN" >/dev/null 2>&1 \
  || die "mmseqs2 binary unavailable: $MMSEQS_BIN (install mmseqs or pass --mmseqs)"
MMSEQS_RESOLVED="$(command -v "$MMSEQS_BIN")"
if ! MMSEQS_VERSION="$("$MMSEQS_RESOLVED" version 2>&1)"; then
  die "mmseqs version check failed: $MMSEQS_VERSION"
fi
MMSEQS_VERSION="${MMSEQS_VERSION%%$'\n'*}"
[[ -n "$MMSEQS_VERSION" ]] || die "mmseqs version check returned empty output"

# Output-dir state: a complete cluster+inputs+provenance triple is reused for
# the staged stage-2 run; a partial triple is a failed publication -> abort.
if [[ -e "$CLUSTER_TSV" || -e "$INPUTS_TSV" || -e "$PROVENANCE" ]]; then
  if [[ -e "$CLUSTER_TSV" && -e "$INPUTS_TSV" && -e "$PROVENANCE" ]]; then
    STAGE1="reuse"
  else
    die "incomplete genome_dedup95 outputs in $OUT_DIR (need $CLUSTER_NAME + $INPUTS_NAME + $PROV_NAME); use a new --out-dir"
  fi
fi

shopt -s nullglob
FNA_GLOB=("$ASSEMBLIES_DIR"/*.fna)
shopt -u nullglob
N_FNA=${#FNA_GLOB[@]}
N_OK="$(manifest_ok_rows | wc -l | tr -d ' ')"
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
N_LABELED="$(label_ids_stream | wc -l | tr -d ' ')"

if [[ $DRY_RUN -eq 1 ]]; then
  N_MISS_FNA="$(LC_ALL=C comm -23 <(label_ids_stream) <(fna_ids_stream) | wc -l | tr -d ' ')"
  N_EXTRA_FNA="$(LC_ALL=C comm -13 <(label_ids_stream) <(fna_ids_stream) | wc -l | tr -d ' ')"
  N_MISS_MAN="$(LC_ALL=C comm -23 <(label_ids_stream) <(manifest_ok_rows | cut -f1 | LC_ALL=C sort -u) | wc -l | tr -d ' ')"
  log "DRY RUN — preflight only, zero side effects"
  log "assemblies: $ASSEMBLIES_DIR"
  log "fna on disk: $N_FNA (labels $N_LABELED, expected $EXPECTED)"
  log "manifest: $N_OK unique latest-ok genome ids (superset allowed, $MANIFEST)"
  log "labels: $N_LABELED unique genome_ids ($LABELS)"
  if [[ $N_LABELED -eq $EXPECTED && $N_MISS_FNA -eq 0 && $N_EXTRA_FNA -eq 0 && $N_MISS_MAN -eq 0 ]]; then
    log "missing: none (labels == fna set, all covered by manifest ok rows)"
  else
    [[ $N_LABELED -eq $EXPECTED ]] \
      || log "MISMATCH: labels have $N_LABELED unique genome_ids, expected $EXPECTED"
    [[ $N_MISS_FNA -eq 0 ]] || log "MISSING: $N_MISS_FNA labels genome_id(s) without fna"
    [[ $N_EXTRA_FNA -eq 0 ]] || log "EXTRA: $N_EXTRA_FNA fna file(s) outside the labels set"
    [[ $N_MISS_MAN -eq 0 ]] || log "MISSING: $N_MISS_MAN labels genome_id(s) without a latest-ok manifest row"
  fi
  log "mmseqs: $MMSEQS_RESOLVED (version $MMSEQS_VERSION)"
  log "out-dir: $OUT_DIR (stage 1: $STAGE1)"
  if [[ "$STAGE1" == "reuse" ]]; then
    log "stage 1: would REUSE existing $CLUSTER_TSV (never overwritten)"
  else
    log "stage 1: would run: $MMSEQS_RESOLVED easy-linclust <tmp>/fna_in/*.fna <tmp>/genome95 <tmp>/tmp --min-seq-id $MIN_SEQ_ID --cov-mode $COV_MODE -c $COVERAGE --threads $THREADS"
    log "stage 1: (staged symlinks expanded as a *.fna file list; raw dir with manifest.tsv is never an input)"
    log "canonical: easy-linclust --min-seq-id $MIN_SEQ_ID --cov-mode $COV_MODE -c $COVERAGE"
    log "stage 1: would produce $CLUSTER_TSV (+ $INPUTS_NAME, $PROV_NAME; hash-mode $HASH_MODE)"
  fi
  if [[ $WITH_SPLIT -eq 1 ]]; then
    log "stage 2: would run: ${PYTHON:-python} scripts/15_make_splits.py --labels $LABELS --out-dir $SPLIT_OUT --splits genome_dedup95_purged --cluster-tsv $CLUSTER_TSV --base-split $BASE_SPLIT --base-split-dir $SPLIT_BASE_DIR"
  else
    log "stage 2: skipped (pass --with-split to freeze genome_dedup95_purged into $SPLIT_OUT)"
  fi
  exit 0
fi

# ---- stage 0: fail-closed verification (before any mkdir / clustering) -----
# Working set = the labels genome_id set. The manifest may hold extra
# latest-ok ids (append-only raw log of a broader download); they are
# ignored as long as no fna on disk belongs to them (extra fna = pollution
# of the clustering input -> abort).
TMP="$(mktemp -d "${TMPDIR:-/tmp}/amr_genome_dedup95_XXXXXX")" || die "mktemp failed"
cleanup() { rm -rf "$TMP"; }
trap cleanup EXIT

# ok.tsv / ok_ids.txt are comm/join inputs: re-sort explicitly under
# LC_ALL=C at the call site (never rely on the producer's order)
manifest_ok_rows | LC_ALL=C sort -u > "$TMP/ok.tsv"
N_OK="$(wc -l < "$TMP/ok.tsv" | tr -d ' ')"
LC_ALL=C cut -f1 "$TMP/ok.tsv" | LC_ALL=C sort -u > "$TMP/ok_ids.txt"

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

# every labels id needs a latest-ok manifest row (extra rows are ignored)
MISSING_MAN="$(LC_ALL=C comm -23 "$TMP/label_ids.txt" "$TMP/ok_ids.txt" | head -n 5 | tr '\n' ' ')"
[[ -z "$MISSING_MAN" ]] \
  || die "labels genome_ids without a latest-ok manifest row: $MISSING_MAN"

# sha256 each labels fna against its manifest row (default full, streamed;
# sample = evenly strided subset) and build the input inventory for
# provenance. Skipped on a reuse run: the triple was already accepted, only
# the cheap count/presence/labels checks above re-run.
if [[ "$STAGE1" == "reuse" ]]; then
  log "stage 0: reusing accepted products; skipping sha256 re-verification"
  log "stage 0: labels set $N_LABELED fna (manifest has $N_OK latest-ok ids, superset allowed)"
else
  TAB=$'\t'
  LC_ALL=C join -t "$TAB" "$TMP/label_ids.txt" "$TMP/ok.tsv" > "$TMP/label_work.tsv" \
    || die "failed to join labels ids with manifest rows"
  printf 'genome_id\tbytes\tsha256\n' > "$TMP/inputs.tsv"
  N_VERIFY=0
  if [[ "$HASH_MODE" == "sample" ]]; then
    STRIDE=$(( (EXPECTED + SAMPLE - 1) / SAMPLE ))
  else
    STRIDE=1
  fi
  i=0
  while IFS=$'\t' read -r gid man_sha man_bytes; do
    f="$ASSEMBLIES_DIR/$gid.fna"
    if (( i % STRIDE == 0 )); then
      [[ -n "$man_sha" ]] || die "manifest row lacks sha256 for $gid"
      got="$(sha256_of "$f")"
      [[ "$got" == "$man_sha" ]] \
        || die "sha256 mismatch vs manifest for $gid ($got != $man_sha)"
      N_VERIFY=$((N_VERIFY + 1))
      if (( N_VERIFY % 1000 == 0 )); then
        log "stage 0: verified $N_VERIFY fna sha256 so far"
      fi
    fi
    printf '%s\t%s\t%s\n' "$gid" "$man_bytes" "$man_sha" >> "$TMP/inputs.tsv"
    i=$((i + 1))
  done < "$TMP/label_work.tsv"
  log "stage 0: verified $N_LABELED fna files (sha256 $HASH_MODE, $N_VERIFY hashed) against manifest; manifest has $N_OK latest-ok ids (superset allowed)"
fi

# ---- stage 1: whole-genome 95% easy-linclust --------------------------------
CANONICAL="easy-linclust --min-seq-id $MIN_SEQ_ID --cov-mode $COV_MODE -c $COVERAGE"
if [[ "$STAGE1" == "reuse" ]]; then
  log "stage 1: reusing existing $CLUSTER_TSV + $INPUTS_NAME + $PROV_NAME (never overwritten)"
else
  if [[ ! -e "$OUT_DIR" ]]; then
    mkdir -p "$OUT_DIR" || die "cannot create output dir $OUT_DIR"
  elif [[ ! -d "$OUT_DIR" ]]; then
    die "output path exists and is not a directory: $OUT_DIR"
  fi
  # stage only the fna files (the raw dir also holds manifest.tsv /
  # .download_done, which mmseqs would try to parse as sequences)
  A_DIR="$(cd "$ASSEMBLIES_DIR" && pwd)"
  mkdir "$TMP/fna_in" || die "cannot create staging dir"
  while IFS= read -r gid; do
    ln -s "$A_DIR/$gid.fna" "$TMP/fna_in/$gid.fna"
  done < "$TMP/label_ids.txt"
  # MMseqs2 18 rejects a directory input ("wrong type (Generic)") — pass the
  # expanded *.fna file list from the staged symlink dir explicitly
  shopt -s nullglob
  STAGED=("$TMP"/fna_in/*.fna)
  shopt -u nullglob
  [[ ${#STAGED[@]} -gt 0 ]] || die "staging produced no fna inputs in $TMP/fna_in"
  PREFIX="$TMP/genome95"
  log "stage 1: run: $MMSEQS_RESOLVED easy-linclust $TMP/fna_in/*.fna (${#STAGED[@]} files) $PREFIX $TMP/tmp --min-seq-id $MIN_SEQ_ID --cov-mode $COV_MODE -c $COVERAGE --threads $THREADS"
  log "canonical: $CANONICAL"
  "$MMSEQS_RESOLVED" easy-linclust "${STAGED[@]}" "$PREFIX" "$TMP/tmp" \
    --min-seq-id "$MIN_SEQ_ID" --cov-mode "$COV_MODE" -c "$COVERAGE" \
    --threads "$THREADS" \
    || die "mmseqs easy-linclust failed"
  # easy-linclust takes an OUTPUT PREFIX; the native TSV is <prefix>_cluster.tsv.
  [[ -s "${PREFIX}_cluster.tsv" ]] || die "mmseqs did not produce ${PREFIX}_cluster.tsv"
  [[ ! -e "$CLUSTER_TSV" ]] || die "refusing to overwrite existing $CLUSTER_TSV"
  [[ ! -e "$INPUTS_TSV" ]] || die "refusing to overwrite existing $INPUTS_TSV"
  [[ ! -e "$PROVENANCE" ]] || die "refusing to overwrite existing $PROVENANCE"
  mv "$TMP/inputs.tsv" "$INPUTS_TSV" || die "failed to install $INPUTS_TSV"
  mv "${PREFIX}_cluster.tsv" "$CLUSTER_TSV" || die "failed to install $CLUSTER_TSV"
  OUT_SHA="$(sha256_of "$CLUSTER_TSV")"
  LIST_SHA="$(sha256_of "$INPUTS_TSV")"
  MAN_SHA="$(sha256_of "$MANIFEST")"
  LAB_SHA="$(sha256_of "$LABELS")"
  CREATED="$(date -u +%Y-%m-%dT%H:%M:%SZ)"
  cat > "$PROVENANCE" <<EOF
{
  "schema_version": 1,
  "tool": "mmseqs",
  "tool_version": "$MMSEQS_VERSION",
  "command": "$MMSEQS_RESOLVED easy-linclust $TMP/fna_in/*.fna $PREFIX $TMP/tmp --min-seq-id $MIN_SEQ_ID --cov-mode $COV_MODE -c $COVERAGE --threads $THREADS",
  "canonical_command": "$CANONICAL",
  "min_seq_id": $MIN_SEQ_ID,
  "cov_mode": $COV_MODE,
  "coverage": $COVERAGE,
  "threads": $THREADS,
  "assemblies_dir": "$A_DIR",
  "expected": $EXPECTED,
  "n_fna": $N_LABELED,
  "n_manifest_ok": $N_OK,
  "hash_mode": "$HASH_MODE",
  "hashes_verified": $N_VERIFY,
  "inputs": {
    "manifest": {"path": "$MANIFEST", "sha256": "$MAN_SHA"},
    "labels": {"path": "$LABELS", "sha256": "$LAB_SHA"},
    "fna_list": {"path": "$INPUTS_NAME", "sha256": "$LIST_SHA", "n": $N_LABELED}
  },
  "output": {"path": "$CLUSTER_TSV", "sha256": "$OUT_SHA"},
  "created_utc": "$CREATED"
}
EOF
  log "stage 1: wrote $CLUSTER_TSV (sha256 $OUT_SHA)"
  log "stage 1: wrote $INPUTS_TSV (n=$N_LABELED)"
  log "stage 1: wrote $PROVENANCE"
fi

# ---- stage 2 (opt-in): freeze the genome_dedup95_purged split ---------------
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
  log "stage 2: run: $PY scripts/15_make_splits.py --labels $LABELS --out-dir $SPLIT_OUT --splits genome_dedup95_purged --cluster-tsv $CLUSTER_TSV --base-split $BASE_SPLIT --base-split-dir $SPLIT_BASE_DIR"
  "$PY" scripts/15_make_splits.py --labels "$LABELS" --out-dir "$SPLIT_OUT" \
    --splits genome_dedup95_purged --cluster-tsv "$CLUSTER_TSV" \
    --base-split "$BASE_SPLIT" --base-split-dir "$SPLIT_BASE_DIR" \
    || die "15_make_splits.py --splits genome_dedup95_purged failed"
  log "stage 2: froze genome_dedup95_purged split into $SPLIT_OUT (base-split $BASE_SPLIT)"
else
  log "stage 2: skipped (pass --with-split to run)"
fi
log "ALL DONE"
