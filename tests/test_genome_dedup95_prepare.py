"""Whole-genome 95% dedup prep (genome_dedup95_purged) — shell driver only.

experiments/genome_dedup95_prepare.sh runs in a tmp repo layout against a
fake mmseqs binary (parses easy-linclust as `<in.fna...> <prefix> <tmp>
[flags...]`, records the expanded input list + argv, rejects a directory
input with the real MMseqs2 18 `wrong type (Generic)` message and the
single-dash `-threads` spelling, and honors the contract by writing
<prefix>_cluster.tsv) and a fake scripts/15_make_splits.py that records
its argv — no real MMseqs2, no large downloads, stdlib only (CI-light).

Pinned behavior:
- dry-run is read-only (labels/fna/manifest counts + missing/extra report,
  zero side effects) but still fails closed on a missing mmseqs binary /
  labels / manifest;
- the working set is the LABELS genome_id set: --expected must equal its
  size; every labels id needs a latest-ok manifest row and a non-empty
  <genome_id>.fna; the on-disk fna set must equal the labels set exactly
  (extra fna rejected even with an ok manifest row); the manifest may hold
  extra latest-ok ids from an earlier full download (superset allowed,
  extra rows without fna are ignored); sha256 (full streamed by default;
  --hash-mode sample strides) verifies the labels fna against their
  manifest rows BEFORE any mkdir or clustering;
- the manifest is append-ordered and the fna glob follows locale
  collation, so every comm/join input stream (manifest id stream, ok_ids,
  fna ids, labels ids) is explicitly re-sorted with LC_ALL=C sort -u at
  the use site — an unordered manifest with a superset must still pass,
  and the fail-closed checks must not be masked;
- easy-linclust is invoked with --min-seq-id 0.95 --cov-mode 1 -c 0.8
  (threads configurable, default 4) on the EXPANDED <tmp>/fna_in/*.fna
  file list (MMseqs2 18 rejects a directory input), and publishes
  genome95_cluster.tsv + genome95_inputs.tsv + provenance (input list,
  hashes, tool version, parameters) with tmp cleanup via the EXIT trap;
- the output root is only created when absent; a complete triple is reused
  for staged --with-split (never overwritten), a partial triple aborts;
- --with-split calls scripts/15_make_splits.py --splits
  genome_dedup95_purged --cluster-tsv ... --out-dir ... --base-split ...
  with PYTHON bypassing conda.
"""

from __future__ import annotations

import hashlib
import json
import os
import shutil
import subprocess
import sys
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[1]
EXPERIMENTS = REPO / "experiments"
PREP = "genome_dedup95_prepare.sh"
BASH = shutil.which("bash")
assert BASH, "host lacks bash"

LABELS_REL = "data/processed/audit_v3/labels_genome_drug.csv"
CLUSTER_REL = "data/processed/genome_dedup95/genome95_cluster.tsv"
INPUTS_REL = "data/processed/genome_dedup95/genome95_inputs.tsv"
PROV_REL = "data/processed/genome_dedup95/genome95_cluster.provenance.json"
SPLIT_OUT_REL = "data/processed/splits_genome_dedup95_purged"
BASE_SPLIT_DIR_REL = "data/processed/splits"
CANONICAL = "easy-linclust --min-seq-id 0.95 --cov-mode 1 -c 0.8"
FAKE_CLUSTER = "gA\tgA\ngA\tgB\ngC\tgC\n"
MMSEQS_REL = "third_party/mmseqs-18-8cc5c/mmseqs/bin/mmseqs"

GENOMES = {
    "G01": ">c1\nACGTACGTACGT\n",
    "G02": ">c1\nTTTTGGGGCCCC\n",
    "G03": ">c1\nAAAACCCCGGGG\n",
    "G04": ">c1\nGGGGTTTTAAAA\n",
}

# Fake mmseqs: `version` answers; `easy-linclust <in.fna...> <prefix> <tmp>
# [flags...]` parses leading *.fna FILES as inputs (MMseqs2 18 rejects a
# directory input — `wrong type (Generic)` — so a directory first-arg aborts
# with the real tool's message), records the expanded input list + prefix +
# tmp (FAKE_MMSEQS_POS: count, inputs..., prefix, tmp) and the flags
# (FAKE_MMSEQS_ARGS), rejects non-empty/symlink-broken fna inputs and the
# single-dash -threads spelling, and writes the native
# <prefix>_cluster.tsv like the real tool contract.
FAKE_MMSEQS = r'''#!/usr/bin/env bash
if [[ "${1:-}" == "version" ]]; then
  echo "18.8cc5c-fake"
  exit 0
fi
if [[ "${1:-}" == "easy-linclust" ]]; then
  shift
  # real MMseqs2 18 rejects a directory input outright (m3, 2026-10-29:
  # `Input database "..." has the wrong type (Generic)`)
  if [[ -d "${1:-}" ]]; then
    echo "fake mmseqs: Input database \"$1\" has the wrong type (Generic)" >&2
    exit 2
  fi
  inputs=()
  while [[ $# -gt 0 && "$1" == *.fna ]]; do
    inputs+=("$1")
    shift
  done
  prefix="${1:-}"
  tmp="${2:-}"
  if [[ ${#inputs[@]} -eq 0 || -z "$prefix" || -z "$tmp" ]]; then
    echo "fake mmseqs: easy-linclust needs <in.fna...> <prefix> <tmp> [flags]" >&2
    exit 2
  fi
  shift 2
  flags=("$@")
  if [[ -n "${FAKE_MMSEQS_ARGS:-}" ]]; then
    printf '%s\n' "${flags[@]}" > "$FAKE_MMSEQS_ARGS"
  fi
  if [[ -n "${FAKE_MMSEQS_POS:-}" ]]; then
    {
      printf '%s\n' "${#inputs[@]}"
      printf '%s\n' "${inputs[@]}"
      printf '%s\n' "$prefix" "$tmp"
    } > "$FAKE_MMSEQS_POS"
  fi
  # every input must be a non-empty fna file (symlinks must resolve)
  for x in "${inputs[@]}"; do
    if [[ -d "$x" ]]; then
      echo "fake mmseqs: directory input $x" >&2
      exit 2
    fi
    if [[ ! -s "$x" ]]; then
      echo "fake mmseqs: missing or empty input $x" >&2
      exit 2
    fi
  done
  # real MMseqs2 rejects the single-dash spelling: `Unrecognized parameter
  # "-threads". Did you mean "--threads"` (m3, 2026-10-29) — pin the fix
  for a in "${flags[@]}"; do
    if [[ "$a" == "-threads" ]]; then
      echo 'fake mmseqs: Unrecognized parameter "-threads". Did you mean "--threads"' >&2
      exit 2
    fi
  done
  if [[ "${FAKE_MMSEQS_FAIL:-}" == "1" ]]; then
    echo "fake mmseqs: injected failure" >&2
    exit 3
  fi
  mkdir -p "$tmp"
  printf 'gA\tgA\ngA\tgB\ngC\tgC\n' > "${prefix}_cluster.tsv"
  exit 0
fi
echo "fake mmseqs: unknown command ${1:-}" >&2
exit 2
'''

# Fake script 15 for the --with-split wiring test: records argv, nothing else.
FAKE_SPLIT_RECORDER = '''import json
import os
import sys

with open(os.environ["FAKE_SPLIT_RUNS"], "a") as fh:
    fh.write(json.dumps(sys.argv[1:]) + "\\n")
'''


def _sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _write_manifest(assemblies: Path, rows: list) -> None:
    """Rewrite manifest.tsv with rows in the given (possibly shuffled) order.

    rows: iterable of (genome_id, seq_or_None). seq writes the fna too;
    None records a manifest row WITHOUT an fna (historical superset row).
    """
    lines = ["genome_id,species,n_contigs,bp,bytes,sha256,status,ts"]
    for gid, seq in rows:
        if seq is not None:
            body = assemblies / f"{gid}.fna"
            body.write_text(seq)
            nbytes, sha = body.stat().st_size, _sha(body)
        else:
            nbytes, sha = 9, "0" * 64
        lines.append(
            f"{gid},Escherichia coli,1,{len(seq or 'x')},{nbytes},{sha},ok,2026-10-29T00:00:00"
        )
    (assemblies / "manifest.tsv").write_text("\n".join(lines) + "\n")


@pytest.fixture
def repo(tmp_path: Path) -> tuple[Path, Path]:
    """(repo_root, assemblies_dir) with the real prep script + fakes."""
    root = tmp_path / "repo"
    (root / "experiments").mkdir(parents=True)
    (root / "scripts").mkdir()
    (root / "logs").mkdir()
    (root / "tmproot").mkdir()
    shutil.copy(EXPERIMENTS / PREP, root / "experiments" / PREP)
    (root / "scripts" / "15_make_splits.py").write_text(FAKE_SPLIT_RECORDER)
    labels = root / LABELS_REL
    labels.parent.mkdir(parents=True, exist_ok=True)
    labels.write_text(
        "genome_id,drug,sir\n"
        "G01,cefotaxime,S\nG02,cefotaxime,R\nG03,cefotaxime,S\nG04,cefotaxime,R\n"
    )
    # default --mmseqs path exists inside the tmp repo so the CLI default is
    # what actually runs; a missing-binary test overrides --mmseqs instead
    fake = root / MMSEQS_REL
    fake.parent.mkdir(parents=True)
    fake.write_text(FAKE_MMSEQS)
    fake.chmod(0o755)
    assemblies = tmp_path / "assemblies"
    assemblies.mkdir()
    manifest = assemblies / "manifest.tsv"
    rows = ["genome_id,species,n_contigs,bp,bytes,sha256,status,ts"]
    for gid, seq in GENOMES.items():
        body = assemblies / f"{gid}.fna"
        body.write_text(seq)
        rows.append(
            f"{gid},Escherichia coli,1,{len(seq)},{body.stat().st_size},"
            f"{_sha(body)},ok,2026-10-28T00:00:00"
        )
    manifest.write_text("\n".join(rows) + "\n")
    return root, assemblies


def run_prep(root: Path, assemblies: Path, *args: str, **extra) -> subprocess.CompletedProcess:
    env = os.environ.copy()
    env.update({
        "CONDA_DEFAULT_ENV": "test",  # skip the conda activate block
        "PYTHON": sys.executable,
        "FAKE_MMSEQS_ARGS": str(root / "logs" / "fake_mmseqs_args.txt"),
        "FAKE_MMSEQS_POS": str(root / "logs" / "fake_mmseqs_pos.txt"),
        "FAKE_SPLIT_RUNS": str(root / "logs" / "fake_split_runs.txt"),
        "TMPDIR": str(root / "tmproot"),
    })
    env.update(extra)
    return subprocess.run(
        [BASH, str(root / "experiments" / PREP),
         "--assemblies-dir", str(assemblies), "--expected", "4", *args],
        cwd=root, env=env, capture_output=True, text=True, timeout=120,
    )


def _args_log(root: Path) -> list[str]:
    return (root / "logs" / "fake_mmseqs_args.txt").read_text().splitlines()


def _assert_no_side_effects(root: Path):
    assert not (root / "data/processed/genome_dedup95").exists()
    assert not (root / SPLIT_OUT_REL).exists()
    assert not list((root / "tmproot").iterdir())
    assert not (root / "logs" / "fake_mmseqs_args.txt").exists()
    assert not (root / "logs" / "fake_mmseqs_pos.txt").exists()
    assert not (root / "logs" / "fake_split_runs.txt").exists()


# ---------------------------------------------------------------- preflight


def test_dry_run_preflight_zero_side_effects(repo):
    root, assemblies = repo
    proc = run_prep(root, assemblies, "--dry-run", "--with-split")
    assert proc.returncode == 0, proc.stderr
    assert "DRY RUN" in proc.stdout
    assert "fna on disk: 4 (labels 4, expected 4)" in proc.stdout
    assert "missing: none" in proc.stdout
    assert CANONICAL in proc.stdout
    assert "stage 1: would run" in proc.stdout
    assert "<tmp>/fna_in/*.fna" in proc.stdout  # expanded file list, not a dir
    assert "stage 2: would run" in proc.stdout  # --with-split requested
    assert "18.8cc5c-fake" in proc.stdout  # version preflight ran
    _assert_no_side_effects(root)


def test_dry_run_reports_missing_fna_without_failing(repo):
    root, assemblies = repo
    (assemblies / "G04.fna").unlink()
    proc = run_prep(root, assemblies, "--dry-run")
    assert proc.returncode == 0, proc.stderr
    assert "fna on disk: 3 (labels 4, expected 4)" in proc.stdout
    assert "MISSING: 1 labels genome_id(s) without fna" in proc.stdout
    _assert_no_side_effects(root)


def test_missing_binary_labels_manifest_fail_even_dry_run(repo):
    root, assemblies = repo
    absent = str(root / "nope" / "mmseqs")
    for args, setup, needle in (
        (("--dry-run", "--mmseqs", absent), lambda: None, "mmseqs2 binary unavailable"),
        (("--mmseqs", absent), lambda: None, "mmseqs2 binary unavailable"),
        (("--dry-run",), lambda: (root / LABELS_REL).unlink(), "missing or empty labels"),
        ((), lambda: (root / LABELS_REL).unlink(), "missing or empty labels"),
        (("--dry-run",), lambda: (assemblies / "manifest.tsv").unlink(),
         "missing or empty manifest"),
        ((), lambda: (assemblies / "manifest.tsv").unlink(),
         "missing or empty manifest"),
    ):
        setup()
        proc = run_prep(root, assemblies, *args)
        assert proc.returncode != 0, (args, proc.stdout)
        assert needle in proc.stderr, proc.stderr
        assert not (root / "data/processed/genome_dedup95").exists()
        # restore the removed input for the next scenario
        if not (root / LABELS_REL).exists():
            (root / LABELS_REL).write_text(
                "genome_id,drug,sir\n"
                "G01,cefotaxime,S\nG02,cefotaxime,R\n"
                "G03,cefotaxime,S\nG04,cefotaxime,R\n"
            )
        if not (assemblies / "manifest.tsv").exists():
            rows = ["genome_id,species,n_contigs,bp,bytes,sha256,status,ts"]
            for gid, seq in GENOMES.items():
                body = assemblies / f"{gid}.fna"
                rows.append(
                    f"{gid},Escherichia coli,1,{len(seq)},{body.stat().st_size},"
                    f"{_sha(body)},ok,2026-10-28T00:00:00"
                )
            (assemblies / "manifest.tsv").write_text("\n".join(rows) + "\n")


# ------------------------------------------------------------- stage 0 gates


def test_expected_count_mismatch_fails_closed(repo):
    root, assemblies = repo
    proc = run_prep(root, assemblies, "--expected", "5")
    assert proc.returncode != 0
    assert "labels have 4 unique genome_ids, expected 5" in proc.stderr
    assert not (root / "data/processed/genome_dedup95").exists()
    assert not list((root / "tmproot").iterdir())  # trap cleaned the tmpdir


def test_missing_fna_fails_closed_before_clustering(repo):
    root, assemblies = repo
    (assemblies / "G04.fna").unlink()
    proc = run_prep(root, assemblies)
    assert proc.returncode != 0
    assert "labels genome_ids without a non-empty <genome_id>.fna: G04" in proc.stderr
    assert not (root / "data/processed/genome_dedup95").exists()
    assert not (root / "logs" / "fake_mmseqs_args.txt").exists()  # mmseqs never ran
    assert not list((root / "tmproot").iterdir())


def test_stray_fna_without_manifest_id_fails_closed(repo):
    root, assemblies = repo
    (assemblies / "STRAY.fna").write_text(">x\nACGT\n")
    proc = run_prep(root, assemblies)
    assert proc.returncode != 0
    assert "fna files outside the labels set: STRAY" in proc.stderr
    assert not (root / "data/processed/genome_dedup95").exists()
    assert not (root / "logs" / "fake_mmseqs_args.txt").exists()


def test_extra_fna_rejected_even_with_ok_manifest_row(repo):
    """An extra fna WITH a latest-ok manifest row is still clustering pollution;
    the manifest rows are written in shuffled order to prove the sortedness
    fix cannot mask the fail-closed check."""
    root, assemblies = repo
    _write_manifest(assemblies, [
        ("H01", ">x\nACGTACGT\n"),  # extra fna + ok row, placed FIRST
        ("G03", GENOMES["G03"]), ("G01", GENOMES["G01"]),
        ("G02", GENOMES["G02"]), ("G04", GENOMES["G04"]),
    ])
    proc = run_prep(root, assemblies)
    assert proc.returncode != 0
    assert "fna files outside the labels set: H01" in proc.stderr
    assert not (root / "data/processed/genome_dedup95").exists()
    assert not (root / "logs" / "fake_mmseqs_args.txt").exists()


def test_manifest_superset_extra_history_rows_pass(repo):
    """The append-only raw manifest may hold extra latest-ok ids (earlier full
    download) without fna files; the labels subset is what gets accepted."""
    root, assemblies = repo
    with (assemblies / "manifest.tsv").open("a") as fh:
        for k in ("H01", "H02", "H03"):
            fh.write(
                f"{k},Escherichia coli,1,9,9,"
                f"{'0' * 64},ok,2026-10-29T00:00:00\n"
            )
    proc = run_prep(root, assemblies)
    assert proc.returncode == 0, proc.stderr
    prov = json.loads((root / PROV_REL).read_text())
    assert prov["n_fna"] == 4  # labels set only
    assert prov["n_manifest_ok"] == 7  # labels + extra history rows
    assert prov["hashes_verified"] == 4
    lines = (root / INPUTS_REL).read_text().splitlines()
    ids = [line.split("\t")[0] for line in lines[1:]]
    assert ids == ["G01", "G02", "G03", "G04"]  # H* never inventoried


def test_labels_id_missing_manifest_row_fails_closed(repo):
    root, assemblies = repo
    labels = root / LABELS_REL
    labels.write_text(labels.read_text() + "G05,cefotaxime,S\n")
    # fna present but never recorded in the manifest -> acceptance blocked
    (assemblies / "G05.fna").write_text(">c1\nACGTACGT\n")
    # shuffled manifest order: the missing-row check must still fire
    _write_manifest(assemblies, [
        ("G04", GENOMES["G04"]), ("G01", GENOMES["G01"]),
        ("G03", GENOMES["G03"]), ("G02", GENOMES["G02"]),
    ])
    proc = run_prep(root, assemblies, "--expected", "5")
    assert proc.returncode != 0
    assert "labels genome_ids without a latest-ok manifest row: G05" in proc.stderr
    assert not (root / "data/processed/genome_dedup95").exists()
    assert not (root / "logs" / "fake_mmseqs_args.txt").exists()


def test_labels_id_manifest_row_without_fna_fails_closed(repo):
    root, assemblies = repo
    labels = root / LABELS_REL
    labels.write_text(labels.read_text() + "G05,cefotaxime,S\n")
    # G05 has a latest-ok manifest row (no fna written); shuffled order
    _write_manifest(assemblies, [
        ("G05", None), ("G02", GENOMES["G02"]), ("G04", GENOMES["G04"]),
        ("G01", GENOMES["G01"]), ("G03", GENOMES["G03"]),
    ])
    proc = run_prep(root, assemblies, "--expected", "5")
    assert proc.returncode != 0
    assert "labels genome_ids without a non-empty <genome_id>.fna: G05" in proc.stderr
    assert not (root / "data/processed/genome_dedup95").exists()
    assert not (root / "logs" / "fake_mmseqs_args.txt").exists()


def test_unordered_manifest_superset_passes(repo):
    """Regression for `comm: ... not in sorted order` (m3, 2026-10-29): the
    manifest is append-ordered and the fna glob follows locale collation, so
    every comm/join input stream must be re-sorted under LC_ALL=C at the use
    site. A shuffled manifest with extra history rows must pass both the
    dry-run report and the real acceptance run."""
    root, assemblies = repo
    _write_manifest(assemblies, [
        ("G03", GENOMES["G03"]), ("H01", None), ("G01", GENOMES["G01"]),
        ("H02", None), ("G04", GENOMES["G04"]), ("G02", GENOMES["G02"]),
        ("H03", None),
    ])
    proc = run_prep(root, assemblies, "--dry-run")
    assert proc.returncode == 0, proc.stderr
    assert "not in sorted order" not in proc.stderr
    assert "manifest: 7 unique latest-ok" in proc.stdout
    assert "missing: none" in proc.stdout
    proc = run_prep(root, assemblies)
    assert proc.returncode == 0, proc.stderr
    assert "not in sorted order" not in proc.stderr
    prov = json.loads((root / PROV_REL).read_text())
    assert prov["n_fna"] == 4 and prov["n_manifest_ok"] == 7
    ids = [line.split("\t")[0]
           for line in (root / INPUTS_REL).read_text().splitlines()[1:]]
    assert ids == ["G01", "G02", "G03", "G04"]


def test_hash_mismatch_fails_closed_before_clustering(repo):
    root, assemblies = repo
    (assemblies / "G02.fna").write_text(">c1\nGGGGGGGGGGGG\n")  # manifest stale
    proc = run_prep(root, assemblies)
    assert proc.returncode != 0
    assert "sha256 mismatch vs manifest for G02" in proc.stderr
    assert not (root / "data/processed/genome_dedup95").exists()
    assert not (root / "logs" / "fake_mmseqs_args.txt").exists()
    assert not list((root / "tmproot").iterdir())


# ----------------------------------------------------------------- stage 1


def test_real_run_params_prefix_staging_and_cleanup(repo):
    root, assemblies = repo
    proc = run_prep(root, assemblies)
    assert proc.returncode == 0, proc.stderr
    cluster = root / CLUSTER_REL
    assert cluster.read_text() == FAKE_CLUSTER  # <prefix>_cluster.tsv content
    # exact canonical params, threads default 4 adjacent to -c
    args = _args_log(root)
    i = args.index("--min-seq-id")
    assert args[i + 1] == "0.95"
    assert args[i + 2:i + 6] == ["--cov-mode", "1", "-c", "0.8"]
    assert args[i + 6:i + 8] == ["--threads", "4"]
    assert CANONICAL in proc.stdout
    assert "fna_in/*.fna" in proc.stdout  # expanded file list, not a dir
    # input contract: expanded staged *.fna file list (never a directory,
    # never the raw dir), genome95 prefix + tmp under TMPDIR, all cleaned up
    lines = (root / "logs" / "fake_mmseqs_pos.txt").read_text().splitlines()
    tmp_root = str(root / "tmproot")
    n_inputs = int(lines[0])
    inputs = lines[1:1 + n_inputs]
    prefix, tmp = lines[1 + n_inputs], lines[2 + n_inputs]
    assert n_inputs == 4
    staged = tmp_root + "/amr_genome_dedup95_"  # mktemp -d inside TMPDIR
    for p in inputs:
        assert p.startswith(staged) and "/fna_in/" in p and p.endswith(".fna")
        assert "manifest" not in p and "download_done" not in p
    assert sorted(p.rsplit("/", 1)[1] for p in inputs) \
        == [f"{g}.fna" for g in sorted(GENOMES)]
    assert prefix.startswith(tmp_root) and prefix.endswith("/genome95")
    assert tmp.startswith(tmp_root)
    assert not list((root / "tmproot").iterdir())  # EXIT trap cleanup


def test_fake_mmseqs_rejects_directory_input(tmp_path: Path):
    """Pins the m3 failure mode: MMseqs2 18 refuses a directory as the
    easy-linclust input database (`wrong type (Generic)`), so the driver's
    expanded-file-list contract is enforced by the fake too."""
    fake = tmp_path / "mmseqs"
    fake.write_text(FAKE_MMSEQS)
    fake.chmod(0o755)
    db = tmp_path / "fna_in"
    db.mkdir()
    proc = subprocess.run(
        [str(fake), "easy-linclust", str(db), str(tmp_path / "out"), str(tmp_path / "tmp")],
        capture_output=True, text=True, timeout=30,
    )
    assert proc.returncode != 0
    assert "wrong type (Generic)" in proc.stderr


def test_threads_override(repo):
    root, assemblies = repo
    proc = run_prep(root, assemblies, "--threads", "2")
    assert proc.returncode == 0, proc.stderr
    args = _args_log(root)
    assert args[args.index("--threads") + 1] == "2"


def test_hash_mode_sample_skips_unsampled_files(repo):
    root, assemblies = repo
    # sorted ids G01..G04, stride ceil(4/2)=2 -> only G01/G03 hashed;
    # a tampered G04 therefore survives in sample mode (full mode would abort)
    (assemblies / "G04.fna").write_text(">c1\nCCCCCCCCCCCC\n")
    proc = run_prep(root, assemblies, "--hash-mode", "sample", "--sample", "2")
    assert proc.returncode == 0, proc.stderr
    prov = json.loads((root / PROV_REL).read_text())
    assert prov["hash_mode"] == "sample"
    assert prov["hashes_verified"] == 2


def test_provenance_and_inputs_inventory(repo):
    root, assemblies = repo
    proc = run_prep(root, assemblies)
    assert proc.returncode == 0, proc.stderr
    prov = json.loads((root / PROV_REL).read_text())
    assert prov["tool"] == "mmseqs" and prov["tool_version"] == "18.8cc5c-fake"
    assert prov["canonical_command"] == CANONICAL
    assert prov["min_seq_id"] == 0.95 and prov["cov_mode"] == 1 and prov["coverage"] == 0.8
    assert prov["threads"] == 4
    assert prov["expected"] == 4 and prov["n_fna"] == 4
    assert prov["n_manifest_ok"] == 4
    assert prov["hash_mode"] == "full" and prov["hashes_verified"] == 4
    assert prov["inputs"]["manifest"] == {
        "path": str(assemblies / "manifest.tsv"),
        "sha256": _sha(assemblies / "manifest.tsv"),
    }
    assert prov["inputs"]["labels"] == {
        "path": LABELS_REL, "sha256": _sha(root / LABELS_REL),
    }
    assert prov["inputs"]["fna_list"] == {
        "path": "genome95_inputs.tsv",
        "sha256": _sha(root / INPUTS_REL),
        "n": 4,
    }
    assert prov["output"] == {"path": CLUSTER_REL, "sha256": _sha(root / CLUSTER_REL)}
    # input inventory: sorted genome_ids with bytes + manifest sha256
    lines = (root / INPUTS_REL).read_text().splitlines()
    assert lines[0] == "genome_id\tbytes\tsha256"
    ids = [line.split("\t")[0] for line in lines[1:]]
    assert ids == ["G01", "G02", "G03", "G04"]
    g01 = lines[1].split("\t")
    assert g01[1] == str((assemblies / "G01.fna").stat().st_size)
    assert g01[2] == _sha(assemblies / "G01.fna")


def test_mmseqs_failure_fails_closed_and_cleans_tmp(repo):
    root, assemblies = repo
    proc = run_prep(root, assemblies, FAKE_MMSEQS_FAIL="1")
    assert proc.returncode != 0
    assert "easy-linclust failed" in proc.stderr
    assert not (root / CLUSTER_REL).exists()
    assert not (root / INPUTS_REL).exists()
    assert not (root / PROV_REL).exists()
    assert not list((root / "tmproot").iterdir())


# ------------------------------------------------- overwrite guards + stage 2


def test_refuses_partial_outputs_and_reuses_complete_triple(repo):
    root, assemblies = repo
    out = root / "data/processed/genome_dedup95"
    out.mkdir(parents=True)
    sentinel = out / "genome95_cluster.tsv"
    sentinel.write_text("sentinel\n")
    proc = run_prep(root, assemblies)
    assert proc.returncode != 0
    assert "incomplete genome_dedup95 outputs" in proc.stderr
    assert sentinel.read_text() == "sentinel\n"
    assert not (root / "logs" / "fake_mmseqs_args.txt").exists()  # mmseqs never ran

    # complete triple -> stage 1 reused, never rewritten, mmseqs never reruns
    (out / "genome95_inputs.tsv").write_text("sentinel-list\n")
    (out / "genome95_cluster.provenance.json").write_text('{"sentinel": true}\n')
    proc = run_prep(root, assemblies, "--with-split")
    assert proc.returncode == 0, proc.stderr
    assert "reusing existing" in proc.stdout
    assert sentinel.read_text() == "sentinel\n"
    assert (out / "genome95_inputs.tsv").read_text() == "sentinel-list\n"
    assert (out / "genome95_cluster.provenance.json").read_text() == '{"sentinel": true}\n'
    assert not (root / "logs" / "fake_mmseqs_args.txt").exists()
    runs = (root / "logs" / "fake_split_runs.txt").read_text().splitlines()
    assert len(runs) == 1  # stage 2 still ran against the reused cluster


def test_with_split_runs_script15_with_expected_args(repo):
    root, assemblies = repo
    proc = run_prep(root, assemblies, "--with-split")
    assert proc.returncode == 0, proc.stderr
    runs = (root / "logs" / "fake_split_runs.txt").read_text().splitlines()
    assert len(runs) == 1
    # cwd=repo + relative path: only the tmp repo's scripts/15_make_splits.py
    # exists there, so a recorded run proves the invocation path too.
    assert json.loads(runs[0]) == [
        "--labels", LABELS_REL,
        "--out-dir", SPLIT_OUT_REL,
        "--splits", "genome_dedup95_purged",
        "--cluster-tsv", CLUSTER_REL,
        "--base-split", "random",
        "--base-split-dir", BASE_SPLIT_DIR_REL,
    ]


def test_base_split_override_recorded(repo):
    root, assemblies = repo
    proc = run_prep(root, assemblies, "--with-split", "--base-split", "time")
    assert proc.returncode == 0, proc.stderr
    runs = (root / "logs" / "fake_split_runs.txt").read_text().splitlines()
    argv = json.loads(runs[0])
    assert argv[argv.index("--base-split") + 1] == "time"


def test_dry_run_never_executes_split_or_mmseqs(repo):
    root, assemblies = repo
    proc = run_prep(root, assemblies, "--dry-run", "--with-split")
    assert proc.returncode == 0, proc.stderr
    assert "stage 2: would run" in proc.stdout
    assert not (root / "logs" / "fake_split_runs.txt").exists()
    assert not (root / "logs" / "fake_mmseqs_args.txt").exists()
