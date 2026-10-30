"""Whole-genome ANI 99% minimal-purge prep (Mash) — shell driver only.

experiments/genome_ani99_prepare.sh runs in a tmp repo layout against a
fake mash binary (parses `triangle -l <list> -k 21 -s 1000 -p N -E -d 0.01`,
validates the list file entries, records argv, emits a preset edge list)
and a fake scripts/15_make_splits.py that records its argv — no real Mash,
no large downloads, stdlib only (CI-light).

Pinned behavior:
- dry-run is read-only (labels/fna counts + missing/extra report, zero side
  effects) but fails closed on a missing mash binary / labels / assemblies;
- the working set is the LABELS genome_id set: --expected must equal its
  size and the on-disk fna set must equal the labels set exactly (extra or
  missing fna abort); no manifest, no mmseqs;
- real runs invoke `mash triangle -l <list> -k 21 -s 1000 -p <threads> -E
  -d 0.01`, keep only edges with distance <= 0.01, normalize endpoints to
  genome ids (basename, strip .fna, '.con.' contig accessions collapse onto
  the genome prefix), union-find connected components -> rep/member
  genome99_cluster.tsv with rep = lexicographically smallest genome_id of
  the component, plus genome99_edges.tsv / genome99_inputs.list /
  provenance (mash version, k/s/distance, input hashes, edge/component
  counts); an edge endpoint outside the labels set aborts (fail-closed),
  and an empty edge list leaves every genome a singleton;
- the output root is only created when absent; a complete quadruple is
  reused for staged --with-split (never overwritten), a partial quadruple
  aborts; mash tmp work is always cleaned by the EXIT trap;
- --with-split calls scripts/15_make_splits.py --splits
  genome_dedup95_purged --cluster-tsv ... --base-split ... --min-seq-id
  0.99 with PYTHON bypassing conda.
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
PREP = "genome_ani99_prepare.sh"
BASH = shutil.which("bash")
assert BASH, "host lacks bash"

LABELS_REL = "data/processed/audit_v3/labels_genome_drug.csv"
CLUSTER_REL = "data/processed/genome_ani99/genome99_cluster.tsv"
EDGES_REL = "data/processed/genome_ani99/genome99_edges.tsv"
INPUTS_REL = "data/processed/genome_ani99/genome99_inputs.list"
PROV_REL = "data/processed/genome_ani99/genome99_cluster.provenance.json"
SPLIT_OUT_REL = "data/processed/splits_genome_ani99_purged"
BASE_SPLIT_DIR_REL = "data/processed/splits"
CANONICAL = "triangle -k 21 -s 1000 -E -d 0.01"
MASH_REL = "third_party/mash/bin/mash"

GENOMES = {
    "G01": ">c1\nACGTACGTACGT\n",
    "G02": ">c1\nTTTTGGGGCCCC\n",
    "G03": ">c1\nAAAACCCCGGGG\n",
    "G04": ">c1\nGGGGTTTTAAAA\n",
}

# Fake mash: `--version` answers; `triangle -l list -k K -s S -p N -E -d D`
# records argv, validates the list file (exists, non-empty, every entry a
# non-empty file — the staged symlinks must resolve), and prints the preset
# edge list from FAKE_MASH_EDGES (or nothing when unset/empty).
FAKE_MASH = r'''#!/usr/bin/env bash
if [[ "${1:-}" == "--version" ]]; then
  echo "2.3-fake"
  exit 0
fi
if [[ "${1:-}" == "triangle" ]]; then
  shift
  if [[ -n "${FAKE_MASH_ARGS:-}" ]]; then
    printf '%s\n' "$@" > "$FAKE_MASH_ARGS"
  fi
  list=""
  while [[ $# -gt 0 ]]; do
    case "$1" in
      -l) list="${2:-}"; shift 2 ;;
      -k|-s|-p|-d) shift 2 ;;
      -E) shift ;;
      *) echo "fake mash: unknown arg $1" >&2; exit 2 ;;
    esac
  done
  if [[ -z "$list" || ! -s "$list" ]]; then
    echo "fake mash: missing or empty -l list" >&2
    exit 2
  fi
  while IFS= read -r p; do
    if [[ ! -s "$p" ]]; then
      echo "fake mash: list entry missing or empty: $p" >&2
      exit 2
    fi
  done < "$list"
  if [[ "${FAKE_MASH_FAIL:-}" == "1" ]]; then
    echo "fake mash: injected failure" >&2
    exit 3
  fi
  if [[ -n "${FAKE_MASH_EDGES:-}" ]]; then
    cat "$FAKE_MASH_EDGES"
  fi
  exit 0
fi
echo "fake mash: unknown command ${1:-}" >&2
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
    # default --mash path exists inside the tmp repo so the CLI default runs;
    # a missing-binary test overrides --mash instead
    fake = root / MASH_REL
    fake.parent.mkdir(parents=True)
    fake.write_text(FAKE_MASH)
    fake.chmod(0o755)
    assemblies = tmp_path / "assemblies"
    assemblies.mkdir()
    for gid, seq in GENOMES.items():
        (assemblies / f"{gid}.fna").write_text(seq)
    return root, assemblies


def run_prep(root: Path, assemblies: Path, *args: str, **extra) -> subprocess.CompletedProcess:
    env = os.environ.copy()
    env.update({
        "CONDA_DEFAULT_ENV": "test",  # skip the conda activate block
        "PYTHON": sys.executable,
        "FAKE_MASH_ARGS": str(root / "logs" / "fake_mash_args.txt"),
        "FAKE_SPLIT_RUNS": str(root / "logs" / "fake_split_runs.txt"),
        "TMPDIR": str(root / "tmproot"),
    })
    env.update(extra)
    return subprocess.run(
        [BASH, str(root / "experiments" / PREP),
         "--assemblies-dir", str(assemblies), "--expected", "4", *args],
        cwd=root, env=env, capture_output=True, text=True, timeout=120,
    )


def _write_edges(repo_root: Path, text: str) -> Path:
    p = repo_root / "logs" / "edges_input.txt"
    p.write_text(text)
    return p


def _assert_no_side_effects(root: Path):
    assert not (root / "data/processed/genome_ani99").exists()
    assert not (root / SPLIT_OUT_REL).exists()
    assert not list((root / "tmproot").iterdir())
    assert not (root / "logs" / "fake_mash_args.txt").exists()
    assert not (root / "logs" / "fake_split_runs.txt").exists()


# ---------------------------------------------------------------- preflight


def test_dry_run_preflight_zero_side_effects(repo):
    root, assemblies = repo
    proc = run_prep(root, assemblies, "--dry-run", "--with-split")
    assert proc.returncode == 0, proc.stderr
    assert "DRY RUN" in proc.stdout
    assert "fna on disk: 4 (labels 4, expected 4)" in proc.stdout
    assert "missing: none" in proc.stdout
    assert "2.3-fake" in proc.stdout  # version preflight ran
    assert CANONICAL in proc.stdout
    assert "stage 1: would run" in proc.stdout
    assert "stage 2: would run" in proc.stdout  # --with-split requested
    _assert_no_side_effects(root)


def test_missing_mash_labels_assemblies_fail_even_dry_run(repo):
    root, assemblies = repo
    absent = str(root / "nope" / "mash")
    for args, setup, needle in (
        (("--dry-run", "--mash", absent), lambda: None, "mash binary unavailable"),
        (("--mash", absent), lambda: None, "mash binary unavailable"),
        (("--dry-run",), lambda: (root / LABELS_REL).unlink(), "missing or empty labels"),
        ((), lambda: (root / LABELS_REL).unlink(), "missing or empty labels"),
        (("--dry-run",), lambda: shutil.rmtree(assemblies), "assemblies dir not found"),
        ((), lambda: shutil.rmtree(assemblies), "assemblies dir not found"),
    ):
        setup()
        proc = run_prep(root, assemblies, *args)
        assert proc.returncode != 0, (args, proc.stdout)
        assert needle in proc.stderr, proc.stderr
        assert not (root / "data/processed/genome_ani99").exists()
        # restore removed inputs for the next scenario
        if not (root / LABELS_REL).exists():
            (root / LABELS_REL).write_text(
                "genome_id,drug,sir\n"
                "G01,cefotaxime,S\nG02,cefotaxime,R\n"
                "G03,cefotaxime,S\nG04,cefotaxime,R\n"
            )
        if not assemblies.exists():
            assemblies.mkdir()
            for gid, seq in GENOMES.items():
                (assemblies / f"{gid}.fna").write_text(seq)


def test_labels_fna_set_mismatch_fails_closed(repo):
    root, assemblies = repo
    (assemblies / "G04.fna").unlink()
    proc = run_prep(root, assemblies)
    assert proc.returncode != 0
    assert "labels genome_ids without a non-empty <genome_id>.fna: G04" in proc.stderr
    assert not (root / "data/processed/genome_ani99").exists()
    assert not list((root / "tmproot").iterdir())

    (assemblies / "STRAY.fna").write_text(">x\nACGT\n")
    proc = run_prep(root, assemblies)
    assert proc.returncode != 0
    assert "fna files outside the labels set: STRAY" in proc.stderr


# ----------------------------------------------------------------- stage 1


def test_real_run_builds_components_with_lexicographic_rep(repo):
    root, assemblies = repo
    edges = _write_edges(root,
                         "/nonexistent/x/G03.fna\tG01\t0.005\n"
                         "G02.con.7\tG04\t0.001\n")
    proc = run_prep(root, assemblies, FAKE_MASH_EDGES=str(edges))
    assert proc.returncode == 0, proc.stderr
    # {G01,G03} rep G01; {G02,G04} rep G02 (contig G02.con.7 collapses)
    assert (root / CLUSTER_REL).read_text() == (
        "G01\tG01\nG01\tG03\nG02\tG02\nG02\tG04\n")
    # normalized edge list kept verbatim (path/.fna/.con. stripped)
    assert (root / EDGES_REL).read_text() == (
        "G03\tG01\t0.005\nG02\tG04\t0.001\n")
    # exact mash invocation
    args = (root / "logs" / "fake_mash_args.txt").read_text().splitlines()
    assert args[0] == "-l"
    assert args[1].startswith(str(root / "tmproot"))  # tmp list
    i = args.index("-k")
    assert args[i + 1] == "21"
    assert args[args.index("-s") + 1] == "1000"
    assert args[args.index("-p") + 1] == "4"  # --threads default
    assert "-E" in args
    assert args[args.index("-d") + 1] == "0.01"
    # tmp workdir cleaned by the EXIT trap
    assert not list((root / "tmproot").iterdir())


def test_threads_override(repo):
    root, assemblies = repo
    proc = run_prep(root, assemblies, "--threads", "2")
    assert proc.returncode == 0, proc.stderr
    args = (root / "logs" / "fake_mash_args.txt").read_text().splitlines()
    assert args[args.index("-p") + 1] == "2"


def test_distance_threshold_filters_edges(repo):
    root, assemblies = repo
    edges = _write_edges(root,
                         "G01\tG03\t0.01\n"      # == threshold -> kept
                         "G01\tG04\t0.02\n"      # above -> dropped
                         "G02\tG04\t0.0100001\n")  # above -> dropped
    proc = run_prep(root, assemblies, FAKE_MASH_EDGES=str(edges))
    assert proc.returncode == 0, proc.stderr
    assert (root / EDGES_REL).read_text() == "G01\tG03\t0.01\n"
    assert (root / CLUSTER_REL).read_text() == (
        "G01\tG01\nG01\tG03\nG02\tG02\nG04\tG04\n")
    prov = json.loads((root / PROV_REL).read_text())
    assert prov["n_edges"] == 1 and prov["n_components"] == 3


def test_contig_accessions_collapse_onto_genome(repo):
    root, assemblies = repo
    edges = _write_edges(root,
                         "G01.con.1\tG02\t0.002\n"
                         "G01.con.2\tG03\t0.003\n")
    proc = run_prep(root, assemblies, FAKE_MASH_EDGES=str(edges))
    assert proc.returncode == 0, proc.stderr
    assert (root / CLUSTER_REL).read_text() == (
        "G01\tG01\nG01\tG02\nG01\tG03\nG04\tG04\n")
    prov = json.loads((root / PROV_REL).read_text())
    assert prov["n_edges"] == 2 and prov["n_components"] == 2


def test_empty_edge_list_all_singletons(repo):
    root, assemblies = repo
    edges = _write_edges(root, "")
    proc = run_prep(root, assemblies, FAKE_MASH_EDGES=str(edges))
    assert proc.returncode == 0, proc.stderr
    assert (root / CLUSTER_REL).read_text() == (
        "G01\tG01\nG02\tG02\nG03\tG03\nG04\tG04\n")
    assert (root / EDGES_REL).read_text() == ""
    prov = json.loads((root / PROV_REL).read_text())
    assert prov["n_edges"] == 0 and prov["n_components"] == 4


def test_unknown_edge_endpoint_fails_closed(repo):
    root, assemblies = repo
    edges = _write_edges(root, "ZZZ\tG01\t0.001\n")
    proc = run_prep(root, assemblies, FAKE_MASH_EDGES=str(edges))
    assert proc.returncode != 0
    assert "edge references unknown genome id: ZZZ" in proc.stderr
    assert not (root / "data/processed/genome_ani99").exists()
    assert not list((root / "tmproot").iterdir())


def test_provenance_and_inputs_list(repo):
    root, assemblies = repo
    edges = _write_edges(root, "G01\tG03\t0.005\n")
    proc = run_prep(root, assemblies, FAKE_MASH_EDGES=str(edges))
    assert proc.returncode == 0, proc.stderr
    prov = json.loads((root / PROV_REL).read_text())
    assert prov["tool"] == "mash" and prov["tool_version"] == "2.3-fake"
    assert prov["canonical_command"] == CANONICAL
    assert prov["kmer"] == 21 and prov["sketch_size"] == 1000
    assert prov["distance_max"] == 0.01 and prov["threads"] == 4
    assert prov["expected"] == 4 and prov["n_fna"] == 4
    assert prov["n_edges"] == 1 and prov["n_components"] == 3
    assert prov["inputs"]["labels"] == {
        "path": LABELS_REL, "sha256": _sha(root / LABELS_REL),
    }
    assert prov["inputs"]["fna_list"] == {
        "path": "genome99_inputs.list", "sha256": _sha(root / INPUTS_REL), "n": 4,
    }
    assert prov["outputs"]["edges"] == {
        "path": "genome99_edges.tsv", "sha256": _sha(root / EDGES_REL),
    }
    assert prov["outputs"]["cluster"] == {
        "path": "genome99_cluster.tsv", "sha256": _sha(root / CLUSTER_REL),
    }
    lines = (root / INPUTS_REL).read_text().splitlines()
    assert lines == [str(assemblies / f"{g}.fna") for g in sorted(GENOMES)]


def test_mash_failure_fails_closed_and_cleans_tmp(repo):
    root, assemblies = repo
    proc = run_prep(root, assemblies, FAKE_MASH_FAIL="1")
    assert proc.returncode != 0
    assert "mash triangle failed" in proc.stderr
    assert not (root / "data/processed/genome_ani99").exists()
    assert not list((root / "tmproot").iterdir())


# ------------------------------------------- overwrite guards + stage 2


def test_refuses_partial_outputs_and_reuses_complete_quadruple(repo):
    root, assemblies = repo
    out = root / "data/processed/genome_ani99"
    out.mkdir(parents=True)
    sentinel = out / "genome99_cluster.tsv"
    sentinel.write_text("sentinel\n")
    proc = run_prep(root, assemblies)
    assert proc.returncode != 0
    assert "incomplete genome_ani99 outputs" in proc.stderr
    assert sentinel.read_text() == "sentinel\n"
    assert not (root / "logs" / "fake_mash_args.txt").exists()  # mash never ran

    # complete quadruple -> stage 1 reused, never rewritten, mash never reruns
    (out / "genome99_inputs.list").write_text("sentinel-list\n")
    (out / "genome99_edges.tsv").write_text("sentinel-edges\n")
    (out / "genome99_cluster.provenance.json").write_text('{"sentinel": true}\n')
    proc = run_prep(root, assemblies, "--with-split")
    assert proc.returncode == 0, proc.stderr
    assert "reusing existing" in proc.stdout
    assert sentinel.read_text() == "sentinel\n"
    assert (out / "genome99_inputs.list").read_text() == "sentinel-list\n"
    assert (out / "genome99_edges.tsv").read_text() == "sentinel-edges\n"
    assert (out / "genome99_cluster.provenance.json").read_text() == '{"sentinel": true}\n'
    assert not (root / "logs" / "fake_mash_args.txt").exists()
    runs = (root / "logs" / "fake_split_runs.txt").read_text().splitlines()
    assert len(runs) == 1  # stage 2 still ran against the reused cluster


def test_with_split_runs_script15_with_min_seq_id_099(repo):
    root, assemblies = repo
    edges = _write_edges(root, "G01\tG03\t0.005\n")
    proc = run_prep(root, assemblies, "--with-split", FAKE_MASH_EDGES=str(edges))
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
        "--min-seq-id", "0.99",
    ]


def test_dry_run_never_executes_mash_or_split(repo):
    root, assemblies = repo
    proc = run_prep(root, assemblies, "--dry-run", "--with-split")
    assert proc.returncode == 0, proc.stderr
    assert "stage 2: would run" in proc.stdout
    assert not (root / "logs" / "fake_mash_args.txt").exists()
    assert not (root / "logs" / "fake_split_runs.txt").exists()
