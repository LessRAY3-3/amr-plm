"""scripts/04_download_assemblies.py target selection (no network).

target_genomes() is pure selection logic over the AST CSV: without a labels
path it must return exactly the original TARGET_SPECIES set (default
behavior unchanged); with a labels CSV it keeps only the listed genome_ids
-- the species filter still applies, so an out-of-scope species listed in
the labels is dropped too. Missing, empty, column-less, blank-id and
header-only labels files fail closed. Nothing here calls main() or touches
the network.

CI-light (AGENTS): stdlib + pytest only, no third-party imports.
"""

from __future__ import annotations

import csv
import importlib.util
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[1]
SCRIPTS = REPO / "scripts"


def _load(name: str, filename: str):
    spec = importlib.util.spec_from_file_location(name, SCRIPTS / filename)
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


m04 = _load("dl04", "04_download_assemblies.py")


@pytest.fixture
def ast_csv(tmp_path: Path, monkeypatch) -> Path:
    """Synthetic AST CSV: three in-scope genomes plus one out-of-scope species."""
    path = tmp_path / "bvbrc_ast_raw.csv"
    with open(path, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["genome_id", "species", "drug"])
        w.writerow(["G1", "Escherichia coli", "cefotaxime"])
        w.writerow(["G2", "Escherichia coli", "cefotaxime"])
        w.writerow(["G3", "Klebsiella pneumoniae", "meropenem"])
        w.writerow(["G4", "Salmonella enterica", "cefotaxime"])  # outside TARGET_SPECIES
        w.writerow(["G5", "Escherichia coli", "cefotaxime"])
    monkeypatch.setattr(m04, "AST_CSV", path)
    return path


def _write_labels(path: Path, ids) -> None:
    with open(path, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["genome_id", "sir"])
        for gid in ids:
            w.writerow([gid, "S"])


def test_default_selection_unchanged_without_labels(ast_csv: Path):
    """No --labels (None default) keeps the original target-species set."""
    expected = [
        ("G1", "Escherichia coli"),
        ("G2", "Escherichia coli"),
        ("G3", "Klebsiella pneumoniae"),
        ("G5", "Escherichia coli"),
    ]
    assert m04.target_genomes() == expected
    assert m04.target_genomes(None) == expected
    assert m04.target_genomes() == m04.target_genomes(None)


def test_labels_restricts_to_listed_genome_ids(ast_csv: Path, tmp_path: Path):
    labels = tmp_path / "labels.csv"
    _write_labels(labels, ["G2", "G5"])
    assert m04.target_genomes(labels) == [
        ("G2", "Escherichia coli"),
        ("G5", "Escherichia coli"),
    ]


def test_labels_invalid_species_still_filtered(ast_csv: Path, tmp_path: Path):
    """A labels genome outside TARGET_SPECIES is dropped even when listed."""
    labels = tmp_path / "labels.csv"
    _write_labels(labels, ["G1", "G4", "G5"])  # G4 = Salmonella, not a target species
    assert m04.target_genomes(labels) == [
        ("G1", "Escherichia coli"),
        ("G5", "Escherichia coli"),
    ]


def test_labels_missing_empty_or_defective_fail(ast_csv: Path, tmp_path: Path):
    with pytest.raises(ValueError, match="not found"):
        m04.target_genomes(tmp_path / "nope.csv")

    empty = tmp_path / "empty.csv"
    empty.write_text("")
    with pytest.raises(ValueError, match="empty"):
        m04.target_genomes(empty)

    no_col = tmp_path / "no_col.csv"
    no_col.write_text("id,sir\nG1,S\n")
    with pytest.raises(ValueError, match="genome_id column"):
        m04.target_genomes(no_col)

    blank = tmp_path / "blank.csv"
    blank.write_text("genome_id,sir\nG1,S\n,S\n")
    with pytest.raises(ValueError, match="blank genome_id"):
        m04.target_genomes(blank)

    header_only = tmp_path / "header_only.csv"
    header_only.write_text("genome_id,sir\n")
    with pytest.raises(ValueError, match="no genome_id rows"):
        m04.target_genomes(header_only)
