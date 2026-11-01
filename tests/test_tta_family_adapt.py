"""Synthetic CLI tests for experiments/tta_family_adapt.py (subprocess only).

The producer runs through its CLI under tmp_path fixtures (labels / variants /
allele FASTA / inventory / frozen family split npz+contract), so this module has
no importlib load sites (stays clear of test_ci_hygiene's rule-4 whitelist) and
no REPO-rooted gitignored path expressions. Covered per the stage-E contract:
unlabeled test-side corpus assembly (sir never enters the corpus), frozen-split
fail-closed checks, the esmc-6b --allow-6b gate (runs before any torch import),
eval-phase pairing of the control/adapted arms on injected embedding caches, and
cache consistency fail-closed checks (ids / fasta sha / arm label).
"""
from __future__ import annotations

import hashlib
import json
import subprocess
import sys
from pathlib import Path

import pytest

np = pytest.importorskip("numpy")
pd = pytest.importorskip("pandas")

REPO = Path(__file__).resolve().parents[1]
SCRIPT = REPO / "experiments" / "tta_family_adapt.py"

# genome x drug rows; train = pure TEM/SHV, test = pure CTX-M, G7 co-carrier
LABEL_ROWS = [
    ("G1", "Escherichia coli", "cefotaxime", "TEM", "2015", "", "R"),
    ("G2", "Escherichia coli", "cefotaxime", "TEM", "2016", "", "R"),
    ("G3", "Escherichia coli", "cefotaxime", "SHV", "2015", "", "S"),
    ("G4", "Escherichia coli", "cefotaxime", "SHV", "2016", "", "S"),
    ("G5", "Escherichia coli", "cefotaxime", "CTX-M", "2019", "", "R"),
    ("G6", "Escherichia coli", "cefotaxime", "CTX-M", "2020", "", "S"),
    ("G7", "Escherichia coli", "cefotaxime", "TEM;CTX-M", "2019", "", "R"),
]
VARIANT_ROWS = [
    ("G1", "blaTEM-1", "AMR"),
    ("G2", "blaTEM-1", "AMR"),
    ("G3", "blaSHV-11", "AMR"),
    ("G4", "blaSHV-11", "AMR"),
    ("G5", "blaCTX-M-15", "AMR"),
    ("G6", "blaCTX-M-2", "AMR"),
    ("G7", "blaCTX-M-15", "AMR"),
]
# canonical-length synthetic proteins (any ACDEFGHIKLMNPQRSTVWY string works)
FASTA = {
    "TEM-1": "MSIQHFRVALIPFFAAFCLPVFASPETLVKVKDAEDQLGARVGYIELDLNSGK",
    "SHV-11": "MKLLVLASIFLASAAQAANSTAAIQKSDQQGAGLVKFSKDVKMTLVDKWNMHG",
    "CTX-M-15": "MMTQSIRRSMLTVMATLPLLFSSATLHAQANSVQQQLEALEKSSGGRLGVAL",
    "CTX-M-2": "MMHRHRVLLMRLAGLWWGAGVGASGLSAADAQAQVQQVQQLEAKSSGGRLGY",
}
INVENTORY_ROWS = [  # genome_id,call_kind,gene_symbol,feature_eligible
    ("G1", "bla_protein", "blaTEM-1", "True"),
    ("G2", "bla_protein", "blaTEM-1", "True"),
    ("G3", "bla_protein", "blaSHV-11", "True"),
    ("G4", "bla_protein", "blaSHV-11", "True"),
    ("G5", "bla_protein", "blaCTX-M-15", "True"),
    ("G6", "bla_protein", "blaCTX-M-2", "True"),
    ("G7", "bla_protein", "blaCTX-M-15", "True"),
]


def _sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _arrays_sha256(arrays: dict) -> str:
    # same canonical fingerprint as scripts/amr_contract.py arrays_sha256
    payload = {key: {"dtype": str(value.dtype), "value": value.tolist()}
               for key, value in sorted(arrays.items())}
    return hashlib.sha256(
        json.dumps(payload, sort_keys=True, separators=(",", ":")).encode()).hexdigest()


def _write_inputs(root: Path, *, labels_sha_override: str | None = None,
                  fasta: dict[str, str] | None = None) -> dict[str, Path]:
    root.mkdir(parents=True, exist_ok=True)
    labels = root / "labels.csv"
    labels.write_text(
        "genome_id,species,drug,families,collection_year,holdout_reason,sir\n"
        + "".join(",".join(r) + "\n" for r in LABEL_ROWS))
    variants = root / "amrfinder_variants.csv"
    variants.write_text(
        "genome_id,gene_symbol,element_subtype\n"
        + "".join(",".join(r) + "\n" for r in VARIANT_ROWS))
    fasta_path = root / "allele_seqs.fa"
    records = dict(FASTA if fasta is None else fasta)
    fasta_path.write_text(
        "".join(f">{k}\n{v}\n" for k, v in sorted(records.items())))
    inventory = root / "gene_inventory.csv"
    inventory.write_text(
        "genome_id,call_kind,gene_symbol,feature_eligible\n"
        + "".join(",".join(r) + "\n" for r in INVENTORY_ROWS))

    label_sha = labels_sha_override if labels_sha_override else _sha256(labels)
    splits = root / "splits"
    splits.mkdir(exist_ok=True)
    arrays = {
        "train_idx": np.array([0, 1, 2, 3], dtype=np.int64),
        "test_idx": np.array([4, 5], dtype=np.int64),
        "excluded_idx": np.array([6], dtype=np.int64),
        "group_ids": np.array([r[0] for r in LABEL_ROWS]),
        "labels_sha256": np.str_(label_sha),
    }
    np.savez(splits / "family.npz", **arrays)
    contract = {
        "schema_version": 2,
        "split": "family",
        "labels_sha256": label_sha,
        "arrays_sha256": _arrays_sha256(arrays),
        "family_policy": "pure TEM/SHV vs pure CTX-M; exclude co-carriers",
        "group_key": "genome_id",
        "purpose": "diagnostic",
    }
    (splits / "family.json").write_text(json.dumps(contract, sort_keys=True, indent=2))
    # era-matched fold: same family policy, train side capped to G1/G3 (era window)
    era_arrays = {
        "train_idx": np.array([0, 2], dtype=np.int64),
        "test_idx": np.array([4, 5], dtype=np.int64),
        "excluded_idx": np.array([1, 3, 6], dtype=np.int64),
        "group_ids": np.array([r[0] for r in LABEL_ROWS]),
        "labels_sha256": np.str_(label_sha),
    }
    np.savez(splits / "family_era_matched.npz", **era_arrays)
    era_contract = {
        "schema_version": 2,
        "split": "family_era_matched",
        "labels_sha256": label_sha,
        "arrays_sha256": _arrays_sha256(era_arrays),
        "family_policy": "pure TEM/SHV train vs pure CTX-M test; exclude co-carriers",
        "group_key": "genome_id",
        "purpose": "diagnostic",
    }
    (splits / "family_era_matched.json").write_text(
        json.dumps(era_contract, sort_keys=True, indent=2))
    return {"labels": labels, "variants": variants, "fasta": fasta_path,
            "inventory": inventory, "splits": splits}


def _base_argv(paths: dict[str, Path], out: Path) -> list[str]:
    return [
        "--labels", str(paths["labels"]), "--splits-dir", str(paths["splits"]),
        "--variants", str(paths["variants"]), "--fasta", str(paths["fasta"]),
        "--inventory", str(paths["inventory"]), "--out-root", str(out),
    ]


def _run(argv: list[str]) -> subprocess.CompletedProcess:
    return subprocess.run(
        [sys.executable, str(SCRIPT), *argv],
        capture_output=True, text=True, cwd=str(REPO))


# ------------------------------------------------------------- data phase


def test_data_phase_builds_unlabeled_test_corpus(tmp_path):
    paths = _write_inputs(tmp_path)
    out = tmp_path / "out"
    res = _run([*_base_argv(paths, out), "--phase", "data", "--run-name", "r1"])
    assert res.returncode == 0, res.stderr
    corpus_fa = (out / "r1" / "corpus.fa").read_text()
    # test side only: CTX-M alleles in, TEM/SHV train alleles out
    assert ">CTX-M-15" in corpus_fa and ">CTX-M-2" in corpus_fa
    assert "TEM-1" not in corpus_fa and "SHV-11" not in corpus_fa
    stats = json.loads((out / "r1" / "corpus.json").read_text())
    assert stats["n_test_genomes"] == 2
    assert stats["n_corpus_sequences"] == 2
    assert stats["n_unique_test_allele_ids"] == 2
    assert stats["sir_column_read"] is False
    assert stats["adaptation_input"].startswith("unlabeled test-side")
    # zero cross-side allele sharing in this fixture
    assert stats["n_allele_ids_shared_across_sides"] == 0
    # the corpus json must not smuggle any label payload
    assert not any(k for k in stats if k in ("sir", "labels", "y"))


def test_data_phase_labels_sha_mismatch_fails_closed(tmp_path):
    paths = _write_inputs(tmp_path, labels_sha_override="0" * 64)
    out = tmp_path / "out"
    res = _run([*_base_argv(paths, out), "--phase", "data", "--run-name", "r1"])
    assert res.returncode != 0
    assert "labels SHA256" in res.stderr
    assert not (out / "r1" / "corpus.fa").exists()


def test_data_phase_missing_test_allele_fails_closed(tmp_path):
    fasta = {k: v for k, v in FASTA.items() if k != "CTX-M-2"}
    paths = _write_inputs(tmp_path, fasta=fasta)
    out = tmp_path / "out"
    res = _run([*_base_argv(paths, out), "--phase", "data", "--run-name", "r1"])
    assert res.returncode != 0
    assert "missing from FASTA" in res.stderr
    assert not (out / "r1" / "corpus.fa").exists()


# ------------------------------------------------------- E3 train-side corpus


def test_data_phase_train_side_corpus_is_inductive(tmp_path):
    paths = _write_inputs(tmp_path)
    out = tmp_path / "out"
    res = _run([*_base_argv(paths, out), "--phase", "data", "--run-name", "r1",
                "--corpus-side", "train"])
    assert res.returncode == 0, res.stderr
    corpus_fa = (out / "r1" / "corpus.fa").read_text()
    # train side only: TEM/SHV alleles in, CTX-M test alleles out
    assert ">TEM-1" in corpus_fa and ">SHV-11" in corpus_fa
    assert "CTX-M-15" not in corpus_fa and "CTX-M-2" not in corpus_fa
    stats = json.loads((out / "r1" / "corpus.json").read_text())
    assert stats["corpus_side"] == "train"
    assert stats["n_train_genomes"] == 4
    assert stats["n_corpus_sequences"] == 2
    assert stats["n_unique_train_allele_ids"] == 2
    assert stats["sir_column_read"] is False
    assert stats["adaptation_input"].startswith("unlabeled train-side")
    # inductive guarantee: zero test-sequence / test-allele contact
    assert stats["n_sequences_shared_with_opposite_side"] == 0
    assert stats["n_allele_ids_shared_across_sides"] == 0
    assert stats["n_opposite_unique_sequences"] == 2
    assert not any(k for k in stats if k in ("sir", "labels", "y"))


def test_data_phase_train_side_shared_test_sequence_fails_closed(tmp_path):
    # same protein string under a train allele id AND a test allele id:
    # the inductive zero-test-contact assertion must abort before writing
    fasta = dict(FASTA)
    fasta["TEM-1"] = FASTA["CTX-M-15"]
    paths = _write_inputs(tmp_path, fasta=fasta)
    out = tmp_path / "out"
    res = _run([*_base_argv(paths, out), "--phase", "data", "--run-name", "r1",
                "--corpus-side", "train"])
    assert res.returncode != 0
    assert "inductive corpus breach" in res.stderr
    assert not (out / "r1" / "corpus.fa").exists()


def test_data_phase_era_matched_split_train_corpus(tmp_path):
    paths = _write_inputs(tmp_path)
    out = tmp_path / "out"
    res = _run([*_base_argv(paths, out), "--phase", "data", "--run-name", "r1",
                "--split", "family_era_matched", "--corpus-side", "train"])
    assert res.returncode == 0, res.stderr
    stats = json.loads((out / "r1" / "corpus.json").read_text())
    assert stats["split_npz_sha256"] == _sha256(
        paths["splits"] / "family_era_matched.npz")
    # era-matched train side is capped to G1/G3 (TEM-1 + SHV-11)
    assert stats["n_train_genomes"] == 2
    assert stats["n_corpus_sequences"] == 2
    assert stats["n_sequences_shared_with_opposite_side"] == 0


# ------------------------------------------------------------- CLI gates


def test_sixb_requires_allow_flag(tmp_path):
    paths = _write_inputs(tmp_path)
    out = tmp_path / "out"
    res = _run([*_base_argv(paths, out), "--phase", "data",
                "--model", "esmc-6b", "--run-name", "r1"])
    assert res.returncode != 0
    assert "--allow-6b" in res.stderr


def test_embed_phase_requires_adapt(tmp_path):
    paths = _write_inputs(tmp_path)
    out = tmp_path / "out"
    res = _run([*_base_argv(paths, out), "--phase", "embed", "--run-name", "r1"])
    assert res.returncode != 0
    assert "requires adapt" in res.stderr


def test_invalid_phase_list_fails_closed(tmp_path):
    paths = _write_inputs(tmp_path)
    out = tmp_path / "out"
    res = _run([*_base_argv(paths, out), "--phase", "data,bogus", "--run-name", "r1"])
    assert res.returncode != 0


# ------------------------------------------------------------- eval phase


def _write_cache(path: Path, ids: list[str], embedding: np.ndarray,
                 fasta_sha: str, arm: str) -> None:
    with open(path, "wb") as fh:
        np.savez(fh, ids=np.asarray(ids, dtype=np.str_),
                 embedding=embedding.astype(np.float32),
                 fasta_sha256=np.str_(fasta_sha), model=np.str_("esmc-300m"),
                 arm=np.str_(arm))


def _synthetic_caches(paths: dict[str, Path], root: Path) -> tuple[Path, Path]:
    """Train axis e1 separates R(TEM) from S(SHV); control inverts the test
    family along that axis (AUROC 0 on the test pair), adapted restores it."""
    ids = sorted(FASTA)
    fasta_sha = _sha256(paths["fasta"])
    rng = np.random.default_rng(0)
    control = rng.normal(size=(len(ids), 8)).astype(np.float32)
    adapted = rng.normal(size=(len(ids), 8)).astype(np.float32)
    train_signal = {"TEM-1": +4.0, "SHV-11": -4.0}
    test_signal_adapted = {"CTX-M-15": +4.0, "CTX-M-2": -4.0}  # R then S
    for i, allele in enumerate(ids):
        if allele in train_signal:
            adapted[i, 1] += train_signal[allele]
            control[i, 1] += train_signal[allele]
        elif allele in test_signal_adapted:
            adapted[i, 1] += test_signal_adapted[allele]
            control[i, 1] -= test_signal_adapted[allele]  # inverted control
    control_path = root / "allele_embeddings_control.npz"
    adapted_path = root / "allele_embeddings_adapted.npz"
    _write_cache(control_path, ids, control, fasta_sha, "control")
    _write_cache(adapted_path, ids, adapted, fasta_sha, "adapted")
    return control_path, adapted_path


def test_eval_phase_pairs_control_and_adapted_arms(tmp_path):
    paths = _write_inputs(tmp_path)
    control_npz, adapted_npz = _synthetic_caches(paths, tmp_path)
    out = tmp_path / "out"
    res = _run([
        *_base_argv(paths, out), "--phase", "eval", "--run-name", "r1",
        "--cells", "Escherichia coli|cefotaxime",
        "--models", "logreg", "--seeds", "42", "--n-boot", "200",
        "--control-allele-npz", str(control_npz),
        "--adapted-allele-npz", str(adapted_npz),
    ])
    assert res.returncode == 0, res.stderr
    summary = pd.read_csv(out / "r1" / "summary.csv")
    assert set(summary.variant) == {"presence", "embedding_control",
                                    "embedding_adapted"}
    assert set(summary.model) == {"logreg"}
    assert set(summary.split) == {"family"}
    delta = pd.read_csv(out / "r1" / "paired_delta.csv")
    assert len(delta) == 1
    row = delta.iloc[0]
    assert row["status"] == "OK"
    # adapted embeddings are constructed to separate the CTX-M test family;
    # control is pure noise, so the rescue delta must be clearly positive
    assert row["delta_auroc_adapted_vs_control"] > 0.3
    assert row["auroc_adapted"] > 0.9
    assert row["n_boot_valid"] > 0
    prov = json.loads((out / "r1" / "provenance.json").read_text())
    assert prov["anti_leakage"]["adaptation_uses_labels"] is False
    assert prov["anti_leakage"]["sir_read_scope"].startswith("eval phase only")
    assert prov["corpus_side"] == "test"
    assert prov["split"] == "family"


def test_eval_phase_era_matched_split(tmp_path):
    paths = _write_inputs(tmp_path)
    control_npz, adapted_npz = _synthetic_caches(paths, tmp_path)
    out = tmp_path / "out"
    res = _run([
        *_base_argv(paths, out), "--phase", "eval", "--run-name", "r1",
        "--split", "family_era_matched",
        "--cells", "Escherichia coli|cefotaxime",
        "--models", "logreg", "--seeds", "42", "--n-boot", "200",
        "--control-allele-npz", str(control_npz),
        "--adapted-allele-npz", str(adapted_npz),
    ])
    assert res.returncode == 0, res.stderr
    summary = pd.read_csv(out / "r1" / "summary.csv")
    assert set(summary.split) == {"family_era_matched"}
    delta = pd.read_csv(out / "r1" / "paired_delta.csv")
    assert len(delta) == 1
    assert delta.iloc[0]["status"] == "OK"
    prov = json.loads((out / "r1" / "provenance.json").read_text())
    assert prov["split"] == "family_era_matched"


def test_eval_cache_arm_label_mismatch_fails_closed(tmp_path):
    paths = _write_inputs(tmp_path)
    control_npz, adapted_npz = _synthetic_caches(paths, tmp_path)
    # relabel the adapted cache as "control"
    _write_cache(adapted_npz, sorted(FASTA),
                 np.load(adapted_npz)["embedding"], _sha256(paths["fasta"]),
                 "control")
    out = tmp_path / "out"
    res = _run([
        *_base_argv(paths, out), "--phase", "eval", "--run-name", "r1",
        "--cells", "Escherichia coli|cefotaxime", "--models", "logreg",
        "--seeds", "42", "--n-boot", "50",
        "--control-allele-npz", str(control_npz),
        "--adapted-allele-npz", str(adapted_npz),
    ])
    assert res.returncode != 0
    assert "arm label" in res.stderr


def test_eval_cache_ids_mismatch_fails_closed(tmp_path):
    paths = _write_inputs(tmp_path)
    control_npz, adapted_npz = _synthetic_caches(paths, tmp_path)
    ids = sorted(FASTA)[:-1]  # drop one id
    _write_cache(control_npz, ids,
                 np.load(control_npz)["embedding"][:len(ids)],
                 _sha256(paths["fasta"]), "control")
    out = tmp_path / "out"
    res = _run([
        *_base_argv(paths, out), "--phase", "eval", "--run-name", "r1",
        "--cells", "Escherichia coli|cefotaxime", "--models", "logreg",
        "--seeds", "42", "--n-boot", "50",
        "--control-allele-npz", str(control_npz),
        "--adapted-allele-npz", str(adapted_npz),
    ])
    assert res.returncode != 0
    assert "id list" in res.stderr
