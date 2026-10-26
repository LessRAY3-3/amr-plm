"""Tests for scripts/20_embed_baseline.py: feature stacking, 16-schema rows,
and a full CLI run against freshly frozen fixture splits (sklearn required,
xgboost/torch never used here)."""

from __future__ import annotations

import importlib.util
import json
from pathlib import Path

import pytest

np = pytest.importorskip("numpy")
pd = pytest.importorskip("pandas")

from amr_contract import sha256_file  # noqa: E402

REPO = Path(__file__).resolve().parents[1]
SCRIPTS = REPO / "scripts"

# Independent copy of the presence-run header (results/kmer_baseline/metrics.csv);
# both sides are asserted equal so schema drift cannot pass unnoticed.
# Historical columns keep their original order; the seed/bootstrap accounting
# metadata is appended at the end (same rule as 16/20 COLUMN_ORDER).
META_HEADER = [
    "n_seeds", "seed_status",
    "auroc_n_seeds", "auprc_n_seeds", "mcc_n_seeds", "ece_n_seeds",
    "auroc_ci_n_boot_valid", "delta_ci_n_boot_valid",
]
LEGACY_PRESENCE_HEADER = [
    "model", "n_train", "n_test", "threshold", "seeds", "n_boot",
    "auroc_mean", "auroc_std", "auprc_mean", "auprc_std",
    "mcc_mean", "mcc_std", "ece_mean", "ece_std",
    "auroc_ci_lo", "auroc_ci_hi", "delta_auroc_ref", "delta_ci_lo", "delta_ci_hi",
    "split", "species", "drug", "feature_mode",
    "n_train_R", "n_test_R", "n_test_S", "bootstrap_unit", "n_test_groups",
    "labels_sha256", "status",
]
PRESENCE_HEADER = LEGACY_PRESENCE_HEADER + META_HEADER


def _load(name: str, filename: str):
    spec = importlib.util.spec_from_file_location(name, SCRIPTS / filename)
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


m20 = _load("embed_20", "20_embed_baseline.py")
m15 = _load("embed_15", "15_make_splits.py")


# ------------------------------------------------------- feature stacking


def test_feature_matrix_lookup_and_zero_fill():
    lookup = {
        "G1": np.array([1.0, 2.0], dtype=np.float32),
        "G2": np.array([3.0, 4.0], dtype=np.float32),
    }
    matrix, missing = m20.feature_matrix(lookup, ["G2", "G1", "G_MISSING"])
    assert missing == 1
    np.testing.assert_array_equal(
        matrix, np.array([[3, 4], [1, 2], [0, 0]], dtype=np.float32)
    )
    assert matrix.dtype == np.float32


def test_feature_matrix_rejects_empty_cache():
    with pytest.raises(ValueError, match="empty feature cache"):
        m20.feature_matrix({}, ["G1"])


def test_load_feature_lookup_roundtrip(tmp_path):
    path = tmp_path / "features.npz"
    with open(path, "wb") as fh:
        np.savez(
            fh,
            genome_ids=np.asarray(["G1", "G2"], dtype=np.str_),
            features=np.array([[1.0, 0.0], [0.0, 1.0]], dtype=np.float32),
            has_bla=np.array([1, 0]),
            n_alleles=np.array([1, 0]),
            n_alleles_used=np.array([1, 0]),
            sha256=np.str_("allele-npz-sha"),
            variants_sha256=np.str_("variants-sha"),
            labels_sha256=np.str_("labels-sha"),
        )
    lookup, prov = m20.load_feature_lookup(path)
    assert set(lookup) == {"G1", "G2"}
    assert prov["sha256"] == "allele-npz-sha"
    assert prov["variants_sha256"] == "variants-sha"
    assert prov["dim"] == 2


def test_load_feature_lookup_rejects_shape_and_duplicates(tmp_path):
    bad = tmp_path / "bad.npz"
    with open(bad, "wb") as fh:
        np.savez(fh, genome_ids=np.asarray(["G1", "G1"], dtype=np.str_),
                 features=np.ones((2, 3), np.float32),
                 sha256=np.str_("s"), variants_sha256=np.str_("s"),
                 labels_sha256=np.str_("s"))
    with pytest.raises(ValueError, match="duplicate"):
        m20.load_feature_lookup(bad)


# --------------------------------------------------------------- 16 schema


def test_column_order_matches_presence_schema():
    assert list(m20.COLUMN_ORDER) == PRESENCE_HEADER
    assert list(m20.COLUMN_ORDER[-len(META_HEADER):]) == META_HEADER  # metadata tail
    assert list(m20.COLUMN_ORDER[:len(LEGACY_PRESENCE_HEADER)]) == LEGACY_PRESENCE_HEADER


def test_column_order_shared_with_16_kernel():
    """20 must track 16's schema owner tuple exactly (column-for-column concat)."""
    assert list(m20.COLUMN_ORDER) == list(m20.baseline16().COLUMN_ORDER)


def test_order_columns_accepts_16_row_shapes_and_rejects_drift():
    row = {key: 0 for key in PRESENCE_HEADER if key not in
           ("feature_mode", "species", "drug", "split", "status", "bootstrap_unit",
            "labels_sha256", "seeds", "seed_status")}
    row.update({"feature_mode": "allele_embedding", "species": "Escherichia coli",
                "drug": "ampicillin", "split": "random", "status": "OK",
                "bootstrap_unit": "genome_id", "labels_sha256": "x",
                "seed_status": "OK"})
    unavailable = {"split": "time", "species": "Escherichia coli", "drug": "ampicillin",
                   "feature_mode": "allele_embedding", "n_train": 0, "n_test": 0,
                   "n_train_R": 0, "n_test_R": 0, "n_test_S": 0,
                   "bootstrap_unit": "genome_id", "n_test_groups": 0,
                   "labels_sha256": "x", "model": "logreg",
                   "status": "UNAVAILABLE_CLASS_COUNTS"}
    frame = m20.order_columns(pd.DataFrame([row, unavailable]))
    assert list(frame.columns) == PRESENCE_HEADER
    # seed/bootstrap accounting metadata is preserved, never dropped
    for col in META_HEADER:
        assert col in frame.columns
    assert frame.loc[0, "seed_status"] == "OK"

    with pytest.raises(ValueError, match="outside the 16 schema"):
        m20.order_columns(pd.DataFrame([{"extra_column": 1}]))


def test_presence_metrics_header_if_present():
    path = REPO / "results/kmer_baseline/metrics.csv"
    if not path.is_file():
        pytest.skip("presence baseline metrics not present (CI)")
    header = path.read_text().splitlines()[0].split(",")
    if header == LEGACY_PRESENCE_HEADER:
        pytest.skip("presence artifact predates the seed/bootstrap metadata "
                    "columns; regenerate via scripts/16_kmer_baseline.py")
    assert header == list(m20.COLUMN_ORDER)


# ------------------------------------------------------- fixture world


N_GENOMES = 40
DRUGS = ["ampicillin", "cefotaxime"]
SPECIES = "Escherichia coli"


def _write_labels(path: Path) -> None:
    rows = []
    for i in range(N_GENOMES):
        genome = f"G{i:03d}"
        families = "TEM" if i < N_GENOMES // 2 else "CTX-M"
        year = "2015" if i < N_GENOMES // 2 else "2020"
        for d, drug in enumerate(DRUGS):
            rows.append({
                "genome_id": genome, "species": SPECIES, "families": families,
                "collection_year": year, "holdout_reason": "", "drug": drug,
                "sir": "R" if (i + d) % 2 == 0 else "S",
            })
    pd.DataFrame(rows).to_csv(path, index=False)


def _write_features(path: Path, skip: set[str] | None = None) -> None:
    skip = skip or set()
    gids, vecs = [], []
    for i in range(N_GENOMES):
        genome = f"G{i:03d}"
        if genome in skip:
            continue
        parity = float(i % 2)
        gids.append(genome)
        vecs.append([parity, 1.0 - parity, float(i), 1.0, 0.0, 0.0, 0.0, 0.0])
    gids.append("G_EXTRA")            # features for a genome outside the labels
    vecs.append([0.5] * 8)
    with open(path, "wb") as fh:
        np.savez(
            fh,
            genome_ids=np.asarray(gids, dtype=np.str_),
            features=np.asarray(vecs, dtype=np.float32),
            has_bla=np.ones(len(gids), dtype=np.int64),
            n_alleles=np.ones(len(gids), dtype=np.int64),
            n_alleles_used=np.ones(len(gids), dtype=np.int64),
            sha256=np.str_("allele-cache-sha"),
            variants_sha256=np.str_("variants-sha"),
            labels_sha256=np.str_("labels-sha"),
        )


@pytest.fixture()
def world(tmp_path: Path):
    labels = tmp_path / "labels_genome_drug.csv"
    splits_dir = tmp_path / "splits"
    features = tmp_path / "genome_features.npz"
    out = tmp_path / "embed_baseline" / "metrics.csv"
    _write_labels(labels)
    # freeze random/family/time against this exact labels file
    rc = m15.main(["--labels", str(labels), "--out-dir", str(splits_dir),
                   "--splits", "random,family,time"])
    assert rc == 0
    _write_features(features, skip={"G007"})
    return {"labels": labels, "splits": splits_dir, "features": features, "out": out}


def _run(world, argv: list[str] | None = None) -> int:
    pytest.importorskip("sklearn")
    base = ["--labels", str(world["labels"]), "--splits-dir", str(world["splits"]),
            "--features", str(world["features"]), "--out", str(world["out"]),
            "--splits", "random,family,time", "--models", "logreg",
            "--seeds", "42,43", "--n-boot", "25"]
    return m20.main(base + (argv or []))


def test_cli_end_to_end_on_frozen_fixture_splits(world):
    assert _run(world) == 0
    frame = pd.read_csv(world["out"])
    assert list(frame.columns) == PRESENCE_HEADER
    assert set(frame["feature_mode"]) == {"allele_embedding"}
    assert set(frame["split"]) == {"random", "family", "time"}
    assert set(frame["status"]) <= {"OK", "SINGLE_CLASS_TEST", "UNAVAILABLE_CLASS_COUNTS"}
    assert set(frame["model"]) == {"logreg"}
    ok = frame[frame["status"] == "OK"]
    assert len(ok) == 6                      # 3 splits x 1 species x 2 drugs
    assert ok["labels_sha256"].nunique() == 1
    assert ok["labels_sha256"].iloc[0] == sha256_file(world["labels"])
    assert frame["n_test"].sum() > 0
    # seed/bootstrap accounting metadata survives the 16 -> 20 schema (not dropped)
    assert ok["n_seeds"].eq(2).all()         # --seeds 42,43
    assert set(ok["seed_status"]) <= {"OK", "PARTIAL_FINITE_SEEDS", "NO_FINITE_SEEDS"}
    assert ok["auroc_n_seeds"].le(ok["n_seeds"]).all()
    assert ok["auroc_ci_n_boot_valid"].between(1, 25).all()  # effective reps <= --n-boot

    provenance = json.loads(world["out"].with_suffix(".json").read_text())
    assert provenance["feature_mode"] == "allele_embedding"
    assert provenance["G2"] == "NOT_EVALUATED"
    assert provenance["features_sha256"] == sha256_file(world["features"])
    assert provenance["zero_filled_genomes_max_per_cell"] >= 1  # G007 skipped


def test_cli_aborts_on_stale_labels_fingerprint(world):
    pytest.importorskip("sklearn")
    assert _run(world) == 0
    labels = pd.read_csv(world["labels"], dtype=str, keep_default_na=False)
    flip = labels.index[labels.sir.eq("R")][0]
    labels.loc[flip, "sir"] = "S"
    labels.to_csv(world["labels"], index=False)
    with pytest.raises(ValueError, match="SHA256"):
        _run(world)


def test_cli_rejects_bad_args(world):
    with pytest.raises(ValueError, match="unknown model"):
        _run(world, ["--models", "mlp"])
    with pytest.raises(ValueError, match="invalid bootstrap"):
        _run(world, ["--n-boot", "0"])
