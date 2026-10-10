"""Stage-4 pipeline prep on a synthetic fixture (no real-data results).

Fixture: 20 fake genomes x 3 genes x 2 G1 drugs -- a small world with multi-bla
genomes, an SIR conflict group, MIC-only records, missing collection_year,
every family corner case (TEM/SHV/CTX-M/KPC/OXA + point-mutation/unparseable
-> OTHER), and a non-G1 drug that must be filtered out.

Covers: 14 (labels build + CLI), 15 (four frozen splits + reproducibility
abort), 16 (k-mer features, metrics, bootstrap, full train/eval CLI), plus
--help for all three scripts. Everything runs on tmp files only.
"""

from __future__ import annotations

import importlib.util
import math
import subprocess
import sys
from pathlib import Path

import pytest

np = pytest.importorskip("numpy")
pd = pytest.importorskip("pandas")

REPO = Path(__file__).resolve().parents[1]
SCRIPTS = REPO / "scripts"

VARIANT_COLUMNS = [
    "genome_id", "species", "contig", "start", "stop", "gene_symbol",
    "allele_name", "class", "identity", "coverage", "point_mutation", "method",
]
AST_COLUMNS = [
    "genome_id", "genome_name", "species", "taxon_id", "drug", "mic_value",
    "mic_sign", "mic_unit", "sir", "method", "testing_standard", "country",
    "geographic_location", "host_name", "collection_year", "collection_date",
    "contigs", "genome_status", "amr_date_inserted", "evidence",
]
AA = "ACDEFGHIKLMNPQRSTVWY"


def _load(name: str, filename: str):
    spec = importlib.util.spec_from_file_location(name, SCRIPTS / filename)
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


m14 = _load("stage4_14", "14_build_labels.py")
m15 = _load("stage4_15", "15_make_splits.py")
m16 = _load("stage4_16", "16_kmer_baseline.py")


# ---------------------------------------------------------------- fixture

def _year(i: int) -> str:
    if i == 20:
        return ""
    late = {3: "2024", 7: "2025", 15: "2026", 18: "2024", 19: "2025"}
    if i in late:
        return late[i]
    return str(2021 + i % 3)  # 2021..2023 -> time-split train


def _ast_row(genome, species, year, drug, sir="", mic="", sign="", unit=""):
    row = {c: "" for c in AST_COLUMNS}
    row.update({
        "genome_id": genome, "species": species, "drug": drug, "sir": sir,
        "mic_value": mic, "mic_sign": sign, "mic_unit": unit,
        "collection_year": year, "method": "MIC" if sir == "" else "AST",
        "testing_standard": "CLSI", "evidence": "Laboratory Method",
    })
    return row


def build_fixture(root: Path) -> dict[str, Path]:
    """Write variants/ast/fasta/cluster-tsv fixture; return their paths."""
    variants, ast, fasta, clusters = [], [], [], []
    for i in range(1, 21):
        genome = f"G{i:02d}"
        species = "Escherichia coli" if i <= 10 else "Klebsiella pneumoniae"
        year = _year(i)
        genes = [("blaTEM", "blaTEM-116", ""), ("blaCTX-M", "blaCTX-M-15", "")]
        rem = i % 5
        if rem == 1:
            genes.append(("blaKPC", "blaKPC-2", ""))
        elif rem == 2:
            genes.append(("blaSHV", "blaSHV-1", ""))
        elif rem == 3:
            genes.append(("blaOXA", "blaOXA-48", ""))
        elif rem == 4:
            genes.append(("gyrA", "", "S83L"))  # point-mutation row, allele fallback
        else:
            genes.append(("hypothetical_protein", "unknown_allele", ""))  # -> OTHER
        for gidx, (sym, allele, mut) in enumerate(genes):
            variants.append({
                "genome_id": genome, "species": species, "contig": "c1",
                "start": "1", "stop": "300", "gene_symbol": sym,
                "allele_name": allele, "class": "BETA-LACTAMASE",
                "identity": "100.0", "coverage": "100.0",
                "point_mutation": mut, "method": "BLAST",
            })
            gid = f"{genome}|{allele or mut}"
            rng = np.random.default_rng(1000 * i + gidx)
            seq = "".join(rng.choice(list(AA), size=40))
            fasta.append(f">{gid}\n{seq}")
            clusters.append(f"{gid}\t{sym}")

        # cefotaxime: conflict (G01), MIC-only (mult of 4), R (<=10),
        # double-S record (G11), plain S (rest)
        if i == 1:
            ast.append(_ast_row(genome, species, year, "cefotaxime", sir="Resistant"))
            ast.append(_ast_row(genome, species, year, "cefotaxime", sir="Susceptible"))
        elif i % 4 == 0:
            ast.append(_ast_row(genome, species, year, "cefotaxime",
                                mic="0.5", sign="<=", unit="mg/L"))
        elif i <= 10:
            ast.append(_ast_row(genome, species, year, "cefotaxime", sir="Resistant"))
        elif i == 11:
            ast.append(_ast_row(genome, species, year, "cefotaxime", sir="Susceptible"))
            ast.append(_ast_row(genome, species, year, "cefotaxime", sir="Susceptible"))
        else:
            ast.append(_ast_row(genome, species, year, "cefotaxime", sir="Susceptible"))

        # meropenem: R (<=7, G03 twice), MIC-only (mult of 4 >=8), S (rest)
        if i <= 7:
            ast.append(_ast_row(genome, species, year, "meropenem", sir="Resistant"))
            if i == 3:
                ast.append(_ast_row(genome, species, year, "meropenem", sir="Resistant"))
        elif i % 4 == 0:
            ast.append(_ast_row(genome, species, year, "meropenem",
                                mic="0.25", sign="<=", unit="mg/L"))
        else:
            ast.append(_ast_row(genome, species, year, "meropenem", sir="Susceptible"))

        if i == 1:  # non-G1 drug must be filtered by default
            ast.append(_ast_row(genome, species, year, "ciprofloxacin", sir="Resistant"))

    paths = {
        "variants": root / "variants.csv",
        "ast": root / "ast.csv",
        "fasta": root / "genes.fa",
        "clusters": root / "clusters.tsv",
        "labels": root / "labels_gene_drug.csv",
        "log": root / "14_build_labels.log",
        "splits": root / "splits",
    }
    pd.DataFrame(variants, columns=VARIANT_COLUMNS).to_csv(paths["variants"], index=False)
    pd.DataFrame(ast, columns=AST_COLUMNS).to_csv(paths["ast"], index=False)
    paths["fasta"].write_text("\n".join(fasta) + "\n", encoding="utf-8")
    paths["clusters"].write_text("\n".join(clusters) + "\n", encoding="utf-8")
    return paths


@pytest.fixture()
def fx(tmp_path: Path) -> dict[str, Path]:
    paths = build_fixture(tmp_path)
    rc = m14.main([
        "--variants", str(paths["variants"]), "--ast", str(paths["ast"]),
        "--out", str(paths["labels"]), "--log", str(paths["log"]),
    ])
    assert rc == 0
    return paths


# ---------------------------------------------------------------- 14

@pytest.mark.parametrize("allele,expected", [
    ("blaTEM-116", "TEM"), ("TEM-1", "TEM"),
    ("blaCTX-M-15", "CTX-M"), ("CTXM-27", "CTX-M"),
    ("blaSHV-12", "SHV"), ("blaKPC-2", "KPC"),
    ("OXA-48", "OXA"), ("blaOXA-213", "OXA"),
    ("unknown_allele", "OTHER"), ("S83L", "OTHER"), ("", "OTHER"), (None, "OTHER"),
])
def test_parse_family(allele, expected):
    assert m14.parse_family(allele) == expected


def test_mic_to_sir_breakpoints():
    sp = "Escherichia coli"
    assert m14.mic_to_sir(0.5, "<=", "mg/L", sp, "cefotaxime") == "S"
    assert m14.mic_to_sir(1.0, "=", "mg/L", sp, "cefotaxime") == "S"
    assert m14.mic_to_sir(2.0, "", "mg/L", sp, "cefotaxime") == "I"
    assert m14.mic_to_sir(4.0, ">=", "mg/L", sp, "cefotaxime") == "R"
    assert m14.mic_to_sir(100.0, ">=", "mg/L", sp, "ampicillin") == "R"
    assert m14.mic_to_sir(0.25, "", "ug/mL", sp, "meropenem") == "S"  # unit ok
    assert m14.mic_to_sir(1.0, "", "mg/L", sp, "ciprofloxacin") is None  # no bp
    assert m14.mic_to_sir(1.0, "", "g/L", sp, "cefotaxime") is None  # unit unknown
    custom = {"cefotaxime": (0.25, 1.0)}
    assert m14.mic_to_sir(0.5, "", "mg/L", sp, "cefotaxime", custom) == "I"


def test_aggregate_labels_rule():
    assert m14.aggregate_labels(["S", "R", None]) == ("R", True)   # any-R wins
    assert m14.aggregate_labels(["S", "I"]) == ("I", True)
    assert m14.aggregate_labels(["S", "S"]) == ("S", False)
    assert m14.aggregate_labels([None, None]) == (None, False)


def test_build_labels_fixture(fx):
    labels = pd.read_csv(fx["labels"], dtype=str, keep_default_na=False)
    assert list(labels.columns) == m14.LABEL_COLUMNS
    assert len(labels) == 120  # 60 pairs x 2 G1 drugs
    assert "ciprofloxacin" not in set(labels["drug"])  # G1 allowlist

    # conflict group: G01 x cefotaxime has R + S records -> R, flagged
    g1 = labels[(labels["genome_id"] == "G01") & (labels["drug"] == "cefotaxime")]
    assert len(g1) == 3 and g1["conflict_flag"].eq("True").all()
    assert g1["sir"].eq("R").all() and g1["n_records"].eq("2").all()

    # duplicate same-label records: n_records=2, no conflict
    g3 = labels[(labels["genome_id"] == "G03") & (labels["drug"] == "meropenem")]
    assert g3["n_records"].eq("2").all() and g3["conflict_flag"].eq("False").all()

    # MIC-only record -> breakpoint S
    g4 = labels[(labels["genome_id"] == "G04") & (labels["drug"] == "cefotaxime")]
    assert g4["sir"].eq("S").all()

    fam = labels[labels["drug"] == "cefotaxime"]["family"].value_counts().to_dict()
    assert fam == {"TEM": 20, "CTX-M": 20, "OTHER": 8, "KPC": 4, "SHV": 4, "OXA": 4}
    assert (labels["gene_seq_id"]
            == labels["genome_id"] + "|" + labels["allele_name"]).all()
    # allele fallback for the point-mutation row
    gyr = labels[labels["gene_symbol"] == "gyrA"]
    assert len(gyr) == 8 and gyr["allele_name"].eq("S83L").all()

    # no collection year -> empty string, kept in the table
    g20 = labels[labels["genome_id"] == "G20"]
    assert len(g20) == 6 and g20["collection_year"].eq("").all()

    # conflict count landed in the run log
    log = fx["log"].read_text(encoding="utf-8")
    assert "conflicts=1" in log and "mic_fallback=9" in log


# ---------------------------------------------------------------- 15

def test_splits_four_and_reproducible(fx, tmp_path):
    args = [
        "--labels", str(fx["labels"]), "--out-dir", str(fx["splits"]),
        "--fasta", str(fx["fasta"]), "--cluster-tsv", str(fx["clusters"]),
    ]
    assert m15.main(args) == 0

    expected_pairs = {"random": (48, 12, 0), "family": (24, 20, 16),
                      "time": (42, 15, 3)}
    first_arrays: dict[str, dict[str, np.ndarray]] = {}
    for name in ("random", "mmseqs2_40", "family", "time"):
        npz = fx["splits"] / f"{name}.npz"
        csv = fx["splits"] / f"{name}.csv"
        assert npz.is_file() and csv.is_file()
        d = np.load(npz)
        first_arrays[name] = {k: d[k].copy() for k in ("train_idx", "test_idx",
                                                       "excluded_idx")}
        # row-level: disjoint + full coverage of the 120 label rows
        parts = [set(d[k].tolist()) for k in ("train_idx", "test_idx", "excluded_idx")]
        assert sum(len(p) for p in parts) == len(set().union(*parts)) == 120

        idx = pd.read_csv(csv, dtype=str, keep_default_na=False)
        assert len(idx) == 60
        counts = idx["split"].value_counts().to_dict()
        if name in expected_pairs:
            tr, te, ex = expected_pairs[name]
            assert (counts.get("train", 0), counts.get("test", 0),
                    counts.get("excluded", 0)) == (tr, te, ex)
        else:  # cluster split: whole clusters, both sides non-empty
            assert counts.get("train", 0) > 0 and counts.get("test", 0) > 0

    # time split really excludes the no-year genome only
    time_idx = pd.read_csv(fx["splits"] / "time.csv", dtype=str, keep_default_na=False)
    excluded = time_idx[time_idx["split"] == "excluded"]["gene_seq_id"].tolist()
    assert excluded and all(g.startswith("G20|") for g in excluded)

    # rerun: frozen indices must be byte-identical arrays (else 15 aborts)
    assert m15.main(args) == 0
    for name, want in first_arrays.items():
        d = np.load(fx["splits"] / f"{name}.npz")
        for key, arr in want.items():
            assert np.array_equal(d[key], arr), f"{name}/{key} not reproducible"


def test_verify_split_aborts_on_mismatch(fx):
    out_dir = fx["splits"]
    assert m15.main([
        "--labels", str(fx["labels"]), "--out-dir", str(out_dir),
        "--fasta", str(fx["fasta"]), "--cluster-tsv", str(fx["clusters"]),
        "--splits", "random",
    ]) == 0
    saved = np.load(out_dir / "random.npz")
    expected_rows = {k: saved[k].copy() for k in ("train_idx", "test_idx",
                                                  "excluded_idx")}
    sha = str(saved["labels_sha256"])
    expected_csv = pd.read_csv(out_dir / "random.csv", dtype=str,
                               keep_default_na=False)
    m15.verify_split(out_dir, "random", expected_rows, expected_csv, sha)  # ok path

    tampered = dict(expected_rows)
    tampered["train_idx"] = tampered["train_idx"] + 1
    with pytest.raises(SystemExit, match="reproducibility check FAILED"):
        m15.verify_split(out_dir, "random", tampered, expected_csv, sha)

    with pytest.raises(SystemExit, match="sha256 changed"):
        m15.verify_split(out_dir, "random", expected_rows, expected_csv, "0" * 64)


def test_mmseqs_split_requires_input(fx, tmp_path):
    # no cluster tsv, no cache, no mmseqs binary/fasta -> must abort, not guess
    with pytest.raises(SystemExit, match="mmseqs2"):
        m15.main([
            "--labels", str(fx["labels"]), "--out-dir", str(tmp_path / "empty"),
            "--fasta", str(tmp_path / "missing.fa"), "--splits", "mmseqs2_40",
        ])


# ---------------------------------------------------------------- 16 core

def test_kmer_features():
    vocab = m16.kmer_vocab(3)
    assert len(vocab) == 20 ** 3 and "ACD" in vocab
    vec = m16.kmer_features("ACDEFGHIKL")  # 8 valid windows
    assert vec.shape == (8000,)
    assert vec.sum() == pytest.approx(1.0)
    assert np.array_equal(vec, m16.kmer_features("ACDEFGHIKL"))  # deterministic
    # windows containing a non-standard residue are skipped
    partial = m16.kmer_features("ACDXFGHI")  # 3 valid of 6
    assert partial.sum() == pytest.approx(1.0)
    assert m16.kmer_features("AXYZ") .sum() == 0.0  # nothing valid


def test_metrics_known_values():
    y = np.array([0, 0, 1, 1])
    assert m16.auroc(y, np.array([0.1, 0.2, 0.9, 0.8])) == pytest.approx(1.0)
    assert m16.auroc(y, np.array([0.9, 0.8, 0.2, 0.1])) == pytest.approx(0.0)
    assert m16.auroc(np.array([0, 1]), np.array([0.5, 0.5])) == pytest.approx(0.5)
    assert math.isnan(m16.auroc(np.array([1, 1]), np.array([0.2, 0.9])))

    # grouped average precision: 0.5*1.0 + 0.5*(2/3)
    assert m16.auprc(np.array([0, 1, 1]), np.array([0.4, 0.35, 0.8])) \
        == pytest.approx(0.5 + 0.5 * 2 / 3)

    # balanced confusion at 0.5 -> MCC 0
    assert m16.mcc(np.array([1, 1, 0, 0]), np.array([0.9, 0.1, 0.8, 0.2])) == 0.0
    assert m16.mcc(np.array([1, 0]), np.array([0.9, 0.1])) == 1.0

    assert m16.ece(np.array([0, 1]), np.array([0.0, 1.0])) == 0.0
    assert m16.ece(np.array([0, 0]), np.array([0.9, 0.9])) == pytest.approx(0.9)


def test_bootstrap_deterministic_and_paired():
    rng = np.random.default_rng(0)
    y = rng.integers(0, 2, size=60)
    score = rng.random(60)
    lo1, hi1 = m16.bootstrap_ci(y, score, "auroc", n_boot=200, seed=7)
    lo2, hi2 = m16.bootstrap_ci(y, score, "auroc", n_boot=200, seed=7)
    assert (lo1, hi1) == (lo2, hi2) and lo1 <= hi1
    assert 0.0 <= lo1 <= 1.0 and 0.0 <= hi1 <= 1.0

    # single-class test labels -> degenerate, NaN CI (never a crash)
    lo, hi = m16.bootstrap_ci(np.zeros(20), score[:20], "auroc", n_boot=50)
    assert math.isnan(lo) and math.isnan(hi)

    point, dlo, dhi = m16.paired_bootstrap_delta(
        y, score + 0.05, score, "auroc", n_boot=200, seed=7
    )
    point2, dlo2, dhi2 = m16.paired_bootstrap_delta(
        y, score + 0.05, score, "auroc", n_boot=200, seed=7
    )
    assert (point, dlo, dhi) == (point2, dlo2, dhi2)
    assert np.isfinite(point) and dlo <= dhi


def test_evaluate_cell_smoke():
    pytest.importorskip("sklearn")
    rng = np.random.default_rng(1)
    X_tr = rng.normal(size=(60, 8))
    y_tr = (X_tr[:, 0] > 0).astype(int)
    X_te = rng.normal(size=(30, 8))
    y_te = (X_te[:, 0] > 0).astype(int)
    rows = m16.evaluate_cell(X_tr, y_tr, X_te, y_te, ("logreg",), (42, 43, 44),
                             n_boot=50)
    assert len(rows) == 1
    row = rows[0]
    assert 0.0 <= row["auroc_mean"] <= 1.0
    assert row["auroc_ci_lo"] <= row["auroc_ci_hi"]
    assert row["n_train"] == 60 and row["n_test"] == 30


# ---------------------------------------------------------------- CLI

@pytest.mark.parametrize("script", [
    "14_build_labels.py", "15_make_splits.py", "16_kmer_baseline.py",
])
def test_cli_help(script):
    proc = subprocess.run([sys.executable, str(SCRIPTS / script), "--help"],
                          capture_output=True, text=True, timeout=120)
    assert proc.returncode == 0, proc.stderr
    assert "usage:" in proc.stdout


def test_pipeline_end_to_end(fx, tmp_path):
    """14 -> 15 -> 16 on the fixture: metrics csv must materialise."""
    assert m15.main([
        "--labels", str(fx["labels"]), "--out-dir", str(fx["splits"]),
        "--fasta", str(fx["fasta"]), "--cluster-tsv", str(fx["clusters"]),
    ]) == 0
    out = tmp_path / "metrics.csv"
    rc = m16.main([
        "--labels", str(fx["labels"]), "--splits-dir", str(fx["splits"]),
        "--fasta", str(fx["fasta"]), "--out", str(out),
        "--models", "logreg,rf", "--n-boot", "50",
    ])
    assert rc == 0 and out.is_file()

    table = pd.read_csv(out)
    assert len(table) == 16  # 4 splits x 2 drugs x 2 models (no skipped cell)
    assert set(table["split"]) == {"random", "mmseqs2_40", "family", "time"}
    assert set(table["drug"]) == {"cefotaxime", "meropenem"}
    assert set(table["model"]) == {"logreg", "rf"}
    for col in ("auroc_mean", "auroc_std", "auprc_mean", "mcc_mean", "ece_mean",
                "auroc_ci_lo", "auroc_ci_hi"):
        assert col in table.columns
    auroc = table["auroc_mean"].dropna()
    assert ((auroc >= 0) & (auroc <= 1)).all()
    # paired delta columns exist; logreg (the reference) carries NaN deltas
    ref = table[table["model"] == "logreg"]
    assert ref["delta_auroc_ref"].isna().all()
    assert "delta_auroc_ref" in table.columns
