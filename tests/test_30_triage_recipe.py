"""Pure-logic tests for scripts/30_triage_recipe.py (no torch; .venv-ci runnable)."""

from __future__ import annotations

import importlib.util
import math
from pathlib import Path

import pytest

np = pytest.importorskip("numpy")
pd = pytest.importorskip("pandas")

REPO = Path(__file__).resolve().parents[1]
SCRIPTS = REPO / "scripts"


def _load(name: str, filename: str):
    spec = importlib.util.spec_from_file_location(name, SCRIPTS / filename)
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


m29 = _load("triage_29", "30_triage_recipe.py")


# ------------------------------------------------------------- fixtures


def _calls_df(rows):
    return pd.DataFrame(rows, columns=["genome_id", "gene_symbol", "allele_name"])


def _inventory_df(symbols):
    return pd.DataFrame({
        "gene_symbol": list(symbols),
        "call_kind": ["bla_protein"] * len(symbols),
        "feature_eligible": ["True"] * len(symbols),
    })


def _dllr_df(rows):
    """rows: (allele, gene_family, dllr, n_indel[, ref_identity])."""
    frame = pd.DataFrame(rows)
    if frame.shape[1] == 4:
        frame["ref_identity"] = 1.0
    frame.columns = ["allele", "gene_family", "dllr", "n_indel", "ref_identity"]
    return frame


def _write_npz(path, ids, matrix):
    np.savez(path, ids=np.array(ids, dtype="<U16"),
             embedding=np.array(matrix, dtype=np.float32))
    return path


def _emb_store():
    # TEM family: two members around a medoid; KPC: single member.
    ids = ["TEM-1", "TEM-2", "KPC-2"]
    mat = np.array([
        [1.0, 0.0, 0.0],   # medoid of TEM
        [0.9, 0.1, 0.0],
        [0.0, 1.0, 0.0],
    ], dtype=float)
    return m29.EmbStore(ids, mat)


def _base_kwargs(tmp_path):
    vocab = {"blaTEM-1", "blaTEM-2", "blaKPC-2"}
    dllr = _dllr_df([
        ("TEM-1", "TEM", 0.0, 0),
        ("TEM-2", "TEM", -2.0, 0),
        ("KPC-2", "KPC", -1.0, 0),
    ])
    return {"vocab": vocab, "dllr_df": dllr, "emb": _emb_store()}


# ------------------------------------------------------------- parsing


def test_parse_calls_minimal_schema_synthesizes_subtype():
    calls = _calls_df([
        ("g1", "blaTEM-1", "broad-spectrum"),
        ("g1", "gyrA_S83L", "point"),
        ("g2", "blaTEMp_C32T", "promoter"),
    ])
    rows, genome_ids = m29.parse_calls(calls)
    # non-bla and promoter symbols dropped; allele_id added
    assert genome_ids == ["g1", "g2"]
    assert rows["allele_id"].tolist() == ["TEM-1"]
    assert "element_subtype" in rows.columns


def test_parse_calls_with_element_subtype_respects_amr_filter():
    calls = pd.DataFrame({
        "genome_id": ["g1", "g1"],
        "gene_symbol": ["blaTEM-1", "blaSHV-11"],
        "allele_name": ["a", "b"],
        "element_subtype": ["AMR", "POINT"],
    })
    rows, _ = m29.parse_calls(calls)
    assert rows["allele_id"].tolist() == ["TEM-1"]


def test_parse_calls_missing_required_column_raises():
    with pytest.raises(ValueError, match="missing columns"):
        m29.parse_calls(pd.DataFrame({"genome_id": ["g1"]}))


def test_family_of_rule_matches_fusion_01():
    assert m29.family_of("CTX-M-15") == "CTX-M"
    assert m29.family_of("OKP-A-11") == "OKP-A"
    assert m29.family_of("NDM-16b") == "NDM"
    assert m29.family_of("CMY") == "CMY"


# ------------------------------------------------- vocab / OOV flagging


def test_presence_vocab_filters_ineligible():
    inv = _inventory_df(["blaTEM-1", "blaKPC-2"])
    inv.loc[len(inv)] = ["blaOXA-1", "bla_protein", "False"]
    inv.loc[len(inv)] = ["blaTEM-1", "chromosomal_point", "True"]
    assert m29.presence_vocab(inv) == {"blaTEM-1", "blaKPC-2"}


def test_oov_flag_and_presence_score():
    kw = _base_kwargs(None)
    calls = _calls_df([("g_in", "blaTEM-1", "x"), ("g_oov", "blaFOO-7", "y")])
    frame = m29.triage_genomes(calls, model="presence", **kw)
    g_in = frame[frame.genome_id == "g_in"].iloc[0]
    g_oov = frame[frame.genome_id == "g_oov"].iloc[0]
    assert g_in.n_oov == 0 and g_in.presence_score == 0.0
    assert g_in.triage_grade == "GREEN" and "oov" not in g_in["flags"]
    assert g_oov.n_oov == 1 and g_oov.presence_score == 1.0
    assert g_oov.triage_grade == "RED" and "oov" in g_oov["flags"].split(";")


def test_no_alleles_genome_is_na_flagged():
    kw = _base_kwargs(None)
    calls = _calls_df([("g_empty", "gyrA_S83L", "point-only")])
    frame = m29.triage_genomes(calls, model="best", **kw)
    row = frame.iloc[0]
    assert row.n_alleles == 0 and row.triage_grade == "N/A"
    assert "no_alleles" in row["flags"].split(";")


# ------------------------------------------------------ dllr / emb lookup


def test_dllr_lookup_score_and_family_pctile():
    kw = _base_kwargs(None)
    # TEM-2 alert = 2.0 vs TEM LOO baseline {0} (query excluded) -> pctile 1.0
    # -> RED (the old self-included baseline {0, 2} gave a lenient 0.5).
    calls = _calls_df([("g1", "blaTEM-2", "x")])
    frame = m29.triage_genomes(calls, model="dllr", **kw)
    row = frame.iloc[0]
    assert row.dllr_score == pytest.approx(2.0)
    assert row.triage_grade == "RED"
    assert "dllr_oov" not in row["flags"].split(";")


def test_dllr_oov_abstains_with_flag():
    kw = _base_kwargs(None)
    calls = _calls_df([("g1", "blaFOO-7", "novel")])
    frame = m29.triage_genomes(calls, model="dllr", **kw)
    row = frame.iloc[0]
    assert row.dllr_score == 0.0  # zero-fill, fusion_02 convention
    assert row.triage_grade == "N/A"
    assert "dllr_oov" in row["flags"].split(";")


def test_indel_flag_propagates():
    kw = _base_kwargs(None)
    kw["dllr_df"] = _dllr_df([("TEM-1", "TEM", 0.0, 3)])
    frame = m29.triage_genomes(_calls_df([("g1", "blaTEM-1", "x")]),
                               model="dllr", **kw)
    assert "indel_unscored" in frame.iloc[0]["flags"].split(";")


def test_low_ref_identity_flag_propagates():
    kw = _base_kwargs(None)
    # companion member keeps the LOO baseline non-empty (self never counts).
    kw["dllr_df"] = _dllr_df([
        ("TEM-1", "TEM", -50.0, 0, 0.38),
        ("TEM-2", "TEM", 0.0, 0, 1.0),
    ])
    frame = m29.triage_genomes(_calls_df([("g1", "blaTEM-1", "x")]),
                               model="dllr", **kw)
    row = frame.iloc[0]
    assert "low_ref_identity" in row["flags"].split(";")
    assert row.dllr_score == pytest.approx(50.0)
    assert row.triage_grade == "RED"  # alert 50 vs LOO baseline {0} -> pctile 1.0


def test_emb_lookup_distance_to_medoid():
    kw = _base_kwargs(None)
    emb = kw["emb"]
    calls = _calls_df([("g1", "blaTEM-1", "x")])
    frame = m29.triage_genomes(calls, model="embedding", **kw)
    row = frame.iloc[0]
    expect = m29.cosine_distance(emb.by_id["TEM-1"], emb.medoid_vec["TEM"])
    assert row.emb_score == pytest.approx(expect)
    assert row.triage_grade in ("GREEN", "ORANGE", "RED")


def test_emb_medoid_fallback_for_oov_allele():
    kw = _base_kwargs(None)
    calls = _calls_df([("g1", "blaTEM-9999", "novel")])
    frame = m29.triage_genomes(calls, model="embedding", **kw)
    row = frame.iloc[0]
    assert row.emb_score == 0.0  # zero-fill when nothing is scorable
    assert "emb_medoid_fallback" in row["flags"].split(";")
    # no medoid-proxy cell: the genome is ungradable, never a free GREEN
    assert row.triage_grade == "N/A"
    assert "ungradable" in row["flags"].split(";")


def test_emb_unavailable_marks_na():
    kw = _base_kwargs(None)
    kw["emb"] = None
    frame = m29.triage_genomes(_calls_df([("g1", "blaTEM-1", "x")]),
                               model="embedding", **kw)
    row = frame.iloc[0]
    assert math.isnan(row.emb_score)  # NaN -> written as N/A
    assert "emb_unavailable" in row["flags"].split(";")
    assert row.triage_grade == "N/A"
    assert "ungradable" in row["flags"].split(";")


# --------------------------------------------------------- grade rules


@pytest.mark.parametrize(("pctile", "grade"), [
    (1.0, "RED"), (0.75, "RED"), (0.7499, "ORANGE"),
    (0.50, "ORANGE"), (0.4999, "GREEN"), (0.0, "GREEN"),
])
def test_grade_from_pctile_thresholds(pctile, grade):
    assert m29.grade_from_pctile(pctile) == grade


def test_empirical_pctile_strictly_less():
    assert m29.empirical_pctile(1.5, [0.0, 1.0, 2.0]) == pytest.approx(2 / 3)
    assert m29.empirical_pctile(0.0, [0.0, 0.0]) == 0.0
    assert math.isnan(m29.empirical_pctile(1.0, []))  # empty baseline -> NaN


# ------------------------------------------- LOO baselines / ref-identity filter


def test_loo_baseline_excludes_query_self():
    """A self-scored library allele must not sit in its own baseline:
    a 2-member family leaves a denominator of 1 (methods.md §3/§4 LOO)."""
    dllr = _dllr_df([("TEM-1", "TEM", 0.0, 0), ("TEM-2", "TEM", -2.0, 0)])
    baselines = m29.dllr_family_baselines(dllr)
    assert m29.dllr_baseline_for(baselines, "TEM", "TEM-2") == [0.0]
    assert len(m29.dllr_baseline_for(baselines, "TEM", "TEM-1")) == 1
    emb = m29.EmbStore(["TEM-1", "TEM-2"],
                       np.array([[1.0, 0.0], [0.9, 0.1]], dtype=float))
    assert emb.baseline_for("TEM", "TEM-2") == [0.0]
    assert len(emb.baseline_for("TEM", "TEM-1")) == 1
    # behavioral: self-inclusion gave pctile 0.5 (ORANGE); LOO gives 1.0 (RED)
    kw = {"vocab": {"blaTEM-2"}, "dllr_df": dllr, "emb": emb}
    frame = m29.triage_genomes(_calls_df([("g1", "blaTEM-2", "x")]),
                               model="dllr", **kw)
    assert frame.iloc[0].triage_grade == "RED"


def test_baseline_excludes_low_ref_identity_members():
    """methods.md §6.6: ref_identity < 0.90 members stay out of the baseline
    (flag only), so cross-subfamily remote rows cannot pollute the percentile."""
    dllr = _dllr_df([
        ("TEM-1", "TEM", 0.0, 0, 1.0),
        ("TEM-2", "TEM", -2.0, 0, 0.85),  # cross-subfamily remote
        ("TEM-3", "TEM", -4.0, 0, 1.0),
    ])
    baselines = m29.dllr_family_baselines(dllr)
    assert m29.dllr_baseline_for(baselines, "TEM", "TEM-3") == [0.0]
    kw = {"vocab": {"blaTEM-1", "blaTEM-2", "blaTEM-3"},
          "dllr_df": dllr, "emb": _emb_store()}
    frame = m29.triage_genomes(
        _calls_df([("g3", "blaTEM-3", "x"), ("g2", "blaTEM-2", "y")]),
        model="dllr", **kw)
    g3 = frame[frame.genome_id == "g3"].iloc[0]
    g2 = frame[frame.genome_id == "g2"].iloc[0]
    # TEM-3 alert 4.0 vs {0.0} -> pctile 1.0 -> RED (ORANGE 0.5 if the
    # 0.85 member had stayed in the baseline)
    assert g3.triage_grade == "RED"
    # the low-id member is still scored when queried, but flagged
    assert "low_ref_identity" in g2["flags"].split(";")
    assert g2.dllr_score == pytest.approx(2.0)


def test_all_fallback_genome_is_ungradable_not_green():
    """Medoid-fallback cells never become GREEN: an all-fallback genome is
    N/A/ungradable (methods.md §4: no score -> not gradable)."""
    kw = _base_kwargs(None)
    calls = _calls_df([
        ("g1", "blaTEM-9999", "novel"), ("g1", "blaKPC-9999", "novel"),
    ])
    frame = m29.triage_genomes(calls, model="best", **kw)
    row = frame.iloc[0]
    assert row.triage_grade == "N/A"
    flags = set(row["flags"].split(";"))
    assert {"emb_medoid_fallback", "dllr_oov", "ungradable"} <= flags


def test_best_is_worst_of_cells():
    kw = _base_kwargs(None)
    # TEM-2: dllr alert 2.0 vs LOO baseline {0} (RED cell) and an embedding
    # away from the medoid — best must not soften the worst cell.
    calls = _calls_df([("g1", "blaTEM-2", "x")])
    frame = m29.triage_genomes(calls, model="best", **kw)
    assert frame.iloc[0].triage_grade in ("ORANGE", "RED")


def test_best_keeps_presence_oov_from_blanket_red():
    """Presence is flag-only in best: an inventory-OOV allele with calm
    dllr/emb cells stays GREEN (methods.md demo behavior, KPC-203 analogue)."""
    kw = {
        "vocab": {"blaTEM-1", "blaTEM-2"},  # blaTEM-3 absent -> oov, no blanket RED
        "dllr_df": _dllr_df([
            ("TEM-1", "TEM", 0.0, 0),
            ("TEM-2", "TEM", 0.0, 0),
            ("TEM-3", "TEM", 0.0, 0),
        ]),
        # TEM-3 is the family medoid -> calm emb cell despite the oov flag.
        "emb": m29.EmbStore(
            ["TEM-1", "TEM-2", "TEM-3"],
            np.array([[0.8, 0.6], [0.8, -0.6], [1.0, 0.0]], dtype=float),
        ),
    }
    calls = _calls_df([("g1", "blaTEM-3", "novel-to-inventory")])
    frame = m29.triage_genomes(calls, model="best", **kw)
    row = frame.iloc[0]
    assert "oov" in row["flags"].split(";")
    assert row.triage_grade == "GREEN"


def test_output_columns_and_sort_order():
    kw = _base_kwargs(None)
    calls = _calls_df([
        ("g_red", "blaTEM-2", "x"),
        ("g_green", "blaTEM-1", "x"),
        ("g_oov", "blaFOO-7", "y"),
    ])
    frame = m29.triage_genomes(calls, model="best", **kw)
    assert list(frame.columns) == m29.OUT_COLUMNS
    # severity order: RED (worst-of cells) before GREEN before N/A (ungradable)
    assert frame.genome_id.tolist() == ["g_red", "g_green", "g_oov"]


# --------------------------------------------------------- end-to-end CLI


def _write_full_fixture(tmp_path):
    calls = _calls_df([
        ("g1", "blaTEM-1", "known"),
        ("g2", "blaTEM-2", "known"),
        ("g3", "blaTEM-9999", "novel"),
    ])
    calls_path = tmp_path / "calls.csv"
    calls.to_csv(calls_path, index=False)
    inv_path = tmp_path / "inventory.csv"
    _inventory_df(["blaTEM-1", "blaTEM-2", "blaKPC-2"]).to_csv(inv_path, index=False)
    dllr_path = tmp_path / "dllr.csv"
    _dllr_df([
        ("TEM-1", "TEM", 0.0, 0),
        ("TEM-2", "TEM", -2.0, 0),
        ("KPC-2", "KPC", -1.0, 0),
    ]).to_csv(dllr_path, index=False)
    emb = _emb_store()
    npz_path = tmp_path / "emb.npz"
    ids = sorted(emb.by_id)
    _write_npz(npz_path, ids, np.stack([emb.by_id[a] for a in ids]))
    return calls_path, inv_path, dllr_path, npz_path


def test_end_to_end_cli_writes_csv_and_sha256(tmp_path):
    calls_path, inv_path, dllr_path, npz_path = _write_full_fixture(tmp_path)
    out = tmp_path / "triage.csv"
    rc = m29.main([
        "--calls", str(calls_path), "--inventory", str(inv_path),
        "--dllr", str(dllr_path), "--emb", str(npz_path),
        "--model", "best", "--out", str(out), "--stdout-rows", "10",
    ])
    assert rc == 0
    back = pd.read_csv(out, dtype=str, keep_default_na=False)
    assert list(back.columns) == m29.OUT_COLUMNS
    assert len(back) == 3
    assert set(back.triage_grade) <= {"RED", "ORANGE", "GREEN", "N/A"}
    novel = back[back.genome_id == "g3"].iloc[0]
    assert "oov" in novel["flags"].split(";")
    assert "emb_medoid_fallback" in novel["flags"].split(";")
    sha_path = out.with_suffix(".sha256")
    assert sha_path.is_file()
    assert m29.sha256_file(out) in sha_path.read_text()


def test_end_to_end_missing_emb_npz_still_runs(tmp_path):
    calls_path, inv_path, dllr_path, npz_path = _write_full_fixture(tmp_path)
    out = tmp_path / "triage.csv"
    rc = m29.main([
        "--calls", str(calls_path), "--inventory", str(inv_path),
        "--dllr", str(dllr_path), "--emb", str(tmp_path / "missing.npz"),
        "--model", "dllr", "--out", str(out), "--stdout-rows", "0",
    ])
    assert rc == 0
    back = pd.read_csv(out, dtype=str, keep_default_na=False)
    assert (back.emb_score == "N/A").all()


# ------------------------------------------- real-artifact smoke (skip-guarded)


ART_CALLS = REPO / "data/processed/amrfinder_variants.csv"
ART_INV = REPO / "data/processed/audit_v3/gene_inventory.csv"
ART_DLLR = REPO / "results/fusion_features/allele_dllr_600m.csv"
ART_EMB = REPO / "results/embeddings/esmc600m_allele.npz"


@pytest.mark.slow
def test_end_to_end_real_artifacts_50_genomes(tmp_path):
    for path, hint in [
        (ART_CALLS, "scripts/05_amrfinder_call.py"),
        (ART_INV, "scripts/14_build_labels.py"),
        (ART_DLLR, "scripts/fusion_01_allele_dllr.py score"),
        (ART_EMB, "scripts/embed_01_extract_esmc600m.py"),
    ]:
        if not path.exists():
            pytest.skip(f"artifact not in git; regenerate via {hint}")
    inv = pd.read_csv(ART_INV, dtype=str, keep_default_na=False)
    elig = inv[inv.call_kind.eq("bla_protein")
               & inv.feature_eligible.str.lower().eq("true")]
    genomes = sorted(set(elig.genome_id))[:50]
    calls = pd.read_csv(ART_CALLS, dtype=str, keep_default_na=False)
    subset = calls[calls.genome_id.isin(genomes)][
        ["genome_id", "gene_symbol", "allele_name"]]
    calls_path = tmp_path / "calls50.csv"
    subset.to_csv(calls_path, index=False)
    out = tmp_path / "triage50.csv"
    rc = m29.main([
        "--calls", str(calls_path), "--model", "best",
        "--out", str(out), "--stdout-rows", "5",
    ])
    assert rc == 0
    back = pd.read_csv(out, dtype=str, keep_default_na=False)
    assert len(back) == len(genomes)
    assert set(back.triage_grade) <= {"RED", "ORANGE", "GREEN", "N/A"}
    # these genomes come from the inventory itself -> fully in-vocab
    assert (back.n_oov == "0").all()
    assert (back.emb_score != "N/A").all()  # npz present, torch-free lookup


# ------------------------------------------- N/A cell propagation (Batch D)


def test_na_cell_propagates_ungradable_over_green_cells():
    """One N/A cell must not be laundered into a GREEN genome by worst-of.

    KPC-2 is a one-member family -> empty LOO baseline -> N/A cell; TEM-1
    grades GREEN on both dllr and embedding. The N/A cell wins and the genome
    is flagged ungradable (methods.md §4: no score -> ungradable, not calm).
    """
    kw = _base_kwargs(None)
    calls = _calls_df([("g1", "blaTEM-1", "x"), ("g1", "blaKPC-2", "y")])
    frame = m29.triage_genomes(calls, model="best", **kw)
    row = frame.iloc[0]
    assert row.triage_grade == "N/A"
    assert "ungradable" in row["flags"].split(";")


def test_na_cell_propagates_ungradable_over_red_cells():
    """Any N/A cell propagates ungradable — the strict reading: a partially
    ungradable genome is not graded from its remaining cells alone."""
    kw = _base_kwargs(None)
    calls = _calls_df([("g1", "blaTEM-2", "x"), ("g1", "blaKPC-2", "y")])
    frame = m29.triage_genomes(calls, model="best", **kw)
    row = frame.iloc[0]
    assert row.triage_grade == "N/A"
    assert "ungradable" in row["flags"].split(";")


def test_cli_log_prefix_is_30_triage(tmp_path, capsys):
    calls_path, inv_path, dllr_path, npz_path = _write_full_fixture(tmp_path)
    out = tmp_path / "triage.csv"
    rc = m29.main([
        "--calls", str(calls_path), "--inventory", str(inv_path),
        "--dllr", str(dllr_path), "--emb", str(npz_path),
        "--model", "best", "--out", str(out), "--stdout-rows", "0",
    ])
    assert rc == 0
    log = capsys.readouterr().out
    assert "[30-triage]" in log
    assert "[29-triage]" not in log
