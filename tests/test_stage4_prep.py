"""Stage-4 genome-level pipeline on a synthetic fixture (no real-data results).

Fixture: 20 fake genomes x 2 species -- a small world with a conflict group,
an Intermediate group, a predicted-only group, MIC-only records (resolved only
under a versioned breakpoint config), KPC carriers (released to study A; the
study B D179Y/Ω-loop red line is the allelic exclusion table), pure TEM/SHV
versus pure CTX-M genomes, co-carriers, a zero-hit genome, and a
missing-year genome.

Covers the v4 genome x drug APIs: 14 (build_labels + audit + CLI), 15 (frozen
splits random/genome_clonal/family/time with contract v2, availability report),
16 (k-mer features, metrics, grouped bootstrap, verified splits, full CLI with
UNAVAILABLE_CLASS_COUNTS cells). Everything runs on tmp files only.
"""

from __future__ import annotations

import importlib.util
import json
import math
import subprocess
import sys
from pathlib import Path

import pytest

np = pytest.importorskip("numpy")
pd = pytest.importorskip("pandas")

from amr_contract import arrays_sha256, classify_source  # noqa: E402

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
    "computational_method",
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

# (symbol, coverage, method, start, point_mutation); G16 is a zero-hit genome.
GENES = {
    1: [("blaTEM", "100", "BLAST", "1", ""), ("blaTEM", "100", "PARTIAL_match", "500", "")],
    2: [("blaTEM", "100", "BLAST", "1", ""), ("blaSHV", "100", "BLAST", "400", "")],
    3: [("blaTEM", "100", "BLAST", "1", "")],
    4: [("blaTEM", "100", "BLAST", "1", "")],
    5: [("blaTEM", "100", "BLAST", "1", "")],
    6: [("blaTEM", "100", "BLAST", "1", "")],
    7: [("blaCTX-M", "100", "BLAST", "1", "")],
    8: [("blaCTX-M", "100", "BLAST", "1", "")],
    9: [("blaCTX-M", "100", "BLAST", "1", "")],
    10: [("blaCTX-M", "100", "BLAST", "1", "")],
    11: [("blaTEM", "100", "BLAST", "1", "")],
    12: [("blaTEM", "100", "BLAST", "1", ""), ("blaSHV", "100", "BLAST", "400", "")],
    13: [("blaTEM", "100", "BLAST", "1", ""), ("blaCTX-M", "100", "BLAST", "400", "")],
    14: [("blaTEM", "100", "BLAST", "1", ""), ("blaCTX-M", "100", "BLAST", "400", "")],
    15: [("hypothetical_protein", "100", "BLAST", "1", ""),
         ("gyrA", "100", "POINTMutation", "400", "1")],
    16: [],
    17: [("blaTEM", "100", "BLAST", "1", ""), ("blaKPC", "100", "BLAST", "400", "")],
    18: [("blaTEM", "100", "BLAST", "1", ""), ("blaKPC", "100", "BLAST", "400", "")],
    19: [("blaCTX-M", "100", "BLAST", "1", "")],
    20: [("blaCTX-M", "100", "BLAST", "1", "")],
}
YEARS = {
    1: "2014", 2: "2015", 3: "2016", 4: "2014", 5: "2015", 6: "2016",
    7: "2017", 8: "2015", 9: "2018", 10: "2019", 11: "2015", 12: "2016",
    13: "2018", 14: "2019", 15: "2020", 16: "2021", 17: "2020", 18: "2021",
    19: "2022", 20: "",
}
# ("Resistant"|"Susceptible"|"Intermediate"|"MIC"|"predicted")
CEFOTAXIME = {
    1: ["Resistant", "Susceptible"],   # conflict -> group dropped
    2: ["Intermediate"],               # I -> group dropped
    3: ["predicted"],                  # predicted evidence wins -> quarantined
    4: ["MIC"],                        # MIC-only, unresolved without breakpoints
    5: ["Susceptible"], 6: ["Resistant", "Resistant"],  # duplicate same label
    7: ["Susceptible"], 8: ["Resistant"], 9: ["Susceptible"], 10: ["Resistant"],
    11: ["Susceptible"], 12: ["Resistant"], 13: ["Susceptible"], 14: ["Resistant"],
    15: ["Susceptible"], 16: ["Resistant"], 17: ["Resistant"], 18: ["Susceptible"],
    19: ["Susceptible"], 20: ["Susceptible"],
}
MEROPENEM = {**{i: ["Resistant"] for i in range(1, 6)},
             **{i: ["Susceptible"] for i in range(6, 11)}}  # E. coli only

BREAKPOINTS = {
    "standard": "CLSI", "version": "M100-Ed10",
    "source_url": "https://example.org/clsi-m100-ed10",
    "entries": [
        {"species": "Escherichia coli", "drug": "cefotaxime",
         "s_max": 1.0, "r_min": 4.0},
        {"species": "Klebsiella pneumoniae", "drug": "cefotaxime",
         "s_max": 1.0, "r_min": 4.0},
    ],
}


def _species(i: int) -> str:
    return "Escherichia coli" if i <= 10 else "Klebsiella pneumoniae"


def _ast_row(i: int, drug: str, spec: str):
    row = {c: "" for c in AST_COLUMNS}
    row.update({
        "genome_id": f"G{i:02d}", "species": _species(i), "drug": drug,
        "collection_year": YEARS[i], "testing_standard": "CLSI",
        "evidence": "Laboratory Method", "method": "AST",
    })
    if spec == "MIC":
        row.update(method="MIC", sir="", mic_value="0.5", mic_sign="<=", mic_unit="mg/L")
    elif spec == "predicted":
        row.update(sir="Resistant", computational_method="in silico model")
    else:
        row.update(sir=spec)
    return row


def build_fixture(root: Path) -> dict[str, Path]:
    """Write variants/AST/clone-groups fixture; return their paths."""
    variants, ast, fasta = [], [], []
    for i in range(1, 21):
        genome, species = f"G{i:02d}", _species(i)
        for sym, cov, method, start, point in GENES[i]:
            stop = str(int(start) + 299)
            variants.append({
                "genome_id": genome, "species": species, "contig": "c1",
                "start": start, "stop": stop, "gene_symbol": sym,
                "allele_name": "", "class": "BETA-LACTAMASE",
                "identity": "100.0", "coverage": cov,
                "point_mutation": point, "method": method,
            })
            sid = f"{genome}|c1|{start}|{stop}|{sym}"
            rng = np.random.default_rng(10_000 * i + int(start))
            fasta.append(f">{sid}\n{''.join(rng.choice(list(AA), size=40))}")
        for spec in CEFOTAXIME.get(i, []):
            ast.append(_ast_row(i, "cefotaxime", spec))
        for spec in MEROPENEM.get(i, []):
            ast.append(_ast_row(i, "meropenem", spec))
    ast.append(_ast_row(1, "ciprofloxacin", "Resistant"))  # non-G1, filtered

    clone = pd.DataFrame(
        {"genome_id": [f"G{i:02d}" for i in range(1, 21)],
         "cluster_id": [f"C{(i + 1) // 2:02d}" for i in range(1, 21)]})
    paths = {
        "variants": root / "variants.csv", "ast": root / "ast.csv",
        "fasta": root / "genes.fa", "clone": root / "clone_groups.csv",
        "out": root / "audit", "splits": root / "splits",
        "breakpoints": root / "breakpoints.json",
        "bla_labels": root / "bla_variant_labels.csv",
        "exclusion": root / "study_b_d179y_exclusion.csv",
    }
    pd.DataFrame(variants, columns=VARIANT_COLUMNS).to_csv(paths["variants"], index=False)
    pd.DataFrame(ast, columns=AST_COLUMNS).to_csv(paths["ast"], index=False)
    paths["fasta"].write_text("\n".join(fasta) + "\n", encoding="utf-8")
    clone.to_csv(paths["clone"], index=False)
    paths["breakpoints"].write_text(json.dumps(BREAKPOINTS) + "\n", encoding="utf-8")
    bla = pd.DataFrame([
        {"allele": "KPC-900", "gene_family": "KPC", "source": "fixture",
         "variants_json": json.dumps([{"type": "sub", "pos": 100, "ref_aa": "A",
                                       "mut_aa": "T", "ambler_position": None}])},
        {"allele": "KPC-901", "gene_family": "KPC", "source": "fixture",
         "variants_json": json.dumps([{"type": "sub", "pos": 178, "ref_aa": "D",
                                       "mut_aa": "Y", "ambler_position": None}])},
        {"allele": "CTX-M-900", "gene_family": "CTX-M", "source": "fixture",
         "variants_json": json.dumps([{"type": "sub", "pos": 170, "ref_aa": "G",
                                       "mut_aa": "D", "ambler_position": None}])},
        {"allele": "TEM-900", "gene_family": "TEM", "source": "fixture",
         "variants_json": json.dumps([{"type": "sub", "pos": 200, "ref_aa": "L",
                                       "mut_aa": "Q", "ambler_position": None}])},
    ])
    bla.to_csv(paths["bla_labels"], index=False)
    return paths


@pytest.fixture()
def fx(tmp_path: Path) -> dict[str, Path]:
    paths = build_fixture(tmp_path)
    rc = m14.main([
        "--variants", str(paths["variants"]), "--ast", str(paths["ast"]),
        "--out-dir", str(paths["out"]),
        "--bla-variants", str(paths["bla_labels"]),
        "--exclusion-out", str(paths["exclusion"]),
    ])
    assert rc == 0
    paths["labels"] = paths["out"] / "labels_genome_drug.csv"
    paths["inventory"] = paths["out"] / "gene_inventory.csv"
    paths["audit_json"] = paths["out"] / "data_audit.json"
    paths["groups"] = paths["out"] / "ast_group_audit.csv"
    return paths


def _freeze_all(fx, splits="random,genome_clonal,family,time", extra=()):
    args = ["--labels", str(fx["labels"]), "--out-dir", str(fx["splits"]),
            "--splits", splits, "--clone-groups", str(fx["clone"]), *extra]
    return m15.main(args)


def _genome_splits(fx, name: str) -> dict[str, str]:
    idx = pd.read_csv(fx["splits"] / f"{name}.csv", dtype=str, keep_default_na=False)
    return dict(zip(idx.genome_id, idx.split, strict=True))


# ---------------------------------------------------------------- 14

@pytest.mark.parametrize("allele,gene,expected", [
    ("blaTEM-116", None, "TEM"), ("TEM-1", None, "TEM"),
    (None, "blaCTX-M-15", "CTX-M"), ("CTXM-27", None, "CTX-M"),
    ("blaSHV-12", None, "SHV"), ("blaKPC-2", None, "KPC"),
    ("OXA-48", None, "OXA"), ("blaOXA-213", None, "OXA"),
    ("unknown_allele", None, "OTHER"), (None, None, "OTHER"),
    ("", "hypothetical_protein", "OTHER"), (None, "gyrA", "OTHER"),
    ("blaTEM-1", "gyrA", "TEM"),  # gene symbol searched before allele
])
def test_parse_family(allele, gene, expected):
    assert m14.parse_family(allele, gene) == expected


def test_mic_to_sir_requires_versioned_breakpoints():
    sp = "Escherichia coli"
    bp = {("Escherichia coli", "cefotaxime"): (1.0, 4.0)}
    assert m14.mic_to_sir(0.5, "<=", "mg/L", sp, "cefotaxime") is None  # no cfg
    assert m14.mic_to_sir(0.5, "<=", "mg/L", sp, "cefotaxime", bp) == "S"
    assert m14.mic_to_sir(2.0, "", "mg/L", sp, "cefotaxime", bp) == "I"
    assert m14.mic_to_sir(4.0, ">=", "mg/L", sp, "cefotaxime", bp) == "R"
    assert m14.mic_to_sir(2.0, "<=", "mg/L", sp, "cefotaxime", bp) is None  # spans
    assert m14.mic_to_sir(0.5, "", "ug/mL", sp, "cefotaxime", bp) == "S"
    assert m14.mic_to_sir(0.5, "", "g/L", sp, "cefotaxime", bp) is None  # unit
    assert m14.mic_to_sir(1.0, "", "mg/L", sp, "meropenem", bp) is None  # no entry
    assert m14.mic_to_sir(-1, "", "mg/L", sp, "cefotaxime", bp) is None  # invalid


def test_mic_to_sir_breakpoint_edges_are_inclusive():
    """Exact S_max folds to S and exact R_min folds to R."""
    sp = "Klebsiella pneumoniae"
    bp = {("Klebsiella pneumoniae", "meropenem"): (1.0, 4.0)}
    assert m14.mic_to_sir(1.0, "=", "mg/L", sp, "meropenem", bp) == "S"  # == S_max
    assert m14.mic_to_sir(4.0, "", "mg/L", sp, "meropenem", bp) == "R"   # == R_min
    assert m14.mic_to_sir(2.0, "", "mg/L", sp, "meropenem", bp) == "I"
    assert m14.mic_to_sir(1.0, "", "µg/mL", sp, "meropenem", bp) == "S"  # µ -> u alias


def test_mic_to_sir_censored_reads_fold_only_when_wholly_inside():
    sp = "Klebsiella pneumoniae"
    bp = {("Klebsiella pneumoniae", "meropenem"): (1.0, 4.0)}
    assert m14.mic_to_sir(1.0, "<=", "mg/L", sp, "meropenem", bp) == "S"   # top edge == S_max
    assert m14.mic_to_sir(2.0, "<=", "mg/L", sp, "meropenem", bp) is None  # spans I/R
    assert m14.mic_to_sir(4.0, ">=", "mg/L", sp, "meropenem", bp) == "R"   # bottom edge == R_min
    assert m14.mic_to_sir(2.0, ">=", "mg/L", sp, "meropenem", bp) is None  # spans S/I


def test_load_breakpoints_provenance_required(tmp_path):
    cfg = json.loads(json.dumps(BREAKPOINTS))
    assert m14.load_breakpoints(None) is None
    path = tmp_path / "bp.json"
    path.write_text(json.dumps(cfg), encoding="utf-8")
    assert m14.load_breakpoints(path)["standard"] == "CLSI"

    for fix in ({"version": ""}, {"source_url": "http://example.org/x"},
                {"entries": [{"species": "Escherichia coli", "drug": "cefotaxime",
                              "s_max": 4.0, "r_min": 1.0}]}):
        bad = {**cfg, **fix}
        path.write_text(json.dumps(bad), encoding="utf-8")
        with pytest.raises(ValueError):
            m14.load_breakpoints(path)

    dup = {**cfg, "entries": cfg["entries"] + [cfg["entries"][0]]}
    path.write_text(json.dumps(dup), encoding="utf-8")
    with pytest.raises(ValueError, match="duplicate"):
        m14.load_breakpoints(path)


def test_aggregate_labels_conflict_drops_group():
    assert m14.aggregate_labels(["S", "R", None]) == (None, True)  # conflict
    assert m14.aggregate_labels(["S", "I"]) == (None, True)
    assert m14.aggregate_labels(["S", "S"]) == ("S", False)
    assert m14.aggregate_labels(["R"]) == ("R", False)
    assert m14.aggregate_labels([None, None]) == (None, False)


def test_classify_source_prediction_overrides_lab_flag():
    assert classify_source({"evidence": "Laboratory Method"}) == "confirmed_laboratory"
    assert classify_source({"evidence": "Laboratory Method",
                            "computational_method": "model"}) == "predicted"
    assert classify_source({"evidence": "Automated Astology"}) == "unverified"
    assert classify_source({"method": "Predicted by tool"}) == "predicted"


def test_gene_inventory_features_not_labels(fx):
    inv = pd.read_csv(fx["inventory"], dtype=str, keep_default_na=False)
    assert {"sequence_id", "call_kind", "family", "feature_eligible"} <= set(inv)
    assert (inv.sequence_id == inv.genome_id + "|c1|" + inv.start + "|"
            + inv.stop + "|" + inv.gene_symbol).all()

    g13 = inv[inv.genome_id == "G13"]
    assert set(g13.family) == {"TEM", "CTX-M"} and set(g13.call_kind) == {"bla_protein"}
    gyr = inv[inv.gene_symbol == "gyrA"]
    assert len(gyr) == 1 and gyr.iloc[0].call_kind == "chromosomal_point"
    # PARTIAL method row is feature-ineligible but stays a bla_protein call
    partial = inv[(inv.genome_id == "G01") & (inv.method == "PARTIAL_match")]
    assert partial.iloc[0].feature_eligible == "False"
    assert "G16" not in set(inv.genome_id)  # zero-hit genome

    with pytest.raises(ValueError, match="duplicate calling locus"):
        m14.gene_inventory(pd.concat([inv[VARIANT_COLUMNS[:11] + ["method"]],
                                      inv.iloc[[0]][VARIANT_COLUMNS[:11] + ["method"]]],
                                     ignore_index=True))


def test_build_labels_fixture(fx):
    labels = pd.read_csv(fx["labels"], dtype=str, keep_default_na=False)
    assert list(labels.columns) == m14.LABEL_COLUMNS
    assert len(labels) == 26  # genome x drug accepted pairs
    assert set(labels.sir) <= {"S", "R"}
    assert set(labels.drug) == {"cefotaxime", "meropenem"}  # G1 allowlist

    def has(genome, drug):
        return ((labels.genome_id == genome) & (labels.drug == drug)).any()

    assert not has("G01", "cefotaxime")   # conflict group dropped whole
    assert not has("G02", "cefotaxime")   # Intermediate dropped, never relabelled
    assert not has("G03", "cefotaxime")   # predicted-only quarantined
    assert not has("G04", "cefotaxime")   # MIC unresolved without breakpoints
    assert not has("G01", "ciprofloxacin")  # non-G1 filtered

    g6 = labels[(labels.genome_id == "G06") & (labels.drug == "cefotaxime")]
    assert g6.iloc[0].n_records == "2" and g6.iloc[0].sir == "R"
    g17 = labels[labels.genome_id == "G17"]
    assert g17.holdout_reason.eq("").all()  # KPC carriers released to study A (v4)
    assert labels[labels.genome_id == "G05"].holdout_reason.eq("").all()
    assert labels[labels.genome_id == "G13"].iloc[0].families == "CTX-M;TEM"
    assert labels[labels.genome_id == "G20"].iloc[0].collection_year == ""

    groups = pd.read_csv(fx["groups"], dtype=str, keep_default_na=False)
    reasons = {(r.genome_id, r.drug): r.reason for r in groups.itertuples()}
    assert reasons[("G01", "cefotaxime")] == "conflict"
    assert reasons[("G02", "cefotaxime")] == "intermediate"
    assert reasons[("G04", "cefotaxime")] == "unresolved"
    assert ("G03", "cefotaxime") not in reasons  # never eligible

    stats = json.loads(fx["audit_json"].read_text(encoding="utf-8"))
    assert stats["sample_unit"] == "genome_id x drug"
    assert stats["conflict_policy"] == "drop" and stats["intermediate_policy"] == "drop"
    assert stats["mic_policy"] == "disabled"
    assert stats["source_rows"] == {"confirmed_laboratory": 32, "predicted": 1}
    assert stats["group_outcomes"] == {"accepted": 26, "conflict": 1,
                                       "intermediate": 1, "unresolved": 1}
    assert stats["calling"]["zero_hit_genomes"] == 1
    assert stats["calling"]["feature_ineligible_rows"] == 1


def test_build_labels_with_breakpoints_resolves_mic(fx):
    v = pd.read_csv(fx["variants"], dtype=str, keep_default_na=False)
    a = pd.read_csv(fx["ast"], dtype=str, keep_default_na=False)
    labels, _, audit, groups, stats = m14.build_labels(v, a, BREAKPOINTS)
    g4 = labels[(labels.genome_id == "G04") & (labels.drug == "cefotaxime")]
    assert len(g4) == 1 and g4.iloc[0].sir == "S"
    assert stats["mic_policy"] == BREAKPOINTS
    conv = audit[(audit.genome_id == "G04") & (audit.drug == "cefotaxime")]
    assert set(conv.reason) == {"mic_converted"}
    assert ((groups.genome_id == "G04") & (groups.drug == "cefotaxime")
            & (groups.reason == "accepted")).any()


def test_gate_counts_table(fx):
    labels = pd.read_csv(fx["labels"], dtype=str, keep_default_na=False)
    gate = m14.gate_counts(labels)
    assert len(gate) == 22  # 2 species x 11 G1 drugs
    ec_ctx = gate[(gate.species == "Escherichia coli") & (gate.drug == "cefotaxime")]
    assert ec_ctx.iloc[0].n_genomes == 6 and ec_ctx.iloc[0].n_reserved == 0
    kp_ctx = gate[(gate.species == "Klebsiella pneumoniae") & (gate.drug == "cefotaxime")]
    assert kp_ctx.iloc[0].n_genomes == 10 and kp_ctx.iloc[0].n_reserved == 0  # KPC released
    assert kp_ctx.iloc[0].n_development == 10
    assert set(gate.verdict) == {"CASE_ONLY"}


def test_cli_14_writes_audit_outputs(fx):
    for name in ("labels_genome_drug.csv", "gene_inventory.csv",
                 "ast_record_audit.csv", "ast_group_audit.csv", "g1_counts.csv",
                 "data_audit.json"):
        assert (fx["out"] / name).is_file()
    stats = json.loads(fx["audit_json"].read_text(encoding="utf-8"))
    assert set(stats["inputs"]) == {str(fx["variants"]), str(fx["ast"])}
    assert stats["G1"]["verdict"] == "PENDING_CLONE_QC"


def test_study_b_exclusion_table(fx):
    """Allelic D179Y/Ω-loop exclusion: KPC D178Y + sequential 163-182 hits."""
    assert fx["exclusion"].is_file()
    table = pd.read_csv(fx["exclusion"], dtype=str, keep_default_na=False)
    assert list(table.columns) == m14.EXCLUSION_COLUMNS
    by_allele = dict(zip(table.allele, table.exclusion_reason, strict=True))
    assert set(by_allele) == {"KPC-901", "CTX-M-900"}  # KPC-900/TEM-900 stay eligible
    assert by_allele["KPC-901"] == "kpc_d178y_equals_ambler_d179y;omega_loop_sequential_163_182"
    assert by_allele["CTX-M-900"] == "omega_loop_sequential_163_182"
    # the table is a stage-7 input, never a genome-level filter
    labels = pd.read_csv(fx["labels"], dtype=str, keep_default_na=False)
    assert labels.holdout_reason.eq("").all()
    stats = json.loads(fx["audit_json"].read_text(encoding="utf-8"))
    assert stats["study_b_exclusion"]["rows"] == 2
    assert stats["study_b_exclusion"]["output"] == str(fx["exclusion"])


# ---------------------------------------------------------------- 15

def test_splits_four_and_reproducible(fx):
    assert _freeze_all(fx) == 0

    family = {"G01": "train", "G02": "train", "G03": "train", "G04": "train",
              "G05": "train", "G06": "train", "G11": "train", "G12": "train",
              "G07": "test", "G08": "test", "G09": "test", "G10": "test",
              "G19": "test", "G20": "test",
              "G13": "excluded", "G14": "excluded", "G15": "excluded",
              "G16": "excluded", "G17": "excluded", "G18": "excluded"}
    assert _genome_splits(fx, "family") == family

    time_split = _genome_splits(fx, "time")
    assert {g for g, s in time_split.items() if s == "excluded"} == {"G20"}  # missing year only
    assert {g for g, s in time_split.items() if s == "train"} == {
        "G01", "G02", "G03", "G04", "G05", "G06", "G07", "G08", "G11", "G12"}
    assert {g for g, s in time_split.items() if s == "test"} == {
        "G09", "G10", "G13", "G14", "G15", "G16", "G17", "G18", "G19"}

    clone = _genome_splits(fx, "genome_clonal")
    idx = pd.read_csv(fx["splits"] / "genome_clonal.csv", dtype=str,
                      keep_default_na=False)
    for cid in idx.group_id.unique():
        sides = set(idx[idx.group_id == cid].split)
        assert len(sides) == 1  # whole clone clusters stay together
    assert set(clone.values()) == {"train", "test"}  # no KPC holdout left to exclude

    first_arrays: dict[str, dict[str, np.ndarray]] = {}
    for name in m15.ALL_SPLITS:
        for suffix in (".npz", ".csv", ".json"):
            assert (fx["splits"] / f"{name}{suffix}").is_file()
        d = np.load(fx["splits"] / f"{name}.npz", allow_pickle=False)
        first_arrays[name] = {k: d[k].copy() for k in d.files}
        parts = [set(d[k].tolist()) for k in ("train_idx", "test_idx", "excluded_idx")]
        assert sum(map(len, parts)) == len(set().union(*parts)) == 26  # label rows
        assert d["train_idx"].size > 0 and d["test_idx"].size > 0

    report = json.loads((fx["splits"] / "availability.json").read_text(encoding="utf-8"))
    assert report["benchmark_ready"] is True
    assert set(report["splits"]) == set(m15.ALL_SPLITS)
    assert all(s["status"] == "READY" for s in report["splits"].values())

    assert _freeze_all(fx) == 0  # frozen compare-before-write, no abort
    for name, want in first_arrays.items():
        d = np.load(fx["splits"] / f"{name}.npz", allow_pickle=False)
        for key, arr in want.items():
            assert np.array_equal(d[key], arr), f"{name}/{key} not reproducible"


def test_split_time_and_label_row_counts(fx):
    assert _freeze_all(fx, splits="time") == 0
    d = np.load(fx["splits"] / "time.npz", allow_pickle=False)
    assert (len(d["train_idx"]), len(d["test_idx"]), len(d["excluded_idx"])) == (14, 11, 1)
    contract = json.loads((fx["splits"] / "time.json").read_text(encoding="utf-8"))
    assert contract["time_cutoff"] == 2017 and contract["time_test_max"] == 2023


def test_contract_v2_fields(fx):
    assert _freeze_all(fx, splits="random,genome_clonal") == 0
    labels, genomes = m15.load_labels(fx["labels"])
    assert len(genomes) == 20 and len(labels) == 26

    contract = json.loads((fx["splits"] / "random.json").read_text(encoding="utf-8"))
    assert contract["schema_version"] == 2
    assert contract["sample_unit"] == "genome_id x drug"
    assert contract["holdout_policy"] == "exclude all nonempty holdout_reason"
    assert contract["group_key"] == "genome_id" and contract["purpose"] == "diagnostic"
    with np.load(fx["splits"] / "random.npz", allow_pickle=False) as saved:
        data = {k: saved[k].copy() for k in saved.files}
    assert contract["arrays_sha256"] == arrays_sha256(data)

    clone_contract = json.loads(
        (fx["splits"] / "genome_clonal.json").read_text(encoding="utf-8"))
    assert clone_contract["group_key"] == "cluster_id"
    assert clone_contract["purpose"] == "clone_generalization"
    assert "clone_groups" in clone_contract["inputs"]


def test_freeze_detects_tampering(fx):
    assert _freeze_all(fx, splits="random") == 0
    npz = fx["splits"] / "random.npz"
    with np.load(npz, allow_pickle=False) as saved:
        data = {k: saved[k].copy() for k in saved.files}
    data["train_idx"] = data["train_idx"] + 1
    np.savez(npz, **data)
    with pytest.raises(ValueError, match="frozen indices changed"):
        _freeze_all(fx, splits="random")

    # changed config against an intact freeze also aborts
    assert _freeze_all(fx, splits="family") == 0
    with pytest.raises(ValueError, match="frozen contract changed"):
        _freeze_all(fx, splits="family", extra=["--seed", "7"])


def test_unavailable_splits_abort_or_report(fx, tmp_path):
    args = ["--labels", str(fx["labels"]), "--out-dir", str(tmp_path / "sp"),
            "--splits", "random,genome_clonal"]
    with pytest.raises(ValueError, match="genome_clonal"):
        m15.main(args)

    assert m15.main([*args, "--allow-unavailable"]) == 0
    report = json.loads((tmp_path / "sp" / "availability.json").read_text(encoding="utf-8"))
    assert report["benchmark_ready"] is False
    assert report["splits"]["random"]["status"] == "READY"
    status = report["splits"]["genome_clonal"]
    assert status["status"] == "UNAVAILABLE" and "clone-groups" in status["reason"]
    assert not (tmp_path / "sp" / "genome_clonal.npz").exists()


def test_load_labels_rejects_old_or_dirty_schemas(fx, tmp_path):
    good = pd.read_csv(fx["labels"], dtype=str, keep_default_na=False)

    old = good.rename(columns={"genome_id": "gene_seq_id"})
    old.to_csv(tmp_path / "old.csv", index=False)
    with pytest.raises(ValueError, match="old pair labels"):
        m15.load_labels(tmp_path / "old.csv")

    dup = pd.concat([good, good.iloc[[0]]], ignore_index=True)
    dup.to_csv(tmp_path / "dup.csv", index=False)
    with pytest.raises(ValueError, match="duplicate genome x drug"):
        m15.load_labels(tmp_path / "dup.csv")

    intermediate = good.copy()
    intermediate.loc[0, "sir"] = "I"
    intermediate.to_csv(tmp_path / "i.csv", index=False)
    with pytest.raises(ValueError, match="S/R only"):
        m15.load_labels(tmp_path / "i.csv")

    # one genome whose rows disagree on species -> inconsistent metadata
    first = good.iloc[[0]].copy()
    first["drug"] = "cefotaxime"
    first["species"] = "Klebsiella pneumoniae"
    dirty = pd.concat([good, first], ignore_index=True)
    dirty.to_csv(tmp_path / "dirty.csv", index=False)
    with pytest.raises(ValueError, match="inconsistent genome metadata"):
        m15.load_labels(tmp_path / "dirty.csv")


def test_optional_mmseqs_split_fails_closed(fx):
    args = ["--labels", str(fx["labels"]), "--out-dir", str(fx["splits"] / "mm"),
            "--splits", "mmseqs2_40"]
    with pytest.raises(ValueError, match="mmseqs2_40"):
        m15.main(args)
    assert m15.main([*args, "--allow-unavailable"]) == 0
    report = json.loads((fx["splits"] / "mm" / "availability.json").read_text(encoding="utf-8"))
    assert report["splits"]["mmseqs2_40"]["status"] == "UNAVAILABLE"
    assert "--cluster-tsv" in report["splits"]["mmseqs2_40"]["reason"]


def test_cluster_tsv_and_connected_groups(tmp_path):
    tsv = tmp_path / "c.tsv"
    tsv.write_text("repA\tmem1\nrepA\tmem2\nrepB\tmem3\n", encoding="utf-8")
    clusters = m15.load_cluster_tsv(tsv)
    assert clusters == {"mem1": "repA", "mem2": "repA", "mem3": "repB"}

    bad = tmp_path / "bad.tsv"
    bad.write_text("a\tb\tc\n", encoding="utf-8")
    with pytest.raises(ValueError, match="native MMseqs"):
        m15.load_cluster_tsv(bad)
    conflict = tmp_path / "conflict.tsv"
    conflict.write_text("repA\tmem\nrepB\tmem\n", encoding="utf-8")
    with pytest.raises(ValueError, match="multiple clusters"):
        m15.load_cluster_tsv(conflict)

    inv = pd.DataFrame({"genome_id": ["G1", "G2", "G3"],
                        "sequence_id": ["s1", "s2", "s3"]})
    groups = m15.connected_genome_groups(inv, {"s1": "repA", "s2": "repA",
                                               "s3": "repB"}, {"G1", "G2", "G3"})
    assert groups["G1"] == groups["G2"] != groups["G3"]


# ---------------------------------------------------------------- 16 core

def test_kmer_features():
    vocab = m16.kmer_vocab(3)
    assert len(vocab) == 20 ** 3 and "ACD" in vocab
    vec = m16.kmer_features("ACDEFGHIKL")  # 8 valid windows
    assert vec.shape == (8000,)
    assert vec.sum() == pytest.approx(1.0)
    assert np.array_equal(vec, m16.kmer_features("ACDEFGHIKL"))  # deterministic
    partial = m16.kmer_features("ACDXFGHI")  # 3 valid of 6
    assert partial.sum() == pytest.approx(1.0)
    assert m16.kmer_features("AXYZ").sum() == 0.0  # nothing valid


def test_metrics_known_values():
    y = np.array([0, 0, 1, 1])
    assert m16.auroc(y, np.array([0.1, 0.2, 0.9, 0.8])) == pytest.approx(1.0)
    assert m16.auroc(y, np.array([0.9, 0.8, 0.2, 0.1])) == pytest.approx(0.0)
    assert m16.auroc(np.array([0, 1]), np.array([0.5, 0.5])) == pytest.approx(0.5)
    assert math.isnan(m16.auroc(np.array([1, 1]), np.array([0.2, 0.9])))
    assert m16.auprc(np.array([0, 1, 1]), np.array([0.4, 0.35, 0.8])) \
        == pytest.approx(0.5 + 0.5 * 2 / 3)
    assert m16.mcc(np.array([1, 1, 0, 0]), np.array([0.9, 0.1, 0.8, 0.2])) == 0.0
    assert m16.mcc(np.array([1, 0]), np.array([0.9, 0.1])) == 1.0
    assert m16.ece(np.array([0, 1]), np.array([0.0, 1.0])) == 0.0
    assert m16.ece(np.array([0, 0]), np.array([0.9, 0.9])) == pytest.approx(0.9)


def test_grouped_bootstrap_deterministic():
    rng = np.random.default_rng(0)
    y = rng.integers(0, 2, size=60)
    score = rng.random(60)
    groups = rng.integers(0, 10, size=60).astype(str)
    lo1, hi1 = m16.bootstrap_ci(y, score, "auroc", n_boot=200, seed=7, groups=groups)
    lo2, hi2 = m16.bootstrap_ci(y, score, "auroc", n_boot=200, seed=7, groups=groups)
    assert (lo1, hi1) == (lo2, hi2) and 0.0 <= lo1 <= hi1 <= 1.0

    lo, hi = m16.bootstrap_ci(np.zeros(20), score[:20], "auroc", n_boot=50)
    assert math.isnan(lo) and math.isnan(hi)  # single class -> degenerate

    point, dlo, dhi = m16.paired_bootstrap_delta(
        y, score + 0.05, score, "auroc", n_boot=200, seed=7, groups=groups)
    point2, dlo2, dhi2 = m16.paired_bootstrap_delta(
        y, score + 0.05, score, "auroc", n_boot=200, seed=7, groups=groups)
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


def test_verified_split_contract_checks(fx):
    assert _freeze_all(fx, splits="random") == 0
    labels, _ = m15.load_labels(fx["labels"])
    sha = m15.sha256_file(fx["labels"])
    npz = fx["splits"] / "random.npz"
    data, contract = m16.verified_split(npz, labels, sha)
    assert contract["schema_version"] == 2 and data["train_idx"].size > 0

    with pytest.raises(ValueError, match="SHA256"):
        m16.verified_split(npz, labels, "0" * 64)

    with np.load(npz, allow_pickle=False) as saved:
        tampered = {k: saved[k].copy() for k in saved.files}
    tampered["train_idx"] = tampered["train_idx"].copy()
    tampered["train_idx"][0] = tampered["test_idx"][0]
    np.savez(npz, **tampered)
    with pytest.raises(ValueError, match="checksum mismatch"):
        m16.verified_split(npz, labels, sha)

    meta = fx["splits"] / "random.json"
    contract["schema_version"] = 1  # stale contract is checked before arrays
    meta.write_text(json.dumps(contract), encoding="utf-8")
    with pytest.raises(ValueError, match="stale split contract"):
        m16.verified_split(npz, labels, sha)


def test_feature_records_and_pooled_kmer(fx):
    inv = pd.read_csv(fx["inventory"], dtype=str, keep_default_na=False)
    records = m16.feature_records(inv)
    assert records["G01"] == {"bla_protein:blaTEM": 1.0}  # PARTIAL row skipped
    assert records["G13"] == {"bla_protein:blaTEM": 1.0, "bla_protein:blaCTX-M": 1.0}
    assert "G16" not in records  # zero-hit genome -> empty feature dict upstream

    bla = inv[inv.call_kind.eq("bla_protein")
              & inv.feature_eligible.str.lower().eq("true")]
    rng = np.random.default_rng(3)
    fa = fx["fasta"].parent / "pooled.fa"
    fa.write_text("".join(
        f">{sid}\n{''.join(rng.choice(list(AA), size=40))}\n" for sid in bla.sequence_id),
        encoding="utf-8")
    genome_ids = sorted(bla.genome_id.unique())
    mat = m16.pooled_features(genome_ids, inv, fa, k=3)
    assert mat.shape == (len(genome_ids), 8001)
    assert (mat[:, -1] > 0).all()

    # drop the first sequence entirely -> every protein must be observed
    entries = [e for e in fa.read_text(encoding="utf-8").split(">") if e]
    fa.write_text(">" + ">".join(entries[1:]), encoding="utf-8")
    with pytest.raises(ValueError, match="missing observed protein"):
        m16.pooled_features(genome_ids, inv, fa, k=3)

    fa.write_text(f">{bla.sequence_id.iloc[0]}\nXXXX\n", encoding="utf-8")
    with pytest.raises(ValueError, match="noncanonical"):
        m16.pooled_features(genome_ids, inv, fa, k=3)


# ---------------------------------------------------------------- CLI / E2E

@pytest.mark.parametrize("script", [
    "14_build_labels.py", "15_make_splits.py", "16_kmer_baseline.py",
])
def test_cli_help(script):
    proc = subprocess.run([sys.executable, str(SCRIPTS / script), "--help"],
                          capture_output=True, text=True, timeout=120)
    assert proc.returncode == 0, proc.stderr
    assert "usage:" in proc.stdout


def test_pipeline_end_to_end(fx, tmp_path):
    """14 -> 15 -> 16 on the fixture: statuses and metrics csv materialise."""
    pytest.importorskip("sklearn")
    assert _freeze_all(fx) == 0
    out = tmp_path / "metrics.csv"
    rc = m16.main([
        "--labels", str(fx["labels"]), "--splits-dir", str(fx["splits"]),
        "--inventory", str(fx["inventory"]), "--out", str(out),
        "--models", "logreg,rf", "--n-boot", "50",
    ])
    assert rc == 0 and out.is_file()
    assert out.with_suffix(".json").is_file()

    table = pd.read_csv(out)
    assert list(table.columns) == list(m16.COLUMN_ORDER)  # shared 16/20 schema
    assert len(table) == 32  # 4 splits x 2 species x 2 drugs x 2 models
    assert set(table["split"]) == set(m16.ALL_SPLITS)
    assert set(table["drug"]) == {"cefotaxime", "meropenem"}
    assert set(table["model"]) == {"logreg", "rf"}
    assert set(table["status"]) == {"OK", "UNAVAILABLE_CLASS_COUNTS", "SINGLE_CLASS_TEST"}
    assert set(table[table.status == "UNAVAILABLE_CLASS_COUNTS"]["drug"]) == {"meropenem"}
    ok = table[table.status == "OK"]
    assert len(ok) > 0
    auroc = ok["auroc_mean"].dropna()
    assert len(auroc) > 0 and ((auroc >= 0) & (auroc <= 1)).all()
    estimable = ok[ok.n_test_groups.ge(2)]
    assert estimable["auroc_ci_lo"].le(estimable["auroc_ci_hi"]).all()
    single_group = ok[ok.n_test_groups.lt(2)]
    assert len(single_group) > 0  # fixture exercises the non-estimable boundary
    assert single_group[["auroc_ci_lo", "auroc_ci_hi"]].isna().all().all()
    assert table[table.model == "logreg"]["delta_auroc_ref"].isna().all()
    assert "delta_auroc_ref" in table.columns
    provenance = json.loads(out.with_suffix(".json").read_text(encoding="utf-8"))
    assert provenance["sample_unit"] == "genome_id x drug"
    assert provenance["G2"] == "NOT_EVALUATED"
