"""scripts/19_clone_qc.py on synthetic fixtures (no label rebuild).

Generated world: one Escherichia coli cell above the clone-warning bar
(top3 = 0.85 -> PASS+CLONE_WARNING), one clean K. pneumoniae cell below the
bar (top3 = 0.3 -> plain PASS), one tiny CASE_ONLY Kp cell that keeps
CASE_ONLY despite top3 = 0.75, plus a KPC-reserved genome and a genome
missing from the clone map (counts as its own UNMAPPED group). Covers
cell_clone_stats, g1_verdict threshold semantics (>= 0.50 warns, < 0.50
does not), attach_g1/attach_g15 output columns, and the caliber-mismatch
guard.
"""

from __future__ import annotations

import importlib.util
from pathlib import Path

import pytest

pd = pytest.importorskip("pandas")

REPO = Path(__file__).resolve().parents[1]
SCRIPTS = REPO / "scripts"


def _load(name: str, filename: str):
    spec = importlib.util.spec_from_file_location(name, SCRIPTS / filename)
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


m19 = _load("cloneqc19", "19_clone_qc.py")

# genome_id -> clone_group; "700.1" is deliberately absent (zero AMRFinder rows)
CLONE_MAP = {
    "100.1": "Ec_ST131", "100.2": "Ec_ST131", "100.3": "Ec_ST131",
    "100.4": "Ec_ST131", "100.5": "Ec_ST95", "100.6": "Ec_ST95",
    "100.7": "Ec_ST69",
    "200.1": "Kp_ST258", "200.2": "Kp_ST307", "200.3": "Kp_ST15",
    "200.4": "Kp_ST45",
}


def _labels(rows):
    return pd.DataFrame(rows, columns=["genome_id", "species", "drug", "sir",
                                       "holdout_reason"])


def _row(genome_id, species, drug, sir, holdout=""):
    return (genome_id, species, drug, sir, holdout)


def _build_world():
    """Generated labels + clone map: one warning-bar Ec cell, one clean Kp
    cell, one tiny CASE_ONLY Kp cell, plus one KPC-reserved genome that must
    be excluded from every stat. Ids live in the 300.x/400.x/500.x space so
    the module-level small-world CLONE_MAP above stays untouched."""
    clone_map = {}
    rows = []
    counter = [300]

    def take(group, n):
        ids = []
        for _ in range(n):
            counter[0] += 1
            gid = "300.%d" % counter[0]
            clone_map[gid] = group
            ids.append(gid)
        return ids

    def add(ids, species, drug):
        rows.extend(_row(g, species, drug, "R" if i % 2 == 0 else "S")
                    for i, g in enumerate(ids))

    # Ec/drug-x: 400 dev genomes, ST131 160 + ST95 100 + ST69 60 + ST10 80 ->
    # n_clones 4, top1 0.4, top3 0.85 -> PASS+CLONE_WARNING
    for group, n in (("Ec_ST131", 160), ("Ec_ST95", 100), ("Ec_ST69", 60),
                     ("Ec_ST10", 80)):
        add(take(group, n), "Escherichia coli", "drug-x")
    # Kp/drug-y: 300 dev genomes across 10 STs -> top3 0.3 -> plain PASS
    for st in ("Kp_ST258", "Kp_ST307", "Kp_ST15", "Kp_ST45", "Kp_ST11",
               "Kp_ST23", "Kp_ST147", "Kp_ST65", "Kp_ST34", "Kp_ST48"):
        add(take(st, 30), "Klebsiella pneumoniae", "drug-y")
    # Kp/drug-x: tiny cell -> CASE_ONLY even though its top3 is 0.75
    for g, st in (("400.1", "Kp_ST258"), ("400.2", "Kp_ST307"),
                  ("400.3", "Kp_ST15"), ("400.4", "Kp_ST45")):
        clone_map[g] = st
        rows.append(_row(g, "Klebsiella pneumoniae", "drug-x",
                         "R" if g in ("400.1", "400.3") else "S"))
    # KPC-reserved Ec genome must not enter any dev-set stat
    clone_map["500.1"] = "Ec_ST131"
    rows.append(_row("500.1", "Escherichia coli", "drug-x", "R",
                     "KPC_reserved_pending_Ambler_mapping"))
    return _labels(rows), clone_map


LABELS, WORLD_CLONE_MAP = _build_world()


# ------------------------------------------------------- cell_clone_stats

def test_cell_clone_stats_counts_and_shares():
    genomes = {"100.1", "100.2", "100.3", "100.4", "100.5", "100.6", "100.7"}
    stats = m19.cell_clone_stats(genomes, CLONE_MAP)
    assert stats["n_clones"] == 3  # ST131, ST95, ST69
    assert stats["top1_st"] == round(4 / 7, 4)
    assert stats["top3_st"] == 1.0  # three groups cover the whole set
    assert stats["n_unmapped"] == 0


def test_cell_clone_stats_unmapped_is_own_group():
    genomes = {"100.1", "700.1"}
    stats = m19.cell_clone_stats(genomes, CLONE_MAP)
    assert stats["n_clones"] == 2
    assert stats["top1_st"] == 0.5
    assert stats["n_unmapped"] == 1


def test_cell_clone_stats_empty():
    stats = m19.cell_clone_stats(set(), CLONE_MAP)
    assert stats == {"n_clones": 0, "top1_st": 0.0, "top3_st": 0.0,
                     "n_unmapped": 0}


# ---------------------------------------------------------------- verdict

def test_g1_verdict_thresholds():
    assert m19.g1_verdict(300, 30, 30, 0.49) == "PASS"
    assert m19.g1_verdict(300, 30, 30, 0.50) == "PASS+CLONE_WARNING"  # >= bar
    assert m19.g1_verdict(299, 30, 30, 0.90) == "CASE_ONLY"
    assert m19.g1_verdict(300, 29, 30, 0.90) == "CASE_ONLY"
    assert m19.g1_verdict(300, 30, 29, 0.90) == "CASE_ONLY"


# ----------------------------------------------------------------- attach

def _g1_frame():
    return pd.DataFrame([
        {"species": "Escherichia coli", "drug": "drug-x", "n_genomes": 400,
         "n_development": 400, "n_R": 200, "n_S": 200, "n_reserved": 1,
         "verdict": "COUNT_PASS_PENDING_CLONE_QC"},
        {"species": "Klebsiella pneumoniae", "drug": "drug-y", "n_genomes": 300,
         "n_development": 300, "n_R": 150, "n_S": 150, "n_reserved": 0,
         "verdict": "COUNT_PASS_PENDING_CLONE_QC"},
        {"species": "Klebsiella pneumoniae", "drug": "drug-x", "n_genomes": 4,
         "n_development": 4, "n_R": 2, "n_S": 2, "n_reserved": 0,
         "verdict": "CASE_ONLY"},
    ], dtype=str)


def test_attach_g1_columns_and_verdicts():
    out = m19.attach_g1(_g1_frame(), LABELS, WORLD_CLONE_MAP)
    assert list(out.columns) == ["species", "drug", "n_genomes", "n_development",
                                 "n_R", "n_S", "n_reserved", "verdict",
                                 "n_clones", "top1_st", "top3_st"]
    ec, kp_clean, kp_case = out.to_dict("records")
    # Ec cell: ST131 160, ST95 100, ST10 80, ST69 60 -> top1 0.4, top3 0.85
    assert ec["n_clones"] == 4
    assert ec["top1_st"] == 0.4
    assert ec["top3_st"] == 0.85
    assert ec["verdict"] == "PASS+CLONE_WARNING"
    # Kp cell: ten distinct STs, top3 = 90/300 = 0.3 -> plain PASS
    assert kp_clean["n_clones"] == 10
    assert kp_clean["top3_st"] == 0.3
    assert kp_clean["verdict"] == "PASS"
    # tiny Kp cell: top3 0.75 but counts fail -> CASE_ONLY, no warning tag
    assert kp_case["top3_st"] == 0.75
    assert kp_case["verdict"] == "CASE_ONLY"


def test_attach_g1_caliber_mismatch_aborts():
    bad = _g1_frame()
    bad.loc[0, "n_development"] = "401"  # actual dev set has 400
    with pytest.raises(SystemExit):
        m19.attach_g1(bad, LABELS, WORLD_CLONE_MAP)


def test_attach_g15_columns_and_caliber():
    g15 = pd.DataFrame([{"class": "quinolone", "drug": "drug-x",
                         "species": "Escherichia coli", "n_pheno_R": 200,
                         "n_pheno_S": 200, "n_pheno_with_point_R": 200,
                         "n_pheno_with_point_S": 200, "n_mutation_genome_pairs": 4,
                         "top_mutation": "gyrA_S83L", "top_carrier_R": 200,
                         "top_carrier_S": 200, "top_phi": "0.5",
                         "gyrA_cooccur_top": "1.0"}], dtype=str)
    out = m19.attach_g15(g15, LABELS, WORLD_CLONE_MAP)
    rec = out.to_dict("records")[0]
    assert rec["n_clones"] == 4
    assert rec["top1_st"] == 0.4
    assert rec["top3_st"] == 0.85
    assert "verdict" not in rec  # G1.5 keeps its own columns, clone stats only
