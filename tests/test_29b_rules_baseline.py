"""Pure-logic tests for scripts/29b_rules_baseline.py (no torch; stdlib only)."""

from __future__ import annotations

import importlib.util
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
SCRIPTS = REPO / "scripts"


def _load(name: str, filename: str):
    spec = importlib.util.spec_from_file_location(name, SCRIPTS / filename)
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


m29b = _load("rules_baseline_29b", "29b_rules_baseline.py")


def test_amrfinder_subclass_tokens():
    assert m29b.amrfinder_subclass_drugs("BETA-LACTAM", sens1=False) == {"ampicillin"}
    assert m29b.amrfinder_subclass_drugs("BETA-LACTAM", sens1=True) == {
        "ampicillin", "piperacillin/tazobactam"}
    assert m29b.amrfinder_subclass_drugs("CARBAPENEM", sens1=False) == {
        "ertapenem", "imipenem", "meropenem"}
    combo = "AMOXICILLIN-CLAVULANIC_ACID/PIPERACILLIN-TAZOBACTAM/TICARCILLIN-CLAVULANIC_ACID"
    assert m29b.amrfinder_subclass_drugs(combo, sens1=False) == {
        "ampicillin", "piperacillin/tazobactam"}
    assert m29b.amrfinder_subclass_drugs("CEFIDEROCOL", sens1=False) == set()
    assert m29b.amrfinder_subclass_drugs("CEFTAZIDIME-AVIBACTAM", sens1=False) == {
        "ceftazidime", "ceftazidime/avibactam"}
    assert m29b.amrfinder_subclass_drugs("AZTREONAM/CEFIDEROCOL/CEPHALOSPORIN",
                                         sens1=False) == (
        {"aztreonam", "cefotaxime", "ceftazidime", "ceftriaxone"})


def test_rgi_class_map_and_sens1():
    row = {"drug_class": "monobactam; carbapenem; cephalosporin; penicillin beta-lactam",
           "antibiotic": ""}
    got = m29b.rgi_row_drugs(row, sens1=False)
    assert got == {"aztreonam", "ertapenem", "imipenem", "meropenem",
                   "cefotaxime", "ceftazidime", "ceftriaxone", "ampicillin"}
    sens = m29b.rgi_row_drugs(row, sens1=True)
    assert "piperacillin/tazobactam" in sens
    assert m29b.rgi_row_drugs({"drug_class": "", "antibiotic": "meropenem"},
                              sens1=False) == {"meropenem"}
    assert m29b.rgi_row_drugs({"drug_class": "tetracycline antibiotic",
                               "antibiotic": ""}, sens1=False) == set()


def test_mapping_rows_cover_both_tools():
    rows = m29b.mapping_rows()
    tools = {r["tool"] for r in rows}
    assert {"amrfinderplus", "rgi", "both"} <= tools
    terms = {(r["tool"], r["source_term"]) for r in rows}
    assert ("amrfinderplus", "beta-lactam") in terms
    assert ("rgi", "penicillin beta-lactam") in terms
