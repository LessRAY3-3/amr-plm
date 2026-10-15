"""scripts/18_fetch_mlst.py on synthetic fixtures (no network).

Small world: 6 fake genomes across 2 species with typed MLST values (shared and
unique STs), one genome whose mlst field is absent, one whose raw mlst is
unparseable, and one the API has no doc for at all. Covers parse_mlst, the
batched fetch against a mocked API (including resume), and the build step
(clone groups, per-species coverage, top ST, singleton fallback contract).
"""

from __future__ import annotations

import csv
import importlib.util
import json
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
SCRIPTS = REPO / "scripts"


def _load(name: str, filename: str):
    spec = importlib.util.spec_from_file_location(name, SCRIPTS / filename)
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


m18 = _load("mlst18", "18_fetch_mlst.py")

# genome_id -> (species, raw mlst as the API would return it; None = field absent)
WORLD = {
    "100.1": ("Escherichia coli", "MLST.ecoli_achtman_4.11"),
    "100.2": ("Escherichia coli", "MLST.ecoli_achtman_4.11"),
    "100.3": ("Escherichia coli", "MLST.ecoli_achtman_4.131"),
    "100.4": ("Escherichia coli", None),  # mlst field absent
    "200.1": ("Klebsiella pneumoniae", "MLST.klebsiella.258"),
    "200.2": ("Klebsiella pneumoniae", "NOT_A_MLST_VALUE"),  # present but unparseable
}
NO_DOC_ID = "200.3"  # queried, but the API returns no doc for it
ALL_IDS = sorted(list(WORLD) + [NO_DOC_ID], key=m18._gid_key)


def _fake_api(queries: list[str]):
    def api_fn(rql: str) -> dict:
        queries.append(rql)
        ids = rql.split("in(genome_id,(")[1].split("))")[0].split(",")
        docs = []
        for gid in ids:
            if gid not in WORLD:
                continue  # no doc -> not_found
            raw = WORLD[gid][1]
            doc = {"genome_id": gid}
            if raw is not None:
                doc["mlst"] = raw
            docs.append(doc)
        return {"response": {"numFound": len(docs), "docs": docs}}

    return api_fn


# --------------------------------------------------------------- parse_mlst

def test_parse_mlst_standard():
    assert m18.parse_mlst("MLST.ecoli_achtman_4.11") == ("ecoli_achtman_4", "11")
    assert m18.parse_mlst("MLST.klebsiella.258") == ("klebsiella", "258")


def test_parse_mlst_edge_cases():
    assert m18.parse_mlst(None) == (None, None)
    assert m18.parse_mlst("") == (None, None)
    assert m18.parse_mlst("NOT_A_MLST_VALUE") == (None, None)
    assert m18.parse_mlst("MLST.11") == (None, None)  # missing scheme
    # defensive: a list-valued doc takes the first scheme value
    assert m18.parse_mlst(["MLST.ecoli_achtman_4.10", "MLST.other.3"]) == (
        "ecoli_achtman_4",
        "10",
    )
    assert m18.parse_mlst([]) == (None, None)


def test_parse_mlst_real_world_variants():
    # comma-joined multi-scheme flat value: first scheme wins
    assert m18.parse_mlst("MLST.Escherichia_coli_2.43,MLST.Escherichia_coli_1.131") == (
        "Escherichia_coli_2",
        "43",
    )
    assert m18.parse_mlst("258") == (None, "258")  # bare ST number
    assert m18.parse_mlst("ST-354") == (None, "354")
    assert m18.parse_mlst("MLST.klebsiella.-") == (None, None)  # placeholder ST


# ----------------------------------------------------------- species_prefix

def test_species_prefix():
    assert m18.species_prefix("Escherichia coli") == "Ec"
    assert m18.species_prefix("Klebsiella pneumoniae") == "Kp"


# ------------------------------------------------------------------ fetch

def test_fetch_batches_and_cache(tmp_path):
    cache_path = tmp_path / "mlst_cache.json"
    queries: list[str] = []
    cache = m18.fetch_mlst(ALL_IDS, cache_path, api_fn=_fake_api(queries))

    assert len(queries) == 1  # 7 ids fit a single 500-batch
    rql = queries[0]
    assert "select(genome_id,mlst)" in rql
    assert "limit(7)" in rql

    # typed, empty, unparseable, and not_found all land in the cache
    assert cache["100.1"]["st"] == "11"
    assert cache["100.1"]["scheme"] == "ecoli_achtman_4"
    assert cache["100.4"]["status"] == "ok" and cache["100.4"]["st"] is None
    assert cache["100.4"]["mlst"] == ""  # absent field normalised to ""
    assert cache["200.2"]["st"] is None and cache["200.2"]["mlst"] == "NOT_A_MLST_VALUE"
    assert cache[NO_DOC_ID]["status"] == "not_found"

    # resume: a second run issues no queries at all
    queries.clear()
    cache2 = m18.fetch_mlst(ALL_IDS, cache_path, api_fn=_fake_api(queries))
    assert queries == []
    assert cache2 == cache


def test_fetch_resumes_only_missing_ids(tmp_path):
    cache_path = tmp_path / "mlst_cache.json"
    done = ALL_IDS[:5]
    m18.save_cache(
        cache_path,
        {g: {"status": "ok", "mlst": "MLST.s.1", "scheme": "s", "st": "1"} for g in done},
    )
    queries: list[str] = []
    cache = m18.fetch_mlst(ALL_IDS, cache_path, api_fn=_fake_api(queries))
    assert len(queries) == 1
    asked = queries[0].split("in(genome_id,(")[1].split("))")[0].split(",")
    assert sorted(asked) == sorted(set(ALL_IDS) - set(done))
    assert all(g in cache for g in ALL_IDS)


# ------------------------------------------------------------------ build

def _built(tmp_path):
    genome_species = {g: sp for g, (sp, _raw) in WORLD.items()}
    genome_species[NO_DOC_ID] = "Klebsiella pneumoniae"
    queries: list[str] = []
    cache = m18.fetch_mlst(sorted(genome_species, key=m18._gid_key), tmp_path / "c.json",
                           api_fn=_fake_api(queries))
    return m18.build_outputs(genome_species, cache)


def test_build_clone_groups(tmp_path):
    rows, _cov = _built(tmp_path)
    by_id = {r["genome_id"]: r for r in rows}
    assert by_id["100.1"]["mlst"] == "11"
    assert by_id["100.1"]["clone_group"] == "Ec_ST11"
    assert by_id["100.2"]["clone_group"] == "Ec_ST11"  # shared ST -> same group
    assert by_id["100.3"]["clone_group"] == "Ec_ST131"
    assert by_id["200.1"]["clone_group"] == "Kp_ST258"  # species prefix: no Ec/Kp homonym
    for gid in ("100.4", "200.2", NO_DOC_ID):
        assert by_id[gid]["clone_group"] == "SINGLE_" + gid
        assert by_id[gid]["mlst"] == ""
    assert list(by_id) == sorted(by_id, key=m18._gid_key)  # deterministic order


def test_build_coverage(tmp_path):
    rows, cov = _built(tmp_path)
    assert cov["target_genomes"] == 7
    assert cov["n_with_mlst"] == 4
    assert cov["n_empty_mlst"] == 2  # absent field + unparseable raw
    assert cov["n_unparsed_mlst"] == 1
    assert cov["n_not_found"] == 1
    assert cov["coverage_overall"] == round(4 / 7, 4)
    assert cov["per_species"]["Escherichia coli"] == {
        "n": 4,
        "n_with_mlst": 3,
        "coverage": 0.75,
    }
    assert cov["per_species"]["Klebsiella pneumoniae"] == {
        "n": 3,
        "n_with_mlst": 1,
        "coverage": round(1 / 3, 4),
    }
    assert cov["top_st"][0] == {"st": "11", "n": 2, "frac": round(2 / 7, 4)}


def test_build_fallback_contract(tmp_path):
    _rows, cov = _built(tmp_path)
    fb = cov["fallback"]
    assert fb["rule"] == "singleton"
    assert fb["count"] == 3
    assert fb["n_empty_mlst"] == 2
    assert fb["n_not_found"] == 1
    assert "mash" in fb["fallback_plan"]  # documented future enhancement


def test_write_outputs_roundtrip(tmp_path):
    rows, cov = _built(tmp_path)
    csv_path = tmp_path / "genome_clones.csv"
    json_path = tmp_path / "mlst_coverage.json"
    m18.write_outputs(rows, cov, csv_path, json_path)

    with open(csv_path, newline="") as fh:
        reader = csv.DictReader(fh)
        assert reader.fieldnames == ["genome_id", "mlst", "clone_group"]
        written = list(reader)
    assert len(written) == len(rows)
    assert written[0]["genome_id"] == rows[0]["genome_id"]

    on_disk = json.loads(json_path.read_text())
    assert on_disk == cov
    assert on_disk["coverage_target"] == 0.70
