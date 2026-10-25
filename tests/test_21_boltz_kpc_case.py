"""Fixture tests for scripts/21_boltz_kpc_case.py (Boltz-2 KPC case scaffold).

Covers: variants_json application with WT-residue assertions (sub / del / ins),
the script-08 Ambler-D179Y -> sequential-D178Y anchor, KPC-3 rule evaluation
(D179Y-type vs H272Y-only comparator), boltz input yaml rendering (CCD +
SMILES ligands, single affinity binder), job-completion detection and the
summary aggregation (affinity median, WT delta, ipTM median, structure copy).

The script is stdlib-only by design (lazy heavy deps), so no importorskip is
needed for loading it; module is imported via importlib because its name starts
with a digit (same idiom as test_08_ambler_map.py).
"""

from __future__ import annotations

import csv
import importlib.util
import json
import sys
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[1]
SCRIPT = REPO / "scripts" / "21_boltz_kpc_case.py"


def _load_module():
    spec = importlib.util.spec_from_file_location("boltz_kpc_case_21", SCRIPT)
    assert spec and spec.loader
    mod = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = mod  # dataclass resolution needs the module registered
    spec.loader.exec_module(mod)
    return mod


bk = _load_module()

# 280-aa synthetic KPC-2-like reference: sequential 168=L, 169=N, 170=S,
# 178=D (the script-08 anchor), 272=H.
_REF = ["A"] * 280
for _i, _aa in ((168, "L"), (169, "N"), (170, "S"), (178, "D"), (272, "H")):
    _REF[_i - 1] = _aa
REF = "".join(_REF)


def _with_subs(seq: str, subs: dict[int, str]) -> str:
    chars = list(seq)
    for pos, aa in subs.items():
        chars[pos - 1] = aa
    return "".join(chars)


def _write_fasta(path: Path, seqs: dict[str, str]) -> None:
    lines = []
    for name, seq in seqs.items():
        lines.append(f">{name} test")
        lines.extend(seq[i : i + 70] for i in range(0, len(seq), 70))
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def _write_csv(path: Path, fieldnames: list[str], rows: list[dict]) -> None:
    with path.open("w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)


def _variant(vtype: str, pos: int, ref_aa: str, mut_aa: str) -> dict:
    return {"type": vtype, "pos": pos, "ref_aa": ref_aa, "mut_aa": mut_aa, "ambler_position": None}


def _fixture_tree(tmp_path: Path, kpc3_variants: list[dict]) -> tuple[Path, Path, Path]:
    kpc31 = _with_subs(REF, {178: "Y", 272: "Y"})
    kpc12 = _with_subs(REF, {168: "M"})
    kpc3 = bk.apply_variants(REF, kpc3_variants, "KPC-3")
    fasta = tmp_path / "allele_seqs.fa"
    _write_fasta(fasta, {"KPC-2": REF, "KPC-31": kpc31, "KPC-12": kpc12, "KPC-3": kpc3})

    def vj(variants: list[dict]) -> str:
        return json.dumps(variants)

    labels = tmp_path / "bla_variant_labels.csv"
    _write_csv(
        labels,
        ["allele", "gene_family", "reference_allele", "variant_string", "n_variants",
         "variants_json", "seq_length", "source"],
        [
            {"allele": "KPC-2", "gene_family": "KPC", "reference_allele": "KPC-2",
             "variant_string": "", "n_variants": "0", "variants_json": vj([]),
             "seq_length": str(len(REF)), "source": "fixture"},
            {"allele": "KPC-12", "gene_family": "KPC", "reference_allele": "KPC-2",
             "variant_string": "L168M", "n_variants": "1",
             "variants_json": vj([_variant("sub", 168, "L", "M")]),
             "seq_length": str(len(REF)), "source": "fixture"},
            {"allele": "KPC-31", "gene_family": "KPC", "reference_allele": "KPC-2",
             "variant_string": "D178Y;H272Y", "n_variants": "2",
             "variants_json": vj([_variant("sub", 178, "D", "Y"), _variant("sub", 272, "H", "Y")]),
             "seq_length": str(len(REF)), "source": "fixture"},
            {"allele": "KPC-3", "gene_family": "KPC", "reference_allele": "KPC-2",
             "variant_string": "fixture", "n_variants": str(len(kpc3_variants)),
             "variants_json": vj(kpc3_variants), "seq_length": str(len(REF)),
             "source": "fixture"},
        ],
    )
    exclusion = tmp_path / "study_b_d179y_exclusion.csv"
    _write_csv(
        exclusion,
        ["allele", "gene_family", "exclusion_reason", "variants_json"],
        [
            {"allele": "KPC-12", "gene_family": "KPC",
             "exclusion_reason": "omega_loop_sequential_163_182",
             "variants_json": vj([_variant("sub", 168, "L", "M")])},
            {"allele": "KPC-31", "gene_family": "KPC",
             "exclusion_reason": "kpc_d178y_equals_ambler_d179y;omega_loop_sequential_163_182",
             "variants_json": vj([_variant("sub", 178, "D", "Y"), _variant("sub", 272, "H", "Y")])},
        ],
    )
    return exclusion, labels, fasta


# ------------------------------------------------------------------ variants


def test_apply_variants_sub_with_wt_assertion():
    out = bk.apply_variants(REF, [_variant("sub", 178, "D", "Y")], "KPC-X")
    assert out[177] == "Y"
    assert out[:177] == REF[:177] and out[178:] == REF[178:]


def test_apply_variants_wt_assertion_failure():
    with pytest.raises(bk.VariantError, match="WT assertion failed at position 178"):
        bk.apply_variants(REF, [_variant("sub", 178, "A", "Y")], "KPC-X")
    with pytest.raises(bk.VariantError, match="WT assertion failed for deletion"):
        bk.apply_variants(REF, [_variant("del", 168, "XX", "")], "KPC-X")


def test_apply_variants_del_and_ins():
    out = bk.apply_variants(
        REF,
        [_variant("del", 168, "LN", ""), _variant("sub", 170, "S", "P")],
        "KPC-115-like",
    )
    assert len(out) == len(REF) - 2
    assert out[167] == "P"  # S170P shifts left by the 2-aa deletion
    out_ins = bk.apply_variants(REF, [_variant("ins", 0, "", "GG")], "ins-like")
    assert out_ins.startswith("GG") and len(out_ins) == len(REF) + 2
    out_ins2 = bk.apply_variants(REF, [_variant("ins", 168, "", "GG")], "ins-like2")
    assert out_ins2[168:170] == "GG" and len(out_ins2) == len(REF) + 2


def test_carries_sequential_d179y():
    assert bk.carries_sequential_d179y([_variant("sub", 178, "D", "Y")])
    assert not bk.carries_sequential_d179y([_variant("sub", 178, "D", "A")])
    assert not bk.carries_sequential_d179y([_variant("sub", 272, "H", "Y")])


# ------------------------------------------------------------- object build


def test_build_objects_kpc3_rule_d179y_type(tmp_path):
    exclusion, labels, fasta = _fixture_tree(
        tmp_path, [_variant("sub", 178, "D", "Y"), _variant("sub", 272, "H", "Y")]
    )
    objects, report = bk.build_objects(exclusion, labels, fasta)
    roles = {o.allele: o.role for o in objects}
    assert roles == {
        "KPC-2": "wt_reference",
        "KPC-12": "exclusion_panel",
        "KPC-31": "exclusion_panel",
        "KPC-3": "added_d179y",
    }
    assert report["kpc3_rule"] == {"is_d179y_type": True, "added": True, "role": "added_d179y"}
    assert all(report["variants_json_agreement_exclusion_vs_labels"].values())
    assert all(report["fasta_crosscheck"].values())


def test_build_objects_kpc3_h272y_only_comparator(tmp_path):
    exclusion, labels, fasta = _fixture_tree(tmp_path, [_variant("sub", 272, "H", "Y")])
    objects, report = bk.build_objects(exclusion, labels, fasta, include_kpc3_comparator=True)
    roles = {o.allele: o.role for o in objects}
    assert roles["KPC-3"] == "comparator_non_d179y"
    assert report["kpc3_rule"]["is_d179y_type"] is False
    k3 = next(o for o in objects if o.allele == "KPC-3")
    assert k3.sequence[177] == "D" and k3.sequence[271] == "Y"
    assert "H272Y only" in k3.notes


def test_build_objects_kpc3_rule_opt_out(tmp_path):
    exclusion, labels, fasta = _fixture_tree(tmp_path, [_variant("sub", 272, "H", "Y")])
    objects, report = bk.build_objects(exclusion, labels, fasta, include_kpc3_comparator=False)
    assert "KPC-3" not in {o.allele for o in objects}
    assert report["kpc3_rule"] == {"is_d179y_type": False, "added": False}


def test_build_objects_aborts_on_reference_anchor_mismatch(tmp_path):
    exclusion, labels, fasta = _fixture_tree(tmp_path, [_variant("sub", 272, "H", "Y")])
    bad = tmp_path / "bad.fa"
    _write_fasta(bad, {"KPC-2": _with_subs(REF, {178: "A"})})
    with pytest.raises(bk.VariantError, match="expected residue D at sequential position 178"):
        bk.build_objects(exclusion, labels, bad)


# --------------------------------------------------------------------- yaml


def test_render_input_yaml_two_ligands_single_binder():
    text = bk.render_input_yaml(
        REF, ["ceftazidime", "avibactam"], binder="ceftazidime"
    )
    assert "version: 1" in text
    assert "ccd: FYG" in text
    assert f"smiles: '{bk.CEFTAZIDIME_SMILES}'" in text
    assert "binder: B" in text
    assert text.count("- ligand:") == 2
    # single quotes keep SMILES backslashes literal for yaml.safe_load
    assert "\\" in text


def test_render_input_yaml_meropenem():
    text = bk.render_input_yaml(REF, ["meropenem"], binder="meropenem")
    assert "ccd: MEM" in text and "binder: B" in text
    assert "smiles" not in text


def test_render_input_yaml_msa_refs():
    assert "msa: empty" in bk.render_input_yaml(REF, ["meropenem"], "meropenem", msa="empty")
    text = bk.render_input_yaml(REF, ["meropenem"], "meropenem", msa="../msa/deadbeef.a3m")
    assert "msa: '../msa/deadbeef.a3m'" in text


def test_merge_colabfold_a3m_drops_query_duplicates():
    uniref = ">101\nQUERY\n>UniRef90_A hitA\nQUERY-A\n"
    env = ">101\nQUERY\n>112 envhit\nQUERY-B\n"
    merged = bk.merge_colabfold_a3m(uniref, env, "QUERY")
    assert merged.startswith(">query\nQUERY\n")
    headers = [line for line in merged.splitlines() if line.startswith(">")]
    assert headers == [">query", ">UniRef90_A hitA", ">112 envhit"]
    # lowercase insertions preserved
    merged2 = bk.merge_colabfold_a3m(">101\nQUERY\n", ">101\nQUERY\n>1 x\nQa-BERY\n", "QUERY")
    assert "Qa-BERY" in merged2


# ---------------------------------------------------------------- aggregation


def _fake_predictions(out: Path, jid: str, affinity: float, iptms: list[float]) -> None:
    pred = out / "runs" / jid / f"boltz_results_{jid}" / "predictions" / jid
    pred.mkdir(parents=True, exist_ok=True)
    (pred / f"affinity_{jid}.json").write_text(
        json.dumps(
            {
                "affinity_pred_value": affinity,
                "affinity_probability_binary": 0.5,
                "binder_chain": "B",
            }
        ),
        encoding="utf-8",
    )
    for rank, iptm in enumerate(iptms):
        (pred / f"confidence_{jid}_model_{rank}.json").write_text(
            json.dumps({"iptm": iptm, "confidence_score": iptm - 0.05}),
            encoding="utf-8",
        )
    (pred / f"{jid}_model_0.cif").write_text("data_test\n", encoding="utf-8")


def test_job_is_complete(tmp_path):
    jid = "KPC-2__mero"
    assert not bk.job_is_complete(tmp_path, jid)
    _fake_predictions(tmp_path, jid, affinity=2.0, iptms=[0.5])
    assert bk.job_is_complete(tmp_path, jid)


def test_write_summary(tmp_path):
    jobs = [
        {"job_id": "KPC-2__mero", "allele": "KPC-2", "ligand_set": "mero",
         "ligands": ["meropenem"], "binder": "meropenem", "yaml": "x", "role": "wt_reference"},
        {"job_id": "KPC-31__mero", "allele": "KPC-31", "ligand_set": "mero",
         "ligands": ["meropenem"], "binder": "meropenem", "yaml": "x", "role": "exclusion_panel"},
        {"job_id": "KPC-12__mero", "allele": "KPC-12", "ligand_set": "mero",
         "ligands": ["meropenem"], "binder": "meropenem", "yaml": "x", "role": "exclusion_panel"},
    ]
    (tmp_path / "inputs").mkdir()
    (tmp_path / "inputs" / "index.json").write_text(json.dumps(jobs), encoding="utf-8")
    _fake_predictions(tmp_path, "KPC-2__mero", affinity=2.5, iptms=[0.7, 0.8, 0.9])
    _fake_predictions(tmp_path, "KPC-31__mero", affinity=1.5, iptms=[0.5, 0.6, 0.7])
    # KPC-12 has no outputs -> reported as failure, not a summary row

    # samples=5 is the --samples config; n_samples must report the 3 confidence
    # files actually on disk (a samples=3 fixture could not tell the two apart)
    report = bk.write_summary(tmp_path, samples=5)
    assert report["n_ok"] == 2
    assert list(report["failures"]) == ["KPC-12__mero"]
    assert report["wt_affinity_by_set"]["mero"] == 2.5

    rows = list(csv.DictReader((tmp_path / "summary.csv").open(encoding="utf-8")))
    assert [r["allele"] for r in rows] == ["KPC-2", "KPC-31"]
    wt, mut = rows
    assert wt["affinity_median"] == "2.5" and wt["affinity_wt_delta"] == "0.0"
    assert wt["iptm_median"] == "0.8" and wt["n_samples"] == "3"
    assert mut["affinity_median"] == "1.5" and mut["affinity_wt_delta"] == "-1.0"
    assert mut["iptm_median"] == "0.6"
    assert wt["ood_note"] == bk.OOD_NOTE and "covalent" in wt["ood_note"]

    copied = sorted(p.name for p in (tmp_path / "structures").iterdir())
    assert copied == [
        "KPC-2__mero_model_0.cif",
        "KPC-31__mero_model_0.cif",
    ]


def test_write_summary_iptm_median_even_sample_count(tmp_path):
    jobs = [
        {"job_id": "KPC-2__mero", "allele": "KPC-2", "ligand_set": "mero",
         "ligands": ["meropenem"], "binder": "meropenem", "yaml": "x",
         "role": "wt_reference"},
    ]
    (tmp_path / "inputs").mkdir()
    (tmp_path / "inputs" / "index.json").write_text(json.dumps(jobs), encoding="utf-8")
    _fake_predictions(tmp_path, "KPC-2__mero", affinity=3.0, iptms=[0.4, 0.6, 0.8, 1.0])
    report = bk.write_summary(tmp_path, samples=5)
    assert report["n_ok"] == 1
    rows = list(csv.DictReader((tmp_path / "summary.csv").open(encoding="utf-8")))
    # even sample count: the median averages the two middle values (0.6, 0.8)
    assert rows[0]["iptm_median"] == "0.7"
    assert rows[0]["n_samples"] == "4"


def test_ligand_registry_provenance_is_explicit():
    caz = bk.LIGAND_REGISTRY["ceftazidime"]
    assert caz["mode"] == "smiles" and caz["source"] == "pubchem_pug"
    assert caz["provenance"]["cid"] == 5481173
    assert "ACYLATED" in caz["provenance"]["why_not_ccd"]
    for name in ("avibactam", "meropenem"):
        spec = bk.LIGAND_REGISTRY[name]
        assert spec["mode"] == "ccd" and spec["source"] == "boltz_ccd_library"
        assert spec["provenance"]["pubchem_inchikey"]
