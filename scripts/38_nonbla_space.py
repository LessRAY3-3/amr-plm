#!/usr/bin/env python3
"""H2 generalization: build the NON-beta-lactam feature space, labels and the
feasibility matrix for the rescue-law test outside the bla circle.

Why this script exists at all
-----------------------------
``scripts/05_amrfinder_call.py`` keeps only ``bla*`` symbols and point
mutations, so ``data/processed/audit_v3/gene_inventory.csv`` (102,625 rows) is
structurally incapable of seeing aac/aph/ant/aadA, sul, dfr or qnr. The frozen
``labels_genome_drug.csv`` is likewise restricted to the 11 beta-lactam drugs of
``scripts/14_build_labels.py:G1_DRUGS``. Everything needed to leave the bla
circle therefore has to be rebuilt from the two sources that were never
thinned: the raw per-genome AMRFinder reports (re-parsed by
``scripts/37_nonbla_amr_calls.py``) and the untouched BVBRC AST snapshot
(``data/processed/bvbrc_ast_raw.csv``, 117 drugs). ``audit_v3/`` is never
written to; every product of this script lands in a new directory.

Fail-closed cross-check (runs before anything is written)
--------------------------------------------------------
The re-parse must reproduce the frozen bla/point inventory exactly:
row counts per call_kind, the ``sequence_id`` set of every call_kind and the
``feature_eligible`` flag per matched sequence_id. Any drift aborts, because the
whole non-bla space rests on the claim that re-parsing the reports reproduces
the pipeline that produced the audit.

Space -> family analogy (declared, not assumed)
----------------------------------------------
* bla space: family = AMRFinder ``Element symbol`` (blaTEM / blaSHV / blaCTX-M),
  allele = the same symbol's ``Element name``; one gene family per drug class.
* non-bla space: family = ``Element symbol`` as well (sul1 / sul2 / dfrA14 /
  aac(6')-Ib-cr5 ...). ``Class`` is the drug class (SULFONAMIDE, TRIMETHOPRIM,
  ...), so the drug-class keyword set of a row defines its *space*; rows whose
  class names more than one keyword (e.g. AMINOGLYCOSIDE/QUINOLONE) belong to
  both spaces and are recorded in ``domains`` as a two-element list.
* Novelty therefore means "an unseen enzyme symbol inside the drug's own
  space", the direct analogue of an unseen bla family. The differences that are
  NOT analogous (no allelic variant catalogue, no DMS deep-mutational data, no
  promoter/point mechanism for SXT) are reported in the md.

Outputs (``--out-dir``, default ``results/rescue_law_generalization``):
  gene_inventory_nonbla.csv        locus-level, 14号 column vocabulary + class,
                                   domains, family(=symbol), feature_eligible
  labels_<space>_genome_drug.csv   one table per space, 14号/15号 schema,
                                   families = in-space symbol set
  feasibility_matrix.csv           arm-level feasibility for every held symbol
                                   x drug x species (TEST pure carriers vs
                                   TRAIN everything else in the space)
  cross_check.json                 bla/point reproduction counts + verdict
  provenance_38.json               inputs + sha256 + rules

Usage (repo root): .venv/bin/python scripts/38_nonbla_space.py
  pure logic only:  .venv/bin/python scripts/38_nonbla_space.py --self-check
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import pandas as pd

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "scripts"))

from amr_contract import (  # noqa: E402
    classify_source,
    collection_year,
    normalize_drug,
    sha256_file,
)

DEFAULT_CALLS = REPO / "results/rescue_law_generalization/work/nonbla_calls.tsv.gz"
DEFAULT_AST = REPO / "data/processed/bvbrc_ast_raw.csv"
DEFAULT_AUDIT_INVENTORY = REPO / "data/processed/audit_v3/gene_inventory.csv"
DEFAULT_OUT_DIR = REPO / "results/rescue_law_generalization"
SPECIES = ("Escherichia coli", "Klebsiella pneumoniae")

# Drug-class keyword -> space name. A row's space set is every keyword that
# appears in its (possibly multi-drug) AMRFinder Class string.
SPACE_KEYWORDS = {
    "SULFONAMIDE": "sul",
    "TRIMETHOPRIM": "dfr",
    "AMINOGLYCOSIDE": "amg",
    "QUINOLONE": "fq",
    "PHENICOL": "cml",
    "TETRACYCLINE": "tet",
    "FOSFOMYCIN": "fos",
    "FOSMIDOMYCIN": "fos",
    "MACROLIDE": "mac",
    "NITROFURAN": "nit",
    "RIFAMYCIN": "rif",
    "COLISTIN": "col",
    "BLEOMYCIN": "ble",
    "MULTIDRUG": "mdr",
}
# space -> AST drugs that this space's mechanism can explain
SPACE_DRUGS = {
    "sul_dfr": ["trimethoprim/sulfamethoxazole", "trimethoprim", "sulfamethoxazole"],
    "amg": ["gentamicin", "amikacin", "tobramycin"],
    "fq": ["ciprofloxacin", "levofloxacin", "nalidixic acid"],
}
# space -> member keyword sets (a genome's in-space symbols come from rows whose
# space set intersects the member keywords)
SPACE_MEMBERS = {
    "sul_dfr": {"sul", "dfr"},
    "amg": {"amg"},
    "fq": {"fq"},
}
# AST drug alias normalisation for the non-bla space only; the bla space keeps
# 14号 semantics untouched. Deliberately conservative: "sulfa",
# "trimethoprim/sulfobactam" and other vague combos are NOT folded in.
DRUG_ALIASES = {"sulfamethoxazole/trimethoprim": "trimethoprim/sulfamethoxazole"}
# 14号 SIR handling, unchanged
SIR_MAP = {"resistant": "R", "susceptible": "S", "intermediate": "I",
           "r": "R", "s": "S", "i": "I"}
MIN_ARM_TEST_ROWS = 10
MIN_ARM_TEST_CLASS = 2
LABEL_COLUMNS = ["genome_id", "species", "drug", "sir", "collection_year", "families",
                 "holdout_reason", "n_records", "n_resolved", "testing_standards"]


def row_spaces(clazz: str) -> list[str]:
    """AMRFinder Class string -> sorted space keywords it names."""
    upper = str(clazz).upper()
    return sorted({space for key, space in SPACE_KEYWORDS.items() if key in upper})


def fold_drug(raw: str) -> str:
    return DRUG_ALIASES.get(normalize_drug(raw), normalize_drug(raw))


def in_space(spaces: list[str], members: set[str]) -> bool:
    return bool(set(spaces) & members)


def resolve_sir(row: dict) -> str | None:
    """14号 reported-SIR path only: MIC rows stay unresolved (no breakpoints)."""
    raw = str(row.get("sir", "")).strip().lower()
    if raw in SIR_MAP:
        return SIR_MAP[raw]
    return None


def build_inventory(calls: pd.DataFrame) -> pd.DataFrame:
    """Locus table in the 14号 column vocabulary, family = Element symbol."""
    inv = calls[calls.call_kind.ne("bla_promoter_point")].copy()
    inv = inv[inv.call_kind.isin(["acquired_amr_protein", "chromosomal_point"])]
    inv["domains"] = [";".join(row_spaces(c)) for c in inv["class"]]
    inv["family"] = inv.gene_symbol
    inv["point_mutation"] = inv.call_kind.eq("chromosomal_point").astype(int)
    inv["feature_eligible"] = inv.feature_eligible.astype(str).str.lower().eq("true")
    keep = ["genome_id", "species", "contig", "start", "stop", "gene_symbol",
            "allele_name", "element_type", "element_subtype", "class", "subclass",
            "identity", "coverage", "point_mutation", "method", "sequence_id",
            "call_kind", "family", "domains", "feature_eligible", "target_length"]
    inv = inv.rename(columns={"element_name": "allele_name",
                              "closest_reference_accession": "closest_reference"})
    if "element_type" not in inv:
        inv["element_type"] = "AMR"
    out = inv[[c for c in keep if c in inv.columns]].copy()
    return out.sort_values(["genome_id", "sequence_id"], kind="stable").reset_index(drop=True)


def space_symbols(inventory: pd.DataFrame, space: str) -> pd.DataFrame:
    """feature-eligible in-space rows: one genome x symbol occurrence table.

    Works on both the built inventory and a raw locus frame: the space of a row
    is derived from its AMRFinder ``Class`` string, never from a pre-baked
    column, so nothing depends on build_inventory having run first.
    """
    members = SPACE_MEMBERS[space]
    mask = (inventory.call_kind.eq("acquired_amr_protein")
            & inventory.feature_eligible.astype(str).str.lower().eq("true")
            & inventory["class"].map(lambda c: in_space(row_spaces(c), members)))
    return inventory[mask][["genome_id", "gene_symbol", "class", "sequence_id"]]


def genome_symbol_sets(inventory: pd.DataFrame, space: str) -> dict[str, frozenset[str]]:
    syms = space_symbols(inventory, space)
    out: dict[str, set[str]] = {}
    for gid, sym in zip(syms.genome_id, syms.gene_symbol, strict=True):
        out.setdefault(str(gid), set()).add(str(sym))
    return {g: frozenset(s) for g, s in out.items()}


def build_labels(ast: pd.DataFrame, symbol_sets: dict[str, frozenset[str]],
                 space: str) -> tuple[pd.DataFrame, pd.DataFrame, dict]:
    """Genome x drug labels for one space, under the 14号 rules."""
    drugs = set(SPACE_DRUGS[space])
    a = ast[ast.species.isin(SPECIES)].copy().reset_index(drop=True)
    a["drug"] = a.drug.map(fold_drug)
    a = a[a.drug.isin(drugs)]
    records = a.to_dict("records")
    a["source_status"] = [classify_source(r) for r in records]
    resolved = [(resolve_sir(r) if s == "confirmed_laboratory" else None, s)
                for r, s in zip(records, a.source_status, strict=True)]
    a["resolved_label"] = [v[0] or "" for v in resolved]
    a["parsed_year"] = [collection_year(r) for r in records]
    meta: dict[str, dict] = {}
    for genome, g in a.groupby("genome_id", sort=True):
        if g.species.nunique() != 1:
            raise ValueError(f"inconsistent species: {genome}")
        years = set(g.parsed_year) - {""}
        meta[genome] = {"species": g.species.iloc[0],
                        "collection_year": next(iter(years)) if len(years) == 1 else ""}
    rows = []
    audit = []
    for (genome, drug), g in a[a.source_status.eq("confirmed_laboratory")].groupby(
            ["genome_id", "drug"], sort=True):
        labels = {x for x in g.resolved_label if x}
        n_resolved = int(g.resolved_label.ne("").sum())
        reason = ("conflict" if len(labels) > 1 else
                  "unresolved" if not labels else
                  "intermediate" if labels == {"I"} else "accepted")
        audit.append({"genome_id": genome, "drug": drug, "reason": reason})
        if reason != "accepted":
            continue
        sir = next(iter(labels))
        if sir not in ("S", "R"):
            continue
        rows.append({"genome_id": genome, "species": meta[genome]["species"],
                     "drug": drug, "sir": sir,
                     "collection_year": meta[genome]["collection_year"],
                     "families": ";".join(sorted(symbol_sets.get(genome, ()))),
                     "holdout_reason": "", "n_records": int(len(g)),
                     "n_resolved": n_resolved,
                     "testing_standards": ";".join(sorted(set(g.testing_standard) - {""}))})
    labels_df = pd.DataFrame(rows, columns=LABEL_COLUMNS)
    audit_df = pd.DataFrame(audit).drop_duplicates(["genome_id", "drug"])
    stats = {"space": space, "drugs": sorted(drugs), "ast_rows_in_drugs": int(len(a)),
             "confirmed_rows": int(a.source_status.eq("confirmed_laboratory").sum()),
             "label_rows": int(len(labels_df)),
             "label_genomes": int(labels_df.genome_id.nunique()) if len(labels_df) else 0,
             "group_outcomes": audit_df.reason.value_counts().to_dict()
             if len(audit_df) else {},
             "genomes_with_inspace_symbols": int(len(symbol_sets))}
    return labels_df, audit_df, stats


def arm_row(labels: pd.DataFrame, symbol_sets: dict[str, frozenset[str]], space: str,
            held: str, min_test_rows: int = MIN_ARM_TEST_ROWS) -> list[dict]:
    """Feasibility of holding out one symbol against everything else in-space.

    TEST genomes = in-space symbol set == {held} (pure carriers, the 32号
    criterion); TRAIN genomes = a nonempty subset of in-space symbols minus
    ``held``. Counts are per drug x species label rows, exactly the cell the 21号
    protocol would score.
    """
    train_genomes = {g for g, s in symbol_sets.items() if s and held not in s}
    test_genomes = {g for g, s in symbol_sets.items() if s == frozenset({held})}
    out = []
    for drug in SPACE_DRUGS[space]:
        for species in SPECIES:
            te = labels[labels.drug.eq(drug) & labels.species.eq(species)
                        & labels.genome_id.isin(test_genomes)]
            tr = labels[labels.drug.eq(drug) & labels.species.eq(species)
                        & labels.genome_id.isin(train_genomes)]
            te_r = int(te.sir.eq("R").sum())
            te_s = int(te.sir.eq("S").sum())
            tr_r = int(tr.sir.eq("R").sum())
            tr_s = int(tr.sir.eq("S").sum())
            ok = (len(te) >= min_test_rows and min(te_r, te_s) >= MIN_ARM_TEST_CLASS
                  and len(tr) >= 10 and min(tr_r, tr_s) >= MIN_ARM_TEST_CLASS)
            out.append({"space": space, "holdout_symbol": held, "drug": drug,
                        "species": species, "n_test": int(len(te)), "n_test_R": te_r,
                        "n_test_S": te_s, "n_train": int(len(tr)), "n_train_R": tr_r,
                        "n_train_S": tr_s, "n_test_genomes": len(test_genomes),
                        "n_train_genomes": len(train_genomes),
                        "cell_feasible": bool(ok)})
    return out


def cross_check(calls: pd.DataFrame, audit: pd.DataFrame) -> dict:
    """Re-parse must reproduce the frozen bla/point inventory, row for row."""
    res: dict = {"ok": True, "checks": {}}
    audit_kinds = audit.call_kind.value_counts().to_dict()
    calls_kinds = calls[calls.call_kind.isin(["bla_protein", "bla_promoter_point",
                                              "chromosomal_point"])]
    parsed_kinds = calls_kinds.call_kind.value_counts().to_dict()
    res["checks"]["audit_row_counts"] = audit_kinds
    res["checks"]["reparse_row_counts"] = parsed_kinds
    for kind, n in audit_kinds.items():
        got = int(parsed_kinds.get(kind, 0))
        res["checks"][f"rows_{kind}"] = {"audit": int(n), "reparse": got,
                                         "ok": got == int(n)}
        res["ok"] = res["ok"] and got == int(n)
    for kind in ("bla_protein", "chromosomal_point", "bla_promoter_point"):
        a_ids = set(audit.loc[audit.call_kind.eq(kind), "sequence_id"])
        p_ids = set(calls_kinds.loc[calls_kinds.call_kind.eq(kind), "sequence_id"])
        same = a_ids == p_ids
        res["checks"][f"sequence_ids_{kind}"] = {
            "n_audit": len(a_ids), "n_reparse": len(p_ids),
            "audit_only": len(a_ids - p_ids), "reparse_only": len(p_ids - a_ids),
            "ok": same}
        res["ok"] = res["ok"] and same
    merged = audit[["sequence_id", "call_kind", "feature_eligible"]].merge(
        calls_kinds[["sequence_id", "feature_eligible"]],
        on="sequence_id", suffixes=("_audit", "_reparse"), how="inner")
    elig_a = merged.feature_eligible_audit.astype(str).str.lower()
    elig_p = merged.feature_eligible_reparse.astype(str).str.lower()
    mism = int((elig_a != elig_p).sum())
    res["checks"]["feature_eligible"] = {"n_matched_rows": int(len(merged)),
                                         "n_mismatch": mism, "ok": mism == 0}
    res["ok"] = res["ok"] and mism == 0
    return res


def self_check() -> int:
    """Pure-logic assertions on synthetic frames; reads no repository artifact."""
    assert row_spaces("SULFONAMIDE") == ["sul"]
    assert row_spaces("TRIMETHOPRIM") == ["dfr"]
    assert row_spaces("AMINOGLYCOSIDE/QUINOLONE") == ["amg", "fq"]
    assert row_spaces("NITROFURAN/PHENICOL/QUINOLONE/TETRACYCLINE") == ["cml", "fq", "nit", "tet"]
    assert row_spaces("BETA-LACTAM") == []
    assert row_spaces("MULTIDRUG") == ["mdr"]
    assert in_space(["amg", "fq"], {"amg"}) and not in_space(["fq"], {"amg"})
    assert fold_drug("Sulfamethoxazole/Trimethoprim") == "trimethoprim/sulfamethoxazole"
    # normalize_drug turns hyphens into slashes (14号 behaviour, kept untouched);
    # vague combination names are deliberately NOT folded into the canonical SXT.
    assert fold_drug("co-trimoxazole") == "co/trimoxazole"
    assert resolve_sir({"sir": "Resistant"}) == "R"
    assert resolve_sir({"sir": "susceptible"}) == "S"
    assert resolve_sir({"sir": "intermediate"}) == "I"
    assert resolve_sir({"sir": "nonsusceptible"}) is None

    inv = pd.DataFrame({
        "genome_id": ["g1", "g1", "g2", "g3", "g4", "g4", "g4", "g5"],
        "call_kind": ["acquired_amr_protein"] * 6 + ["chromosomal_point",
                                                     "acquired_amr_protein"],
        "class": ["SULFONAMIDE", "TRIMETHOPRIM", "SULFONAMIDE", "TRIMETHOPRIM",
                  "AMINOGLYCOSIDE/QUINOLONE", "QUINOLONE", "QUINOLONE", "SULFONAMIDE"],
        "gene_symbol": ["sul1", "dfrA14", "sul2", "dfrA1", "aac(6')-Ib-cr5", "qnrS1",
                        "gyrA_S83L", "sul3"],
        "sequence_id": ["s1", "s2", "s3", "s4", "s5", "s6", "s7", "s8"],
        "feature_eligible": ["true"] * 7 + ["false"],
    })
    syms = genome_symbol_sets(inv, "sul_dfr")
    # gyrA_S83L (chromosomal point) never enters a space; sul3 is ineligible
    assert syms == {"g1": frozenset({"sul1", "dfrA14"}), "g2": frozenset({"sul2"}),
                    "g3": frozenset({"dfrA1"})}, syms
    assert genome_symbol_sets(inv, "fq") == {
        "g4": frozenset({"aac(6')-Ib-cr5", "qnrS1"})}
    assert genome_symbol_sets(inv, "amg") == {"g4": frozenset({"aac(6')-Ib-cr5"})}

    labels = pd.DataFrame({
        "genome_id": ["g2", "g3", "g2", "g3"],
        "species": ["Klebsiella pneumoniae", "Klebsiella pneumoniae",
                    "Escherichia coli", "Escherichia coli"],
        "drug": ["trimethoprim/sulfamethoxazole"] * 4,
        "sir": ["R", "R", "S", "S"],
    })
    rows = arm_row(labels, syms, "sul_dfr", "sul2")
    kept = [r for r in rows if r["drug"] == "trimethoprim/sulfamethoxazole"]
    kp = next(r for r in kept if r["species"] == "Klebsiella pneumoniae")
    # holdout sul2: g2 is the pure carrier (test), g3 (dfrA1) trains
    assert kp["n_test"] == 1 and kp["n_test_R"] == 1 and kp["n_train"] == 1, kp
    assert kp["cell_feasible"] is False  # far below the reportable floors
    ec = next(r for r in kept if r["species"] == "Escherichia coli")
    assert ec["n_test"] == 1 and ec["n_test_S"] == 1 and ec["n_train"] == 1, ec
    other = [r for r in rows if r["drug"] == "sulfamethoxazole"]
    assert len(other) == len(SPECIES) and all(r["n_test"] == 0 for r in other)

    calls = pd.DataFrame({
        "sequence_id": ["a|1|2|3|blaTEM-1", "b|1|2|3|gyrA_S83L"],
        "call_kind": ["bla_protein", "chromosomal_point"],
        "feature_eligible": ["true", "false"],
    })
    audit = pd.DataFrame({
        "sequence_id": ["a|1|2|3|blaTEM-1", "b|1|2|3|gyrA_S83L"],
        "call_kind": ["bla_protein", "chromosomal_point"],
        "feature_eligible": ["True", "False"],
    })
    chk = cross_check(calls, audit)
    assert chk["ok"], chk
    broken = audit.copy()
    broken.loc[0, "feature_eligible"] = "False"
    assert not cross_check(calls, broken)["ok"]
    missing = audit.drop(index=1)
    assert not cross_check(calls, missing)["ok"]
    print("SELF-CHECK OK")
    return 0


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--calls", type=Path, default=DEFAULT_CALLS)
    ap.add_argument("--ast", type=Path, default=DEFAULT_AST)
    ap.add_argument("--audit-inventory", type=Path, default=DEFAULT_AUDIT_INVENTORY)
    ap.add_argument("--out-dir", type=Path, default=DEFAULT_OUT_DIR)
    ap.add_argument("--spaces", default=",".join(SPACE_DRUGS))
    ap.add_argument("--min-holdout-genomes", type=int, default=20,
                    help="drop held symbols carried by fewer pure genomes")
    ap.add_argument("--self-check", action="store_true",
                    help="pure-logic self-test; reads no repository artifact")
    args = ap.parse_args(argv)
    if args.self_check:
        return self_check()

    calls = pd.read_csv(args.calls, sep="\t", dtype=str, keep_default_na=False)
    audit = pd.read_csv(args.audit_inventory, dtype=str, keep_default_na=False)
    chk = cross_check(calls, audit)
    if not chk["ok"]:
        raise SystemExit("re-parse does not reproduce the frozen bla/point inventory: "
                         + json.dumps(chk["checks"], indent=2))
    print("[38] cross-check OK: re-parse reproduces audit_v3 bla/point rows")

    ast = pd.read_csv(args.ast, dtype=str, keep_default_na=False)
    species_col = "species" if "species" in ast else "genome_name"
    ast = ast.rename(columns={species_col: "species"})
    # species is per-genome metadata on the AST side; the report TSV carries none
    sp_map = dict(zip(ast.genome_id, ast.species, strict=False))
    audit_sp = audit.drop_duplicates("genome_id").set_index("genome_id").species.to_dict()
    sp_map.update(audit_sp)
    calls["species"] = calls.genome_id.map(sp_map).fillna("")
    inv = build_inventory(calls)

    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    inv_path = out_dir / "gene_inventory_nonbla.csv"
    inv.drop(columns=["closest_reference"], errors="ignore").to_csv(inv_path, index=False)

    matrix: list[dict] = []
    label_stats: dict[str, dict] = {}
    for space in args.spaces.split(","):
        syms = genome_symbol_sets(inv, space)
        pure_counts = pd.Series([sorted(s)[0] for s in syms.values() if len(s) == 1])
        labels, _audit_df, stats = build_labels(ast, syms, space)
        stats["pure_carrier_genomes_by_symbol"] = pure_counts.value_counts().to_dict()
        stats["n_space_symbols"] = int(len({s for v in syms.values() for s in v}))
        stats["n_space_genomes"] = int(len(syms))
        lab_path = out_dir / f"labels_{space}_genome_drug.csv"
        labels.to_csv(lab_path, index=False)
        stats["labels_csv_sha256"] = sha256_file(lab_path)
        label_stats[space] = stats
        for held in sorted({s for v in syms.values() for s in v}):
            n_pure = int(sum(1 for v in syms.values() if v == frozenset({held})))
            if n_pure < args.min_holdout_genomes:
                continue
            matrix.extend(arm_row(labels, syms, space, held))

    mat = pd.DataFrame(matrix)
    mat_path = out_dir / "feasibility_matrix.csv"
    mat.to_csv(mat_path, index=False)
    chk_path = out_dir / "cross_check.json"
    chk_path.write_text(json.dumps(chk, indent=2) + "\n")
    prov = {
        "generated_by": "scripts/38_nonbla_space.py",
        "inputs": {"calls": {"path": str(args.calls), "sha256": sha256_file(args.calls)},
                   "ast": {"path": str(args.ast), "sha256": sha256_file(args.ast)},
                   "audit_inventory": {"path": str(args.audit_inventory),
                                       "sha256": sha256_file(args.audit_inventory)}},
        "rules": {"space_keywords": SPACE_KEYWORDS, "space_drugs": SPACE_DRUGS,
                  "drug_aliases": DRUG_ALIASES,
                  "sir_policy": "reported SIR only; I and conflicts dropped; "
                                "confirmed_laboratory only (14号)",
                  "family_key": "AMRFinder Element symbol (= bla space's family analog)",
                  "pure_carrier": "in-space symbol set == {held symbol} (32号 criterion)"},
        "cross_check": chk,
        "label_stats": label_stats,
        "feasibility_rows": int(len(mat)),
    }
    (out_dir / "provenance_38.json").write_text(json.dumps(prov, indent=2) + "\n")
    for path in (inv_path, mat_path, chk_path):
        (path.with_suffix(path.suffix + ".sha256")).write_text(
            f"{sha256_file(path)}  {path.name}\n")
    for space in args.spaces.split(","):
        p = out_dir / f"labels_{space}_genome_drug.csv"
        p.with_suffix(p.suffix + ".sha256").write_text(f"{sha256_file(p)}  {p.name}\n")
    print(f"[38] inventory rows={len(inv)} -> {inv_path}")
    for space, st in label_stats.items():
        print(f"[38] {space}: label_rows={st['label_rows']} "
              f"label_genomes={st['label_genomes']} symbols={st['n_space_symbols']}")
    print(f"[38] feasibility rows={len(mat)} -> {mat_path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
