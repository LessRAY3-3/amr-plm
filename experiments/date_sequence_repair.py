#!/usr/bin/env python3
"""Freeze date-only corrections on top of exact-sequence representative splits."""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd

import exact_sequence_repair as repair
from amr_contract import arrays_sha256, collection_year, sha256_file

REPO = repair.REPO
ROOT = REPO / "results/date_sequence_repair_20261109_v2"


def freeze_json(path, value):
    text = json.dumps(value, indent=2, sort_keys=True) + "\n"
    if path.exists() and path.read_text() != text:
        raise ValueError(f"frozen output changed: {path}")
    path.write_text(text)


def temporal(path):
    # Explicitly include era matching and the historical excluded-bug diagnostic.
    s = str(path)
    return path.stem == "time" or any(k in s for k in ("_time", "early_warning", "era_matched"))


def correct_partition(sp, labels, is_temporal):
    fixed = {k: v.copy() for k, v in sp.items()}
    removed = []
    if is_temporal:
        for side in ("train_idx", "test_idx"):
            ix = sp[side]
            bad = labels.iloc[ix].collection_year.eq("").to_numpy()
            removed.extend(int(i) for i in ix[bad])
            fixed[side] = ix[~bad]
        fixed["excluded_idx"] = np.union1d(sp["excluded_idx"], removed).astype(int)
    return fixed, removed


def prepare(root):
    root.mkdir(parents=True, exist_ok=True)
    raw_path = REPO / "data/processed/bvbrc_ast_raw.csv"
    paths = sorted((repair.ROOT / "splits").rglob("*.npz"))
    inputs = [raw_path, repair.LABELS, Path(__file__), REPO / "scripts/amr_contract.py",
              REPO / "scripts/16_kmer_baseline.py", REPO / "scripts/15_make_splits.py",
              REPO / "experiments/exact_sequence_repair.py",
              REPO / "docs/date_repair_protocol_2026-11-09.md"]
    inputs += [q for p in paths for q in (p, p.with_suffix(".json"))]
    freeze_json(root / "preparation_inputs.json",
                {str(p.relative_to(REPO)): sha256_file(p) for p in inputs})
    raw = pd.read_csv(raw_path, dtype=str, keep_default_na=False)
    raw["parsed_year"] = [collection_year(r) for r in raw.to_dict("records")]
    def unique_year(values):
        years = set(values) - {""}
        return next(iter(years)) if len(years) == 1 else ""
    years = raw.groupby("genome_id").parsed_year.agg(unique_year)
    m16 = repair.load_script("16_kmer_baseline.py")
    m15 = m16.split_module()
    old, _ = m15.load_labels(repair.LABELS)
    if set(old.genome_id) - set(years.index):
        raise ValueError("missing source date records")
    new = old.copy()
    new["collection_year"] = old.genome_id.map(years)
    other = [c for c in old if c != "collection_year"]
    if not old[other].equals(new[other]):
        raise ValueError("non-date data changed")
    changed = old.collection_year.ne(new.collection_year)
    if new.loc[changed, "collection_year"].ne("").any():
        raise ValueError("unexpected known-year change; requires protocol review")
    label_path = root / "labels_genome_drug.csv"
    text = new.to_csv(index=False)
    if label_path.exists() and label_path.read_text() != text:
        raise ValueError("frozen corrected labels changed")
    label_path.write_text(text)
    new, genomes = m15.load_labels(label_path)
    old_sha, new_sha = sha256_file(repair.LABELS), sha256_file(label_path)
    changes = old.loc[changed, ["genome_id", "species", "collection_year"]].drop_duplicates()
    changes = changes.rename(columns={"collection_year": "old_year"})
    changes["new_year"] = ""
    changes.to_csv(root / "changed_genomes.csv", index=False)
    freeze_json(root / "feature_reuse_proof.json", dict(
        old_labels_sha256=old_sha, new_labels_sha256=new_sha,
        only_changed_column="collection_year", row_order_and_other_columns_identical=True,
        changed_genomes=len(changes), changed_rows=int(changed.sum()),
        embedding_sha256=sha256_file(REPO / "results/embeddings/genome_features_esmc600m.npz")))
    audits, cells = [], []
    for path in paths:
        sp, contract = m16.verified_split(path, old, old_sha, allow_legacy_date=True)
        rel = path.relative_to(repair.ROOT / "splits")
        fixed, removed = correct_partition(sp, new, temporal(rel))
        fixed["labels_sha256"] = np.array(new_sha)
        m15.validate_arrays(new, fixed)
        base = str(path.relative_to(REPO))
        report = dict(base=base, split_path=str(rel), temporal=temporal(rel),
                      removed_rows=len(removed), removed_genomes=int(new.iloc[removed].genome_id.nunique()),
                      removed_test_rows=len(set(removed) & set(sp["test_idx"])),
                      partition_unchanged=not removed,
                      diagnostic_only="excluded_bug" in str(rel))
        audits.append(report)
        core = {k: contract[k] for k in ("schema_version", "split", "group_key", "purpose",
                                        "sample_unit") if k in contract}
        core.update(labels_sha256=new_sha, arrays_sha256=arrays_sha256(fixed),
                    date_repair=report, original_contract=contract,
                    status="DATE_CORRECTION_SENSITIVITY_NOT_NEW_VALIDATION")
        index = genomes.copy()
        sides = {g: side for side in ("train", "test", "excluded")
                 for g in new.iloc[fixed[side + "_idx"]].genome_id}
        index["split"] = index.genome_id.map(sides)
        for col, arr in (("group_id", "group_ids"), ("exact_group_id", "exact_group_ids")):
            index[col] = index.genome_id.map(dict(zip(new.genome_id, fixed[arr], strict=True)))
        dest = root / "splits" / rel
        m15.freeze(dest.parent, dest.stem, fixed, index, core)
        # Only genuine changed cells are queued; diagnostic broken splits are never promoted.
        for species, drug in new[["species", "drug"]].drop_duplicates().itertuples(index=False, name=None):
            mask = (new.species.eq(species) & new.drug.eq(drug)).to_numpy()
            affected = any(not np.array_equal(sp[k][mask[sp[k]]], fixed[k][mask[fixed[k]]])
                           for k in ("train_idx", "test_idx"))
            cells.append(dict(base=base, repaired=str(dest.relative_to(REPO)),
                              split=str(rel.with_suffix("")), species=species, drug=drug,
                              changed=affected, diagnostic_only=report["diagnostic_only"]))
    freeze_json(root / "split_audit.json", audits)
    pd.DataFrame(cells).to_csv(root / "cell_impact.csv", index=False)
    print(json.dumps(dict(changed_genomes=len(changes), changed_rows=int(changed.sum()),
                         splits=audits), indent=2))


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--root", type=Path, default=ROOT)
    prepare(ap.parse_args().root)
