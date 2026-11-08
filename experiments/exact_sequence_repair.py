#!/usr/bin/env python3
"""Freeze exact-assembly representative splits without changing historical inputs."""
from __future__ import annotations

import argparse
import importlib.util
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "scripts"))
from amr_contract import arrays_sha256, sha256_file  # noqa: E402

ROOT = REPO / "results/exact_sequence_repair_20261108"
LABELS = REPO / "data/processed/audit_v3/labels_genome_drug.csv"
FP = REPO / "data/processed/exact_sequence_groups_v1.csv"


def load_script(name):
    spec = importlib.util.spec_from_file_location("exact_" + name, REPO / "scripts" / name)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def repair(labels, sp, fingerprints):
    if fingerprints.genome_id.duplicated().any() or fingerprints.canonical_sha256.eq("").any():
        raise ValueError("invalid fingerprint table")
    mapping = fingerprints.set_index("genome_id").canonical_sha256.to_dict()
    if set(labels.genome_id) - set(mapping):
        raise ValueError("missing exact fingerprint for labeled genome")
    grouped = labels.assign(exact=labels.genome_id.map(mapping))
    if grouped.groupby('exact').species.nunique().gt(1).any():
        raise ValueError("exact assembly species conflict")
    if grouped.groupby(['exact', 'drug']).sir.nunique().gt(1).any():
        raise ValueError("exact assembly phenotype conflict")
    side = np.full(len(labels), 'excluded', dtype='<U8')
    for key in ('train', 'test'):
        side[sp[key + '_idx']] = key
    reasons = []
    for exact, rows in grouped.groupby('exact', sort=True):
        if rows.genome_id.nunique() < 2:
            continue
        active = rows.index[side[rows.index] != 'excluded']
        if not len(active):
            continue
        if rows.holdout_reason.ne('').any():
            keep = None
            reason = 'reserved_case_group'
        else:
            test_ids = sorted(set(rows.loc[side[rows.index] == 'test', 'genome_id']))
            train_ids = sorted(set(rows.loc[side[rows.index] == 'train', 'genome_id']))
            keep = (test_ids or train_ids)[0]
            reason = 'test_priority_then_lexical_representative'
        for i in active:
            if labels.at[i, 'genome_id'] != keep:
                reasons.append(dict(row_index=int(i), genome_id=labels.at[i, 'genome_id'],
                                    species=labels.at[i, 'species'], drug=labels.at[i, 'drug'],
                                    previous_side=side[i], representative=keep,
                                    exact_group=exact, reason=reason))
                side[i] = 'excluded'
    result = {k: v.copy() for k, v in sp.items()}
    for key in ('train', 'test', 'excluded'):
        result[key + '_idx'] = np.flatnonzero(side == key)
    result['exact_group_ids'] = labels.genome_id.map(mapping).to_numpy(dtype=str)
    # The exact-group check is independent of the bootstrap-purpose exception.
    exact = result['exact_group_ids']
    if set(exact[result['train_idx']]) & set(exact[result['test_idx']]):
        raise ValueError('exact train/test overlap after repair')
    for key in ('train', 'test'):
        frame = grouped.iloc[result[key + '_idx']]
        if frame.groupby('exact').genome_id.nunique().gt(1).any():
            raise ValueError('duplicate representative survived')
    if not set(sp['excluded_idx']) <= set(result['excluded_idx']):
        raise ValueError('original exclusion was reversed')
    return result, reasons


def prepare(root):
    m16 = load_script('16_kmer_baseline.py')
    m15 = m16.split_module()
    labels, genomes = m15.load_labels(LABELS)
    label_sha = sha256_file(LABELS)
    fp = pd.read_csv(FP, dtype=str, keep_default_na=False)
    paths = sorted((REPO / 'data/processed').glob('splits*/**/*.npz'))
    inputs = [LABELS, FP, Path(__file__), REPO / 'docs/exact_sequence_repair_protocol_2026-11-08.md',
              REPO / 'scripts/15_make_splits.py', REPO / 'scripts/16_kmer_baseline.py',
              REPO / 'scripts/amr_contract.py']
    inputs += [q for p in paths for q in (p, p.with_suffix('.json'))]
    identity = {str(p.relative_to(REPO)): sha256_file(p) for p in inputs}
    root.mkdir(parents=True, exist_ok=True)
    anchor = root / 'preparation_inputs.json'
    if anchor.exists():
        if json.loads(anchor.read_text()) != identity:
            raise ValueError('frozen repair inputs changed')
    else:
        anchor.write_text(json.dumps(identity, indent=2) + '\n')
    audits, dropped, cells = [], [], []
    for path in paths:
        sp, contract = m16.verified_split(path, labels, label_sha, allow_legacy_exact=True)
        fixed, removed = repair(labels, sp, fp)
        m15.validate_arrays(labels, fixed)
        rel = path.relative_to(REPO / 'data/processed')
        dest = root / 'splits' / rel
        new_contract = dict(contract)
        new_contract.update(arrays_sha256=arrays_sha256(fixed), exact_sequence_repair=dict(
            policy='test_priority_then_lexical_representative; reserved_case_group_excluded',
            fingerprint_sha256=sha256_file(FP), base_path=str(path.relative_to(REPO)),
            base_arrays_sha256=contract['arrays_sha256'], n_removed_rows=len(removed)))
        index = genomes.copy()
        sides = {g: side for side in ('train', 'test', 'excluded')
                 for g in labels.iloc[fixed[side + '_idx']].genome_id}
        index['split'] = index.genome_id.map(sides)
        original_groups = dict(zip(labels.genome_id, sp['group_ids'], strict=True))
        index['group_id'] = index.genome_id.map(original_groups)
        index['exact_group_id'] = index.genome_id.map(fp.set_index('genome_id').canonical_sha256)
        m15.freeze(dest.parent, dest.stem, fixed, index, new_contract)
        unchanged = all(np.array_equal(sp[k], fixed[k]) for k in ('train_idx','test_idx','excluded_idx'))
        audit = dict(base=str(path.relative_to(REPO)), repaired=str(dest.relative_to(root)),
                     unchanged_partition=unchanged, removed_rows=len(removed),
                     removed_genomes=len({r['genome_id'] for r in removed}),
                     exact_train_test_overlap=0, active_duplicate_groups=0,
                     source_status=('HISTORICAL_BUG_DIAGNOSTIC_ONLY' if 'excluded_bug' in str(path)
                                    else 'INHERITS_BASE_SCOPE_NOT_A_NEW_VALIDATION'))
        audits.append(audit)
        dropped.extend(dict(split_path=str(rel), **r) for r in removed)
        for species, drug in labels[['species','drug']].drop_duplicates().itertuples(index=False, name=None):
            mask = (labels.species.eq(species) & labels.drug.eq(drug)).to_numpy()
            changed = any(not np.array_equal(sp[k][mask[sp[k]]], fixed[k][mask[fixed[k]]])
                          for k in ('train_idx','test_idx'))
            cells.append(dict(base=str(path.relative_to(REPO)), split=path.stem,
                              species=species, drug=drug, changed=changed))
    (root / 'split_audit.json').write_text(json.dumps(audits, indent=2) + '\n')
    pd.DataFrame(dropped).to_csv(root / 'excluded_duplicate_rows.csv', index=False)
    pd.DataFrame(cells).to_csv(root / 'cell_impact.csv', index=False)
    print(json.dumps(audits, indent=2))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--root', type=Path, default=ROOT)
    prepare(parser.parse_args().root)
