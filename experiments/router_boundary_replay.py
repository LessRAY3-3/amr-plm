#!/usr/bin/env python3
"""Compare pre-fix and current readers on immutable historical bundles, no refit."""
import argparse
import importlib.util
import json
import os
from pathlib import Path
import sys

import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / 'scripts'))
from amr_contract import sha256_file  # noqa: E402


def load(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    mod.REPO = REPO
    return mod


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--before', type=Path, required=True)
    ap.add_argument('--out', type=Path, required=True)
    args = ap.parse_args()
    if args.out.exists():
        raise SystemExit('use a new replay output directory')
    old = load('before_router', args.before)
    new = load('after_router', REPO / 'scripts/36_rescue_router_predict.py')
    features = REPO / 'results/embeddings/genome_features_esmc600m.npz'
    labels_path = REPO / 'data/processed/audit_v3/labels_genome_drug.csv'
    inventory_path = REPO / 'data/processed/audit_v3/gene_inventory.csv'
    labels = pd.read_csv(labels_path, dtype=str, keep_default_na=False)
    inventory = pd.read_csv(inventory_path, dtype=str, keep_default_na=False)
    sp, _ = new.deps()['m16'].verified_split(
        REPO / 'data/processed/splits_early_warning/early_warning.npz', labels, sha256_file(labels_path))
    gids = set(labels.iloc[sp['test_idx']].genome_id)
    calls = inventory[inventory.genome_id.isin(gids)].copy()
    manifest = labels[labels.genome_id.isin(gids)][['genome_id', 'species']].drop_duplicates()
    key = ['genome_id', 'species', 'drug', 'model']
    trace_key = key + ['seed']
    bundles = ['models/rescue_router_early_warning',
               'results/router_deployment_canonical/win4070_stat/bundle']
    rows = []
    auc_rows = []
    args.out.mkdir(parents=True)
    for bundle_name in bundles:
        bundle = REPO / bundle_name
        meta = json.loads((bundle / 'bundle_meta.json').read_text())
        os.environ['AMR_LOGREG_SOLVER'] = meta.get('logreg_solver', 'lbfgs')
        before, tb = old.RouterBundle(bundle, features_path=features).predict(calls)
        after, ta = new.RouterBundle(bundle, features_path=features).predict(calls, genome_manifest=manifest)
        before = before.sort_values(key).reset_index(drop=True)
        after = after.sort_values(key).reset_index(drop=True)
        tb = tb.sort_values(trace_key).reset_index(drop=True)
        ta = ta.sort_values(trace_key).reset_index(drop=True)
        if not before[key].equals(after[key]) or not tb[trace_key].equals(ta[trace_key]):
            raise SystemExit('sample/seed key drift')
        for col in ['arms_per_seed', 'confidence_tier', 'cell_status', 'gap_reason']:
            if not before[col].fillna('').equals(after[col].fillna('')):
                raise SystemExit(f'route/status drift: {col}')
        for col in ['arm', 'use_zs', 'zs_vetoed', 't']:
            if not tb[col].equals(ta[col]):
                raise SystemExit(f'per-seed decision drift: {col}')
        worst = 0.
        for a, b, cols in [(before, after, ['risk_score', 'presence_score', 'embedding_score', 'embedding_zs_score']),
                           (tb, ta, ['presence_score', 'embedding_score', 'embedding_zs_score'])]:
            for col in cols:
                x, y = a[col].to_numpy(float), b[col].to_numpy(float)
                if not np.array_equal(np.isnan(x), np.isnan(y)):
                    raise SystemExit(f'missing-score drift {col}')
                delta = float(np.nanmax(np.abs(x-y)))
                worst = max(worst, delta)
                if delta > 1e-12:
                    raise SystemExit(f'prediction drift {col}: {delta}')
        before.to_csv(args.out / (Path(bundle_name).parts[-2] + '_before.csv.gz'), index=False)
        after.to_csv(args.out / (Path(bundle_name).parts[-2] + '_after.csv.gz'), index=False)
        joined = before.merge(after, on=key, suffixes=('_before', '_after'), validate='one_to_one')
        joined = joined.merge(labels[['genome_id', 'species', 'drug', 'sir']],
                              on=['genome_id', 'species', 'drug'], validate='many_to_one')
        for (species, drug, model), g in joined.groupby(['species', 'drug', 'model']):
            valid = np.isfinite(g.risk_score_before) & np.isfinite(g.risk_score_after)
            y = g.loc[valid, 'sir'].eq('R').to_numpy(int)
            if len(set(y)) < 2:
                continue
            a = new.deps()['m16'].auroc(y, g.loc[valid, 'risk_score_before'].to_numpy())
            b = new.deps()['m16'].auroc(y, g.loc[valid, 'risk_score_after'].to_numpy())
            auc_rows.append({'bundle': bundle_name, 'species': species, 'drug': drug,
                             'model': model, 'before_auc': a, 'after_auc': b, 'delta_auc': b-a})
        rows.append({'bundle': bundle_name, 'solver': os.environ['AMR_LOGREG_SOLVER'],
                     'manifest_sha256': sha256_file(bundle / 'manifest.json'),
                     'n_genomes': len(gids), 'n_summary': len(after), 'n_seed_trace': len(ta),
                     'max_abs_score_difference': worst, 'tolerance': 1e-12,
                     'n_usable_rows': int(after.prediction_usable.sum()), 'status': 'PASS'})
        print(json.dumps(rows[-1]), flush=True)
    record = {'before_sha256': sha256_file(args.before),
              'replay_script_sha256': sha256_file(Path(__file__)),
              'after_sha256': sha256_file(REPO / 'scripts/36_rescue_router_predict.py'),
              'features_sha256': sha256_file(features), 'labels_sha256': sha256_file(labels_path),
              'inventory_sha256': sha256_file(inventory_path), 'rows': rows}
    (args.out / 'report.json').write_text(json.dumps(record, indent=2)+'\n')
    pd.DataFrame(auc_rows).to_csv(args.out / 'auroc_comparison.csv', index=False)


if __name__ == '__main__':
    main()
