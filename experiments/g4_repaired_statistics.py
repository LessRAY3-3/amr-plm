"""Reconcile the five repaired random LoRA cells with the original presence protocol."""
import argparse
import csv
import hashlib
import importlib.metadata
import importlib.util
import json
import os
from pathlib import Path
import sys
import time
import warnings

ROOT = Path(__file__).resolve().parents[1]
SEEDS = (42, 43, 44)
MODELS = ('logreg', 'rf', 'xgb')


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def load(name):
    sys.path.insert(0, str(ROOT / 'scripts'))
    spec = importlib.util.spec_from_file_location(name, ROOT / 'scripts' / name)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def align_predictions(frames, expected):
    """Reject missing, repeated, mislabeled or regrouped rows in any seed."""
    import numpy as np
    if set(frames) != set(SEEDS):
        raise ValueError('exact seed identity required')
    keys = [str(r['genome_id']) for r in expected]
    if len(keys) != len(set(keys)):
        raise ValueError('duplicate expected genome')
    scores = []
    for seed in SEEDS:
        rows = frames[seed]
        by_id = {str(r['genome_id']): r for r in rows}
        if len(by_id) != len(rows) or set(by_id) != set(keys):
            raise ValueError('duplicate/missing/unexpected prediction genome')
        for e in expected:
            p = by_id[str(e['genome_id'])]
            if str(p['group_id']) != str(e['group_id']) or int(p['y_true']) != int(e['y']):
                raise ValueError('prediction label or group differs')
        s = np.array([float(by_id[k]['y_prob']) for k in keys])
        if not np.isfinite(s).all() or ((s < 0) | (s > 1)).any():
            raise ValueError('invalid prediction probability')
        scores.append(s)
    return np.stack(scores)


def interval_verdict(lo, hi, margin=0.01):
    import math
    if not (math.isfinite(lo) and math.isfinite(hi)) or lo > hi:
        return 'not_evaluable'
    if lo > -margin and hi < margin:
        return 'equivalent_to_zero'
    if hi < -margin:
        return 'inferior_to_zero'
    if lo > margin:
        return 'superior_to_zero'
    return 'uncertain'


def main():
    import numpy as np
    import pandas as pd
    from sklearn.feature_extraction import DictVectorizer
    from threadpoolctl import threadpool_limits
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--harvest', type=Path, required=True)
    ap.add_argument('--out', type=Path, required=True)
    args = ap.parse_args()
    args.out.mkdir(parents=True, exist_ok=False)
    os.environ['AMR_LOGREG_SOLVER'] = 'lbfgs'
    m16 = load('16_kmer_baseline.py')
    train = args.harvest / 'g4_random_lora_20261111'
    deterministic = args.harvest / 'g4_deterministic_reexport_20261112/output'
    source_manifest = json.loads((args.harvest / 'remote_manifest.json').read_text())['files']
    used = {}

    def verified(path):
        digest = sha(path)
        key = str(path.relative_to(args.harvest))
        if digest != source_manifest[key]['sha256']:
            raise ValueError('harvest digest changed: ' + key)
        used[str(path)] = digest
        return path

    contract = json.loads(verified(train / 'queue/contract.json').read_text())
    exported = json.loads(verified(deterministic / 'summary.json').read_text())
    if len(contract['jobs']) != 15 or len(exported['reports']) != 15:
        raise ValueError('exact five-cell three-seed scope required')
    labels_path = verified(train / 'repair_inputs/labels_genome_drug.csv')
    labels, _ = m16.split_module().load_labels(labels_path)
    split_path = verified(train / 'repair_inputs/splits/random.npz')
    verified(split_path.with_suffix('.json'))
    sp, split_contract = m16.verified_split(split_path, labels, sha(labels_path))
    inventory = ROOT / 'data/processed/audit_v3/gene_inventory.csv'
    historic = ROOT / 'results/ft_paired_delta/paired_delta_ft01_vs_presence.json'
    if sha(inventory) != json.loads(historic.read_text())['inventory_sha256']:
        raise ValueError('presence inventory differs from historical pairing')
    used[str(inventory)] = sha(inventory)
    used[str(historic)] = sha(historic)
    records = m16.feature_records(pd.read_csv(inventory, dtype=str, keep_default_na=False))
    cells = {}
    for i, job in enumerate(contract['jobs']):
        report = exported['reports'][i]
        if report['job'] != job['name'] or not report['repeat_passed']:
            raise ValueError('deterministic acceptance mismatch')
        material = json.loads(verified(train / 'queue/jobs' / job['name'] / 'material.json').read_text())
        if sha(train / 'queue/jobs' / job['name'] / 'material.json') != job['material_sha256']:
            raise ValueError('training material differs')
        p = verified(deterministic / 'a' / f'job_{i:02d}_predictions.csv')
        if sha(p) != report['prediction_sha256'][0]:
            raise ValueError('prediction acceptance digest differs')
        key = (job['species'], job['drug'])
        entry = cells.setdefault(key, dict(preds={}, tests=[], materials=[]))
        if job['seed'] in entry['preds']:
            raise ValueError('duplicate seed')
        entry['preds'][job['seed']] = list(csv.DictReader(p.open()))
        entry['tests'].append(material['new']['test'])
        entry['materials'].append(dict(seed=job['seed'],
            n_fit=len(material['new']['train']), n_valid=len(material['new']['valid'])))
    if len(cells) != 5:
        raise ValueError('five cells required')
    provenance = dict(created_unix=time.time(), inputs_sha256=used,
        sources_sha256={str(p): sha(p) for p in [Path(__file__), ROOT/'scripts/16_kmer_baseline.py',
            ROOT/'scripts/15_make_splits.py', ROOT/'scripts/amr_contract.py']},
        seeds=SEEDS, models=MODELS, bootstrap_seed=42, n_boot=10000,
        bootstrap_unit=split_contract['group_key'], solver='lbfgs',
        environment={k: importlib.metadata.version(k) for k in
                     ('numpy', 'pandas', 'scipy', 'scikit-learn', 'xgboost')},
        baseline_training='all repaired outer training rows for cell, as historical script24; not LoRA inner-fit-only',
        estimand='AUROC of three-seed mean probability minus AUROC of presence three-seed mean probability',
        seed_uncertainty='bootstrap conditions on fitted ensemble; no retraining/seed resampling',
        margin_note='legacy +/-0.01 research margin; not clinically validated; 95% interval classification, no formal TOST p-values',
        best_baseline_policy='legacy maximum test AUROC across all three baselines; all rows retained; post-test selection not independent confirmation')
    (args.out/'provenance.json').write_text(json.dumps(provenance, indent=2)+'\n')
    rows, seed_rows, population_rows, best = [], [], [], []
    for (species, drug), data in cells.items():
        expected = data['tests'][0]
        def keys(rs):
            return sorted((str(r['genome_id']), str(r['group_id']), int(r['y'])) for r in rs)
        if any(keys(t) != keys(expected) for t in data['tests']):
            raise ValueError('test populations differ across seeds')
        scores_ft = align_predictions(data['preds'], expected)
        ids = [str(r['genome_id']) for r in expected]
        y = np.array([r['y'] for r in expected], dtype=int)
        groups = np.array([r['group_id'] for r in expected], dtype=str)
        mask = labels.species.eq(species) & labels.drug.eq(drug)
        tr = sp['train_idx'][mask.iloc[sp['train_idx']].to_numpy()]
        te = sp['test_idx'][mask.iloc[sp['test_idx']].to_numpy()]
        test_map = {str(labels.iloc[i].genome_id): i for i in te}
        if len(test_map) != len(te) or not set(ids).issubset(test_map):
            raise ValueError('invalid frozen test population')
        ti = np.array([test_map[g] for g in ids])
        if not np.array_equal(y, labels.iloc[ti].sir.eq('R').to_numpy(dtype=int)):
            raise ValueError('labels differ from split')
        if not np.array_equal(groups, np.asarray(sp['group_ids'][ti], dtype=str)):
            raise ValueError('groups differ from split')
        if set(ids) & set(labels.iloc[tr].genome_id):
            raise ValueError('train/test overlap')
        vectorizer = DictVectorizer()
        xtr = vectorizer.fit_transform([records.get(g, {}) for g in labels.iloc[tr].genome_id])
        xte = vectorizer.transform([records.get(g, {}) for g in ids])
        ytr = labels.iloc[tr].sir.eq('R').to_numpy(dtype=int)
        if len(set(ytr)) != 2 or len(set(y)) != 2 or xtr.shape[1] == 0:
            raise ValueError('unavailable training or test classes/features')
        mean_ft = scores_ft.mean(axis=0)
        slug = species.lower().replace(' ', '-') + '_' + drug.replace('/', '-')
        population_rows.append(dict(species=species, drug=drug, n_presence_train=len(tr),
            n_test=len(ids), n_test_split=len(te), n_R=int(y.sum()), n_S=int((1-y).sum()),
            n_groups=len(set(groups)), lora_fit_valid=data['materials']))
        pd.DataFrame(dict(genome_id=labels.iloc[tr].genome_id, y_true=ytr,
            group_id=sp['group_ids'][tr])).to_csv(args.out/f'{slug}_baseline_train.csv', index=False)
        cell_rows = []
        for model in MODELS:
            scores, fitting = [], []
            for seed in SEEDS:
                clf = m16.get_model(model, seed)
                if model in ('rf', 'xgb'):
                    clf.set_params(n_jobs=1)
                with threadpool_limits(limits=1), warnings.catch_warnings(record=True) as caught:
                    warnings.simplefilter('always')
                    clf.fit(m16.fit_input(model, xtr), ytr)
                    # Match m16._seed_scores: XGBoost emits float32; ensemble in float64.
                    score = clf.predict_proba(xte)[:, 1].astype(np.float64)
                if not np.isfinite(score).all():
                    raise ValueError('nonfinite baseline prediction')
                fitting.append(dict(seed=seed, params=clf.get_params(),
                    n_iter=np.asarray(getattr(clf, 'n_iter_', [])).tolist(),
                    warnings=[dict(category=w.category.__name__, message=str(w.message)) for w in caught]))
                if any(w.category.__name__ == 'ConvergenceWarning' for w in caught):
                    raise ValueError('baseline convergence failure; retain evidence, no silent claim')
                scores.append(score)
            scores = np.stack(scores)
            s_p = scores.mean(axis=0)
            info = {}
            delta, lo, hi = m16.paired_bootstrap_delta(y, mean_ft, s_p, n_boot=10000,
                seed=42, groups=groups, info=info)
            row = dict(species=species, drug=drug, model=model, n_test=len(ids),
                n_groups=len(set(groups)), auroc_ft=m16.auroc(y, mean_ft),
                auroc_presence=m16.auroc(y, s_p), delta=delta, ci_lo=lo, ci_hi=hi,
                n_boot_valid=info['n_boot_valid'], verdict=interval_verdict(lo, hi))
            rows.append(row)
            cell_rows.append(row)
            frame = pd.DataFrame(dict(genome_id=ids, group_id=groups, y_true=y,
                s_ft=mean_ft, s_presence=s_p))
            for i, seed in enumerate(SEEDS):
                frame[f'ft_s{seed}'] = scores_ft[i]
                frame[f'presence_s{seed}'] = scores[i]
                seed_rows.append(dict(species=species, drug=drug, model=model, seed=seed,
                    auroc_ft=m16.auroc(y, scores_ft[i]), auroc_presence=m16.auroc(y, scores[i]),
                    delta=m16.auroc(y, scores_ft[i])-m16.auroc(y, scores[i])))
            frame.to_csv(args.out/f'{slug}_{model}_paired_predictions.csv', index=False)
            (args.out/f'{slug}_{model}_fit.json').write_text(json.dumps(fitting, indent=2)+'\n')
            print(json.dumps(row), flush=True)
        best.append(max(cell_rows, key=lambda r: r['auroc_presence']))
        pd.DataFrame(rows).to_csv(args.out/'paired_delta_all_models.csv', index=False)
        pd.DataFrame(seed_rows).to_csv(args.out/'per_seed.csv', index=False)
    pd.DataFrame(best).to_csv(args.out/'legacy_best_test_baseline.csv', index=False)
    (args.out/'populations.json').write_text(json.dumps(population_rows, indent=2)+'\n')
    result = dict(status='FIVE_RANDOM_LORA_CELLS_PAIRED_STATISTICS_COMPLETE',
        cells=len(cells), baseline_fits=len(seed_rows), comparisons=len(rows),
        best_verdicts={v: sum(r['verdict']==v for r in best) for v in sorted({r['verdict'] for r in best})},
        all_g4_complete=False, independent_validation=False,
        files_sha256={p.name: sha(p) for p in args.out.iterdir() if p.is_file()})
    (args.out/'receipt.json').write_text(json.dumps(result, indent=2)+'\n')
    print(json.dumps(result), flush=True)


if __name__ == '__main__':
    main()
