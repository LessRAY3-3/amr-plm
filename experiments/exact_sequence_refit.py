#!/usr/bin/env python3
"""Matched original/repaired CPU refits; immutable per-cell outputs, no tuning."""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import platform
import tempfile
from pathlib import Path

import numpy as np
import pandas as pd

import exact_sequence_repair as repair

REPO = repair.REPO
SEEDS = (42, 43, 44)


def write(path, obj):
    # Shards may publish the same contract simultaneously. Never share a temp name.
    with tempfile.NamedTemporaryFile(mode='w', dir=path.parent, prefix=path.name+'.',
                                     suffix='.tmp', delete=False) as handle:
        tmp = Path(handle.name)
        handle.write(json.dumps(obj, indent=2, allow_nan=True) + '\n')
    try:
        tmp.replace(path)
    finally:
        tmp.unlink(missing_ok=True)


def stats(m16, y, predictions):
    values = [m16.auroc(y, s) for s in predictions]
    return dict(mean=float(np.mean(values)), std=float(np.std(values)), per_seed=values)


def paired(m16, y, a, b, groups):
    if len(set(y)) < 2:
        return dict(status='SINGLE_CLASS_TEST', delta=None, ci95=[None,None])
    info = {}
    d, lo, hi = m16.paired_bootstrap_delta(y, a, b, n_boot=10000, seed=42,
                                          groups=groups, info=info)
    return dict(delta=float(d), ci95=[float(lo),float(hi)], **info)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--root', type=Path, default=repair.ROOT)
    ap.add_argument('--model', choices=['logreg','rf','xgb'], required=True)
    ap.add_argument('--phase', choices=['baseline','route'], default='baseline')
    ap.add_argument('--threads', type=int, default=2)
    ap.add_argument('--shard', type=int, default=0)
    ap.add_argument('--n-shards', type=int, default=1)
    ap.add_argument('--date-repair', action='store_true',
                    help='Use date-only label corrections and exact-cleaned matched splits')
    args = ap.parse_args()
    args.root = args.root.resolve()
    os.environ['AMR_LOGREG_SOLVER'] = 'lbfgs'
    m16 = repair.load_script('16_kmer_baseline.py')
    m20 = repair.load_script('20_embed_baseline.py')
    m8 = repair.load_script('fusion_08_zs_veto_routing.py')
    factory = m16.get_model
    def get_model(name, seed):
        clf = factory(name, seed)
        if name in ('rf','xgb'):
            clf.set_params(n_jobs=args.threads)
        return clf
    m16.get_model = get_model
    labels, _ = m16.split_module().load_labels(repair.LABELS)
    label_sha = repair.sha256_file(repair.LABELS)
    lane_labels = {'original': (labels, label_sha), 'repaired': (labels, label_sha)}
    if args.date_repair:
        corrected = args.root / 'labels_genome_drug.csv'
        new_labels, _ = m16.split_module().load_labels(corrected)
        new_sha = repair.sha256_file(corrected)
        proof = json.loads((args.root / 'feature_reuse_proof.json').read_text())
        if (proof['old_labels_sha256'] != label_sha or proof['new_labels_sha256'] != new_sha
                or not labels.drop(columns='collection_year').equals(
                    new_labels.drop(columns='collection_year'))):
            raise ValueError('date-only feature reuse proof failed')
        lane_labels['repaired'] = (new_labels, new_sha)
    feat = REPO / 'results/embeddings/genome_features_esmc600m.npz'
    inv_path = REPO / 'data/processed/audit_v3/gene_inventory.csv'
    lookup, provenance = m20.load_feature_lookup(feat)
    if provenance.get('labels_sha256') != label_sha:
        raise ValueError('feature label lineage differs')
    inventory = pd.read_csv(inv_path, dtype=str, keep_default_na=False)
    records = m16.feature_records(inventory)
    impacts = pd.read_csv(args.root / 'cell_impact.csv', keep_default_na=False)
    main_paths = {'data/processed/splits/'+s+'.npz' for s in ('random','genome_clonal','family','time')}
    cells = (impacts[impacts.changed & ~impacts.diagnostic_only] if args.date_repair else
             impacts[impacts.base.isin(main_paths) & impacts.changed]).to_dict('records')
    inputs = [repair.LABELS, feat, inv_path, Path(__file__),
              REPO / 'docs/exact_sequence_repair_protocol_2026-11-08.md',
              args.root / 'cell_impact.csv']
    inputs += sorted((REPO / 'scripts').glob('*.py'))
    inputs += [q for stem in ('exact_sequence_groups_v1', 'ambiguous_collection_dates_v1')
               for q in sorted((REPO / 'data/processed').glob(stem+'.*'))]
    if args.date_repair:
        inputs += [corrected, args.root / 'feature_reuse_proof.json',
                   args.root / 'preparation_inputs.json',
                   REPO / 'docs/date_repair_protocol_2026-11-09.md']
        inputs += [q for p in sorted((args.root / 'splits').rglob('*.npz'))
                   for q in (p, p.with_suffix('.json'))]
        inputs += [q for p in sorted({REPO / c['base'] for c in cells})
                   for q in (p, p.with_suffix('.json'))]
        if proof['embedding_sha256'] != repair.sha256_file(feat):
            raise ValueError('embedding reuse SHA differs')
    else:
        inputs += sorted((args.root / 'splits/splits').glob('*'))
        inputs += [q for p in sorted((REPO / 'data/processed/splits').glob('*.npz'))
                   for q in (p,p.with_suffix('.json'))]
    zs_path = REPO / 'results/zs_rescue_v2/scores/allele_score_indep_esmc-600m.csv'
    if args.phase == 'route':
        inputs.extend([zs_path,zs_path.with_suffix(zs_path.suffix+'.sha256')])
    import scipy
    import sklearn
    import xgboost
    identity = dict(inputs={str(p.relative_to(REPO)):repair.sha256_file(p) for p in inputs},
                    seeds=list(SEEDS),model=args.model,phase=args.phase,threads=args.threads,
                    solver='lbfgs',n_boot=10000,bootstrap_seed=42,numpy=np.__version__,
                    pandas=pd.__version__,scipy=scipy.__version__,sklearn=sklearn.__version__,
                    xgboost=xgboost.__version__,n_cells=len(cells),
                    correction='date' if args.date_repair else 'exact_sequence')
    out = args.root / 'refits' / args.model / args.phase
    out.mkdir(parents=True, exist_ok=True)
    anchor = out / 'run_contract.json'
    if anchor.exists():
        if json.loads(anchor.read_text()) != identity:
            raise ValueError('resume inputs/settings differ')
    else:
        write(anchor,identity)
        write(out / 'host.json',dict(host=platform.node(),python=platform.python_version()))
    from sklearn.feature_extraction import DictVectorizer
    if args.phase == 'route':
        mrd = m8.load_script('exact_mrd',REPO/'experiments/rescue_decomposition.py')
        family_columns = {r['call_kind']+':'+r['gene_symbol']:r['family']
                          for r in inventory.to_dict('records')
                          if str(r.get('feature_eligible','')).lower() == 'true' and r.get('family')}
    for number, cell in enumerate(cells):
        if number % args.n_shards != args.shard:
            continue
        slug = hashlib.sha256(json.dumps(cell,sort_keys=True).encode()).hexdigest()[:16]
        folder = out / slug
        folder.mkdir(exist_ok=True)
        if (folder/'summary.json').exists():
            continue
        both, saved = {}, {}
        repaired_path = (REPO / cell['repaired'] if args.date_repair else
                         args.root/'splits/splits'/ (cell['split']+'.npz'))
        for lane,path in [('original',REPO/cell['base']), ('repaired',repaired_path)]:
            labels, label_sha = lane_labels[lane]
            sp,contract = m16.verified_split(path,labels,label_sha,
                allow_legacy_exact=(lane=='original' and not args.date_repair),
                allow_legacy_date=(lane=='original' and args.date_repair))
            mask = (labels.species.eq(cell['species']) & labels.drug.eq(cell['drug'])).to_numpy()
            tr,te = (sp[k][mask[sp[k]]] for k in ('train_idx','test_idx'))
            ytr,y = (labels.iloc[ix].sir.eq('R').to_numpy(dtype=int) for ix in (tr,te))
            report = dict(n_train=len(tr),n_test=len(te),n_train_R=int(ytr.sum()),
                          n_test_R=int(y.sum()),n_test_S=int((y==0).sum()))
            if len(set(ytr)) < 2 or not len(te):
                both[lane] = report | dict(status='UNAVAILABLE_CLASS_COUNTS')
                continue
            tr_g,te_g = (labels.iloc[ix].genome_id.tolist() for ix in (tr,te))
            if args.phase == 'baseline':
                dv = DictVectorizer(sparse=True)
                xp = dv.fit_transform([records.get(g,{}) for g in tr_g])
                xp_te = dv.transform([records.get(g,{}) for g in te_g])
                xe,mt = m20.feature_matrix(lookup,tr_g)
                xe_te,me = m20.feature_matrix(lookup,te_g)
                if mt+me:
                    raise ValueError('missing frozen embedding')
                scores = {name:np.stack(m16._seed_scores(args.model,a,ytr,b,SEEDS))
                          for name,a,b in [('presence',xp,xp_te),('embedding',xe,xe_te)]}
                report.update(status='OK' if len(set(y))==2 else 'SINGLE_CLASS_TEST',
                              metrics={name:stats(m16,y,v) for name,v in scores.items()},
                              embedding_vs_presence=paired(m16,y,scores['embedding'].mean(0),
                                                           scores['presence'].mean(0),sp['group_ids'][te]))
            else:
                zs = m8.build_zs_lookup(zs_path, labels, sp, inventory, records)
                muts = m8.build_n_mut_lookup(zs_path,labels,sp,inventory)
                captured = []
                seed_fn = m16._seed_scores
                def capture(*a,**kw):
                    v = seed_fn(*a,**kw)
                    captured.append(np.stack(v))
                    return v
                m16._seed_scores = capture
                try:
                    rows, thresholds, frames = m8.cell_rows(m16,m20,labels,sp,contract,
                        cell['species'],cell['drug'],records,lookup,family_columns,mrd,
                        (args.model,),SEEDS,label_sha,zs,muts)
                finally:
                    m16._seed_scores = seed_fn
                pd.DataFrame(rows).to_csv(folder/(lane+'_routing_rows.csv'),index=False)
                pd.DataFrame(thresholds).to_csv(folder/(lane+'_thresholds.csv'),index=False)
                route_row = next(r for r in rows if r['feature_set']=='route')
                scores = dict(zip(['presence','embedding','embedding_zs'],captured,strict=True))
                if route_row['status'] in ('OK','SINGLE_CLASS_TEST'):
                    novelty = frames[0][m8.GATE_SCALAR].to_numpy(dtype=float)
                    n_mut = np.array([muts.get(g,float('nan')) for g in te_g])
                    route = []
                    for i,seed in enumerate(SEEDS):
                        th = next(r for r in thresholds if r['seed']==seed)
                        use = m8.secondary_use_zs(n_mut,np.abs(scores['presence'][i]-.5),
                            th['sec_canon_delta_oof'], th['sec_thr_mut'],th['sec_thr_pm'],
                            th['sec_thr_delta'],zs_ok=not th['sec_zs_vetoed'])
                        route.append(m8.route_three_way(scores['presence'][i],scores['embedding_zs'][i],
                            scores['embedding'][i],novelty,th['t'],use))
                    scores['route'] = np.stack(route)
                    for i,seed in enumerate(SEEDS):
                        a=m16.auroc(y,scores['route'][i])
                        b=route_row['auroc_seed'+str(seed)]
                        if not (np.isclose(a,b,atol=1e-12) or np.isnan(a) and np.isnan(b)):
                            raise ValueError('reconstructed route differs')
                report.update(status=route_row['status'], routing_rows=rows,
                              metrics={name:stats(m16,y,v) for name,v in scores.items()})
            np.savez_compressed(folder/(lane+'_predictions.npz'),genome_ids=np.array(te_g),
                                y=y,group_ids=sp['group_ids'][te],**scores)
            saved[lane] = (te_g,y,sp['group_ids'][te],scores)
            both[lane] = report
        changes = {}
        if set(saved)=={'original','repaired'}:
            old,new = saved['original'],saved['repaired']
            old_index = {g:i for i,g in enumerate(old[0])}
            ix = np.array([old_index[g] for g in new[0]])
            if not np.array_equal(old[1][ix],new[1]):
                raise ValueError('paired labels differ')
            for name in set(old[3]) & set(new[3]):
                changes[name] = paired(m16,new[1],new[3][name].mean(0),old[3][name][:,ix].mean(0),new[2])
        write(folder/'summary.json',dict(cell=cell,model=args.model,phase=args.phase,
              lanes=both,paired_repaired_minus_original_common_test=changes))
        print(json.dumps(dict(cell=cell,phase=args.phase,model=args.model,status='DONE')),flush=True)
    write(out/f'COMPLETE_shard{args.shard}.json',dict(n_shards=args.n_shards,shard=args.shard))


if __name__ == '__main__':
    main()
