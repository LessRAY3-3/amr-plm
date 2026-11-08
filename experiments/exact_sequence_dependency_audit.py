#!/usr/bin/env python3
"""Audit actual CV partitions and mark historical training artifacts affected by dedup."""
from __future__ import annotations

import json
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.model_selection import StratifiedGroupKFold

import exact_sequence_repair as repair


def actual_multitask_audit(labels, label_sha, root):
    """Rebuild ft03's actual allele-filtered multi-task input, without model weights."""
    m16 = repair.load_script('16_kmer_baseline.py')
    ft = repair.load_script('ft_03_multitask_ordinal.py')
    source = repair.REPO/'results/ft03/s42/provenance_random.json'
    if not source.exists():
        return {'status':'HISTORICAL_PROVENANCE_UNAVAILABLE'}
    provenance = json.loads(source.read_text())
    if provenance['labels_sha256'] != label_sha:
        raise ValueError('ft03 task provenance has different labels')
    tasks = [tuple(x) for x in provenance['tasks']]
    fp = pd.read_csv(repair.FP,dtype=str).set_index('genome_id').canonical_sha256.to_dict()
    exclusion = repair.REPO/'data/processed/study_b_d179y_exclusion.csv'
    variants = repair.REPO/'data/processed/amrfinder_variants.csv'
    fasta = repair.REPO/'data/processed/allele_seqs.fa'
    excluded,_ = ft.load_exclusion_alleles(exclusion)
    index,_ = ft.load_allele_index(variants,fasta,excluded)
    rows = []
    for split in ('random','genome_clonal','family','time'):
        for lane,path in [('original',repair.REPO/'data/processed/splits'/(split+'.npz')),
                          ('repaired',root/'splits/splits'/(split+'.npz'))]:
            sp,_ = m16.verified_split(path,labels,label_sha,allow_legacy_exact=lane=='original')
            samples,skipped = ft.build_multitask_samples(labels,sp['train_idx'],sp['group_ids'],tasks,index)
            gids = [s['genome_id'] for s in samples]
            groups = np.array([s['group_id'] for s in samples])
            for seed in (42,43,44):
                tr,va = ft.group_train_valid_split(np.arange(len(samples)),groups,.15,seed)
                overlap = {fp[gids[i]] for i in tr} & {fp[gids[i]] for i in va}
                if lane=='repaired' and overlap:
                    raise ValueError('exact assembly crossed actual ft03 internal partition')
                rows.append(dict(split=split,lane=lane,seed=seed,n_actual_input_genomes=len(samples),
                    n_train=len(tr),n_valid=len(va),n_skipped_no_alleles=skipped,n_exact_cross=len(overlap),
                    cross_groups=';'.join(sorted(overlap))))
    pd.DataFrame(rows).to_csv(root/'ft03_actual_input_partition_audit.csv',index=False)
    record = dict(status='PARTITION_AUDITED_NO_WEIGHTS_TRAINED',n_checks=len(rows),
                  source_sha256={str(p.relative_to(repair.REPO)):repair.sha256_file(p)
                                 for p in [source,exclusion,variants,fasta,repair.FP]},
                  inner_val_fraction=.15)
    (root/'ft03_actual_input_partition_provenance.json').write_text(json.dumps(record,indent=2)+'\n')
    return record


def main():
    root = repair.ROOT
    m16 = repair.load_script('16_kmer_baseline.py')
    ft = repair.load_script('ft_01_lora_esmc600m.py')
    labels,_ = m16.split_module().load_labels(repair.LABELS)
    sha = repair.sha256_file(repair.LABELS)
    fp = pd.read_csv(repair.FP,dtype=str).set_index('genome_id').canonical_sha256
    exact = labels.genome_id.map(fp).to_numpy()
    impacts = pd.read_csv(root/'cell_impact.csv')
    main_paths = {'data/processed/splits/'+s+'.npz' for s in ('random','genome_clonal','family','time')}
    cells = impacts[impacts.base.isin(main_paths) & impacts.changed]
    folds = []
    for cell in cells.to_dict('records'):
        for lane,path in [('original',repair.REPO/cell['base']),
                          ('repaired',root/'splits/splits'/(cell['split']+'.npz'))]:
            sp,_ = m16.verified_split(path,labels,sha,allow_legacy_exact=(lane=='original'))
            mask = (labels.species.eq(cell['species']) & labels.drug.eq(cell['drug'])).to_numpy()
            ix = sp['train_idx'][mask[sp['train_idx']]]
            y = labels.iloc[ix].sir.eq('R').to_numpy(dtype=int)
            if len(ix)<2:
                continue
            for n in (5,2):
                if len(set(sp['group_ids'][ix])) < n:
                    continue
                cv = StratifiedGroupKFold(n_splits=n,shuffle=True,random_state=42)
                with warnings.catch_warnings():
                    warnings.simplefilter('ignore',UserWarning)
                    for fold,(a,b) in enumerate(cv.split(np.zeros(len(ix)),y,sp['group_ids'][ix])):
                        overlap = set(exact[ix[a]]) & set(exact[ix[b]])
                        folds.append(dict(**cell,lane=lane,kind='route_oof',n_splits=n,
                            seed=42,fold=fold,n_overlap=len(overlap),
                            overlap=';'.join(sorted(overlap)),train_two_class=len(set(y[a]))==2))
            for seed in (42,43,44):
                a,b = ft.group_train_valid_split(ix,sp['group_ids'],.15,seed)
                overlap = set(exact[a]) & set(exact[b])
                folds.append(dict(**cell,lane=lane,kind='ft_inner_partition_before_allele_filter',
                    n_splits=1,seed=seed,fold=0,n_overlap=len(overlap),
                    overlap=';'.join(sorted(overlap)),train_two_class=len(set(labels.iloc[a].sir))==2))
    frame = pd.DataFrame(folds)
    if frame.loc[frame.lane.eq('repaired'),'n_overlap'].gt(0).any():
        raise ValueError('cleaned CV partition leaks exact sequence')
    frame.to_csv(root/'internal_partition_audit.csv',index=False)
    # Existing FT provenance binds a split; a changed active sample set invalidates
    # equivalence even when a particular downstream drug had no duplicate itself.
    # Multitask parameters are shared, so every task of such a fit is affected.
    audits = json.loads((root/'split_audit.json').read_text())
    changed = {Path(r['base']).stem for r in audits if r['base'] in main_paths and not r['unchanged_partition']}
    artifacts = []
    for directory in sorted((repair.REPO/'results').glob('ft*')):
        for p in sorted(directory.rglob('provenance*.json')):
            try:
                data = json.loads(p.read_text())
            except (ValueError,UnicodeError):
                continue
            split = data.get('outer_fold')
            if not split:
                continue
            if data.get('labels_sha256') != sha:
                status='DIFFERENT_LABEL_LINEAGE_REQUIRES_SEPARATE_AUDIT'
            elif split not in changed:
                status='NO_PARTITION_CHANGE_FOR_KNOWN_EXACT_GROUPS'
            else:
                status='HISTORICAL_ONLY_RETRAIN_OR_WITHDRAW_CLEAN_DATA_CLAIM'
            artifacts.append(dict(path=str(p.relative_to(repair.REPO)),sha256=repair.sha256_file(p),
                outer_fold=split,mode=data.get('mode'),model=data.get('model'),
                full_finetune_flag=data.get('full_finetune_flag'),seeds=data.get('seeds'),
                tasks=data.get('tasks',data.get('cells')),status=status))
    (root/'historical_ft_dependency_status.json').write_text(json.dumps(artifacts,indent=2)+'\n')
    summary=dict(n_fold_checks=len(frame),repaired_exact_leakage_checks_passed=True,
        old_overlap_fold_counts=frame[frame.lane.eq('original') & frame.n_overlap.gt(0)].groupby(['split','kind']).size().to_dict(),
        n_ft_provenance_files=len(artifacts),ft_status_counts=pd.Series([a['status'] for a in artifacts]).value_counts().to_dict(),
        ft_inner_fraction=.15,
        note='FT audit conservatively flags split lineage; no claim of full backbone retraining. Inner partition probe uses documented default 0.15 and precedes allele exclusions.')
    summary['old_overlap_fold_counts']={str(k):int(v) for k,v in summary['old_overlap_fold_counts'].items()}
    summary['actual_multitask_partition_audit'] = actual_multitask_audit(labels,sha,root)
    (root/'dependency_audit_summary.json').write_text(json.dumps(summary,indent=2)+'\n')
    print(json.dumps(summary,indent=2))


if __name__ == '__main__':
    main()
