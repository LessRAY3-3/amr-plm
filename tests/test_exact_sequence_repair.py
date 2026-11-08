from pathlib import Path
import sys

import pytest

np = pytest.importorskip('numpy')
pd = pytest.importorskip('pandas')
ROOT = Path(__file__).resolve().parents[1]


def test_summary_does_not_classify_unestimable_ci_as_uncertain():
    pytest.importorskip("sklearn")
    sys.path.insert(0, str(ROOT / "experiments"))
    from exact_sequence_summarize import verdict
    for bounds in ([None, None], [np.nan, np.nan], [0.1, np.inf]):
        assert verdict({"ci95": bounds}) == "not_evaluable"
    assert verdict({"ci95": [-0.1, 0.1]}) == "uncertain"


def module():
    sys.path.insert(0, str(ROOT))
    from experiments import exact_sequence_repair as mod
    return mod


def fixture():
    labels = pd.DataFrame(dict(genome_id=['a','b','c','d','e'], species=['Ec']*5,
                               drug=['x']*5, sir=['R','R','S','S','R'], holdout_reason=['']*5))
    sp = dict(train_idx=np.array([1,2,3]), test_idx=np.array([0]),
              excluded_idx=np.array([4]), group_ids=np.array(['a','b','c','d','e']))
    fp = pd.DataFrame(dict(genome_id=list('abcde'), canonical_sha256=['one','one','two','two','three']))
    return labels, sp, fp


def test_repair_removes_train_leak_and_same_side_repeats_without_moving_excluded():
    mod = module()
    labels, sp, fp = fixture()
    result, removed = mod.repair(labels, sp, fp)
    assert result['train_idx'].tolist() == [2]
    assert result['test_idx'].tolist() == [0]
    assert result['excluded_idx'].tolist() == [1,3,4]
    assert {r['genome_id'] for r in removed} == {'b','d'}
    assert sp['train_idx'].tolist() == [1,2,3]
    again, _ = mod.repair(labels, result, fp)
    assert all(np.array_equal(v, again[k]) for k, v in result.items())


def test_missing_fingerprint_and_conflicting_labels_fail_closed():
    mod = module()
    labels, sp, fp = fixture()
    with pytest.raises(ValueError, match='missing exact'):
        mod.repair(labels, sp, fp.iloc[:-1])
    labels.loc[1, 'sir'] = 'S'
    with pytest.raises(ValueError, match='phenotype conflict'):
        mod.repair(labels, sp, fp)


def test_reserved_case_identity_excludes_entire_exact_group():
    mod = module()
    labels, sp, fp = fixture()
    sp['test_idx'] = np.array([4])
    sp['excluded_idx'] = np.array([0])
    labels.loc[0,'holdout_reason'] = 'reserved_case'
    result, _ = mod.repair(labels, sp, fp)
    assert 1 not in result['train_idx']
    assert {0,1} <= set(result['excluded_idx'])


def test_exact_guard_cannot_be_bypassed_by_clustered_bootstrap_purpose():
    mod = module()
    labels, sp, fp = fixture()
    sp['purpose'] = np.str_('clustered_bootstrap')
    sp['exact_group_ids'] = fp.canonical_sha256.to_numpy()
    with pytest.raises(ValueError, match='exact sequence leakage'):
        mod.load_script('15_make_splits.py').validate_arrays(labels, sp)


def test_inner_validation_has_no_repeated_assembly_after_repair():
    mod = module()
    labels, sp, fp = fixture()
    # A two-member duplicate inside train and at least two remaining groups.
    sp['train_idx'] = np.array([1,2,3,4])
    sp['excluded_idx'] = np.array([],dtype=int)
    result, _ = mod.repair(labels, sp, fp)
    ft = mod.load_script('ft_01_lora_esmc600m.py')
    for seed in (42,43,44):
        tr, va = ft.group_train_valid_split(result['train_idx'], result['group_ids'], .2, seed)
        exact = result['exact_group_ids']
        assert not set(exact[tr]) & set(exact[va])


def test_registered_legacy_split_requires_explicit_replay_and_missing_coverage_fails(tmp_path, monkeypatch):
    import hashlib
    import json
    mod = module()
    m16 = mod.load_script('16_kmer_baseline.py')
    labels, sp, fp = fixture()
    p = tmp_path / 'groups.csv'
    fp.to_csv(p,index=False)
    p.with_suffix('.json').write_text(json.dumps(dict(groups_sha256=hashlib.sha256(p.read_bytes()).hexdigest())))
    monkeypatch.setattr(m16,'EXACT_GROUPS',p)
    monkeypatch.delenv('AMR_ALLOW_LEGACY_EXACT_SPLITS',raising=False)
    with pytest.raises(ValueError,match='known exact sequence duplicates'):
        m16.enforce_exact_sequence_split(sp,labels)
    with pytest.warns(RuntimeWarning,match='LEGACY_EXACT_REPLAY_ONLY'):
        audit = m16.enforce_exact_sequence_split(sp,labels,allow_legacy_exact=True)
    assert audit['status'] == 'LEGACY_EXACT_REPLAY_ONLY'
    assert audit['n_cross_groups'] == 1
    clean,_ = mod.repair(labels,sp,fp)
    assert m16.enforce_exact_sequence_split(clean,labels)['status'] == 'EXACT_SEQUENCE_CLEAN'
    labels.loc[4,'genome_id']='unfingerprinted'
    with pytest.raises(ValueError,match='partial exact sequence registry'):
        m16.enforce_exact_sequence_split(sp,labels)
