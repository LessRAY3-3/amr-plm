"""Audit recovered fixed-tail files and reproduce aggregate correlations only.

No model inference, variant ranking, tuning or causal attribution.
"""
import argparse
import hashlib
import io
import json
from pathlib import Path
import tarfile


def sha(path):
    h = hashlib.sha256()
    with Path(path).open('rb') as f:
        for block in iter(lambda: f.read(1048576), b''):
            h.update(block)
    return h.hexdigest()


def members(path):
    """Read verified members in memory; never extract archive paths."""
    with tarfile.open(path) as archive:
        names = archive.getnames()
        if len(names) != len(set(names)):
            raise ValueError('duplicate archive member')
        manifest = json.load(archive.extractfile('source_manifest.json'))
        records = manifest['members']
        if set(names) != set(records) | {'source_manifest.json'}:
            raise ValueError('archive inventory differs from manifest')
        output = {}
        for name, record in records.items():
            data = archive.extractfile(name).read()
            if len(data) != record['bytes'] or hashlib.sha256(data).hexdigest() != record['sha256']:
                raise ValueError('member checksum differs: ' + name)
            for sidecar in record.get('sidecars', {}).values():
                if sidecar.split()[0] != record['sha256']:
                    raise ValueError('historical sidecar differs: ' + name)
            output[name] = data
        return output


def main():
    import numpy as np
    import pandas as pd
    from scipy.stats import spearmanr

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--harvest', type=Path, required=True)
    parser.add_argument('--tail', type=Path, required=True)
    parser.add_argument('--summary', type=Path, required=True)
    parser.add_argument('--out', type=Path, required=True)
    args = parser.parse_args()
    if args.out.exists():
        raise ValueError('fresh output required')
    tail = pd.read_csv(args.tail)
    summary = pd.read_csv(args.summary).set_index('assay', verify_integrity=True)
    assays = tail.assay.tolist()
    if len(assays) != 39 or len(set(assays)) != 39 or not set(assays) <= set(summary.index):
        raise ValueError('fixed 39-assay identity required')
    paths = {host: args.harvest / f'{host}_pgym_tail_intermediates.tar'
             for host in ('m3tb', 'win4070')}
    paths['raw'] = args.harvest / 'proteingym_tail39_originals.tar'
    data = {host: members(path) for host, path in paths.items()}
    rows = []
    for assay in assays:
        name = f'normalized/{assay}.csv'
        if data['m3tb'][name] != data['win4070'][name]:
            raise ValueError('cross-host normalized bytes differ: ' + assay)
        normalized = pd.read_csv(io.BytesIO(data['m3tb'][name]))
        normalized = normalized.set_index('mutant', verify_integrity=True)
        raw = pd.read_csv(io.BytesIO(data['raw'][assay + '.csv']))
        raw = raw.set_index('mutant', verify_integrity=True)
        if not set(normalized.index) <= set(raw.index):
            raise ValueError('normalized identities absent from raw source')
        selected_raw = raw.loc[normalized.index]
        raw_labels_match = bool(np.allclose(
            selected_raw.DMS_score.to_numpy(float), normalized.DMS_score.to_numpy(float),
            atol=1e-12, rtol=0, equal_nan=True))
        raw_sequences_match = bool((selected_raw.mutated_sequence.fillna('') ==
                                    normalized.mutated_sequence.fillna('')).all())
        for model, column in [('esm2-650m', 'rho_esm2'), ('esmc-600m', 'rho_600m')]:
            scored = pd.read_csv(io.BytesIO(data['win4070'][f'{model}/{assay}.csv']))
            if set(scored['assay']) != {assay} or set(scored['model']) != {model}:
                raise ValueError('scored assay/model differs')
            scored = scored.set_index('mutant', verify_integrity=True)
            if not set(scored.index) <= set(normalized.index):
                raise ValueError('score contains unknown normalized identities')
            expected = normalized.loc[scored.index, 'DMS_score'].to_numpy(float)
            labels = scored.dms_score.to_numpy(float)
            if not np.allclose(labels, expected, atol=1e-12, rtol=0, equal_nan=True):
                raise ValueError('score labels differ from normalized labels')
            scores = scored.dllr.to_numpy(float)
            finite = np.isfinite(labels) & np.isfinite(scores)
            rho = float(spearmanr(labels[finite], scores[finite]).statistic)
            historical = float(summary.loc[assay, column])
            rows.append(dict(assay=assay, model=model, n_raw=len(raw),
                             raw_labels_match=raw_labels_match,
                             raw_sequences_match=raw_sequences_match,
                             n_normalized=len(normalized), n_scored=len(scored),
                             n_finite=int(finite.sum()), rho_recomputed=rho,
                             rho_historical=historical, delta=rho-historical,
                             matches=bool(np.isclose(rho, historical, atol=1e-12, rtol=0)),
                             normalized_population_complete=set(scored.index)==set(normalized.index)))
    table = pd.DataFrame(rows)
    args.out.mkdir(parents=True)
    table.to_csv(args.out / 'aggregate_reproduction.csv', index=False)
    inputs = list(paths.values()) + [args.tail, args.summary, Path(__file__)]
    result = dict(status='RECOVERED_TAIL_AGGREGATE_AUDIT', n_assays=39,
                  n_model_assay_comparisons=len(table), n_matched=int(table.matches.sum()),
                  max_abs_delta=float(table.delta.abs().max()),
                  normalized_cross_host_identical=39,
                  n_raw_label_mismatches=int((~table.drop_duplicates('assay').raw_labels_match).sum()),
                  n_raw_sequence_mismatches=int((~table.drop_duplicates('assay').raw_sequences_match).sum()),
                  n_incomplete_score_populations=int((~table.normalized_population_complete).sum()),
                  six_b_scores_recovered_but_not_part_of_two_model_comparison=True,
                  causal_attribution_established=False,
                  limitation='Reproduces local aggregates, not official preprocessing or causes of the gap.',
                  inputs_sha256={str(p):sha(p) for p in inputs})
    (args.out / 'receipt.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')
    print(json.dumps(result,indent=2))


if __name__ == '__main__':
    main()
