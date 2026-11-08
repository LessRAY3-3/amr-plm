#!/usr/bin/env python3
"""Link the published CCRE appendix to ENA without evaluating any predictions.

Use the bundled spreadsheet runtime (openpyxl) for read-only XLSX extraction.
Original cell values remain in the source workbook; identity and AST are emitted
separately so a later prediction process need not read any outcomes.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
from collections import Counter, defaultdict
from pathlib import Path


def normalise_sir(value):
    """Primary binary definition is R vs S; I and missing are not negative."""
    value = str(value or '').strip().upper()
    if value == 'R':
        return '1', 'OK'
    if value == 'S':
        return '0', 'OK'
    if value == 'I':
        return '', 'EXCLUDE_I'
    if value in ('', '-', 'NA', 'N/A', 'NOT TESTED', 'MISSING'):
        return '', 'MISSING_AST'
    raise ValueError(f'unrecognised S/I/R value: {value!r}')


def write_csv(path, rows, fields):
    with path.open('x', newline='') as stream:
        writer = csv.DictWriter(stream, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


def link_rows(rows, ena_rows, overlap_rows):
    ena = defaultdict(list)
    for row in ena_rows:
        ena[row['run_accession']].append(row)
    overlap = {row['sample_accession']: row for row in overlap_rows}
    identities, outcomes = [], []
    seen = set()
    for row in rows:
        run = row['Run accession']
        if run in seen:
            raise ValueError(f'duplicate run in appendix: {run}')
        seen.add(run)
        matches = ena[run]
        reasons = []
        if len(matches) != 1:
            reasons.append('UNRESOLVED_ENA_LINK')
        match = matches[0] if len(matches) == 1 else {}
        if match.get('scientific_name') != 'Escherichia coli':
            reasons.append('SPECIES_REQUIRES_SEQUENCE_CONFIRMATION')
        flag = str(row['Possible duplicate (removed in SNP analysis)'] or '').strip()
        if flag not in ('-', 'Yes'):
            raise ValueError(f'unexpected duplicate flag: {flag}')
        if flag == 'Yes':
            reasons.append('EXCLUDE_POSSIBLE_PATIENT_DUPLICATE')
        sample = match.get('sample_accession', '')
        old = overlap.get(sample)
        if old is None:
            reasons.append('UNRESOLVED_EXPOSURE_SCREEN')
        elif old['old_genome_ids']:
            reasons.append('EXCLUDE_KNOWN_EXPOSURE')
        identity = {'isolate_id': row['Sample name'], 'run_accession': run,
            'sample_accession': sample, 'ena_species': match.get('scientific_name', ''),
            'hospital': row['Hospital code (CCRE survey)'],
            'st': row['ST (Enterobase)'], 'duplicate_flag': flag,
            'metadata_qc': ';'.join(reasons) or 'PASS_METADATA_ONLY',
            'sequence_qc': 'NOT_RUN', 'independent_accepted': False}
        identities.append(identity)
        for drug in ('Ertapenem', 'Imipenem', 'Meropenem'):
            raw = row[f'S/I/R (PHAS interpretation)_{drug}']
            label, status = normalise_sir(raw)
            outcomes.append({'isolate_id': identity['isolate_id'], 'drug': drug.lower(),
                'reported_sir': raw or '', 'label_r_vs_s': label, 'ast_status': status,
                'metadata_qc': identity['metadata_qc'],
                'mic': '' if row.get(f'MIC_{drug}') is None else row[f'MIC_{drug}'],
                'zone_diameter': '' if row.get(f'Zone diameter_{drug}') is None else row[f'Zone diameter_{drug}'],
                'interpretation_source': 'published PHAS interpretation; no breakpoint reinterpretation'})
    return identities, outcomes


def self_check():
    import external_validation_intake as intake
    import sys
    ccre = sys.modules[__name__]
    def test_identity_uses_accessions_not_project_or_strain():
        row = {'biosample_accession': 'ERS1234;SAMN5678', 'assembly_accession': 'GCF_123456789.1',
               'sra_accession': 'ERR9876', 'bioproject_accession': 'PRJEB39943',
               'genome_name': 'Escherichia coli SAMEA9999'}
        assert intake.aliases(row) == {'ERS1234', 'SAMN5678', 'GCF_123456789.1', 'ERR9876'}
        assert intake.aliases({'assembly_accession': 'GCA_123456789.2'}) == {'GCA_123456789.2'}


    def test_sir_does_not_turn_missing_or_i_into_s(value, expected):
        assert ccre.normalise_sir(value) == expected


    def test_unknown_phenotype_fails():
        try:
            ccre.normalise_sir('resistant by gene prediction')
        except ValueError:
            return
        raise AssertionError('unknown phenotype accepted')


    def synthetic_row():
        row = {'Run accession': 'ERR1', 'Sample name': 'A1',
               'Possible duplicate (removed in SNP analysis)': '-',
               'Hospital code (CCRE survey)': 'H1', 'ST (Enterobase)': 131}
        for drug in ('Ertapenem', 'Imipenem', 'Meropenem'):
            row[f'S/I/R (PHAS interpretation)_{drug}'] = 'S'
            row[f'MIC_{drug}'] = 0
        return row


    def test_unmatched_metadata_never_independent_and_zero_preserved():
        identities, outcomes = ccre.link_rows([synthetic_row()], [], [])
        assert identities[0]['independent_accepted'] is False
        assert 'UNRESOLVED_ENA_LINK' in identities[0]['metadata_qc']
        assert outcomes[0]['mic'] == 0


    def test_duplicate_patient_species_conflict_and_old_exposure_all_reported():
        row = synthetic_row()
        row['Possible duplicate (removed in SNP analysis)'] = 'Yes'
        ena = [{'run_accession': 'ERR1', 'sample_accession': 'SAMEA1',
                'scientific_name': 'Klebsiella pneumoniae'}]
        old = [{'sample_accession': 'SAMEA1', 'old_genome_ids': '562.123'}]
        identities, _ = ccre.link_rows([row], ena, old)
        status = identities[0]['metadata_qc']
        assert all(s in status for s in ['SPECIES_REQUIRES_SEQUENCE_CONFIRMATION',
            'EXCLUDE_POSSIBLE_PATIENT_DUPLICATE', 'EXCLUDE_KNOWN_EXPOSURE'])
        try:
            ccre.link_rows([row, row], ena, old)
        except ValueError:
            return
        raise AssertionError('duplicate run accepted')


    def test_metadata_pass_still_not_independence():
        ena = [{'run_accession': 'ERR1', 'sample_accession': 'SAMEA1',
                'scientific_name': 'Escherichia coli'}]
        old = [{'sample_accession': 'SAMEA1', 'old_genome_ids': ''}]
        identities, _ = ccre.link_rows([synthetic_row()], ena, old)
        assert identities[0]['metadata_qc'] == 'PASS_METADATA_ONLY'
        assert identities[0]['sequence_qc'] == 'NOT_RUN'
        assert identities[0]['independent_accepted'] is False

    test_identity_uses_accessions_not_project_or_strain()
    for value, expected in [('R', ('1', 'OK')), ('S', ('0', 'OK')),
        ('I', ('', 'EXCLUDE_I')), (None, ('', 'MISSING_AST')),
        ('Missing', ('', 'MISSING_AST'))]:
        test_sir_does_not_turn_missing_or_i_into_s(value, expected)
    test_unknown_phenotype_fails()
    test_unmatched_metadata_never_independent_and_zero_preserved()
    test_duplicate_patient_species_conflict_and_old_exposure_all_reported()
    test_metadata_pass_still_not_independence()
    print('SELF-CHECK OK')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--self-check', action='store_true')
    parser.add_argument('--root', type=Path, default=Path('results/external_validation_20261108'))
    parser.add_argument('--identity-audit', type=Path)
    parser.add_argument('--feasibility', type=Path, default=Path('results/external_validation_feasibility_20261108'))
    args = parser.parse_args()
    if args.self_check:
        self_check()
        return
    if args.identity_audit is None:
        parser.error('--identity-audit required for actual data')
    import openpyxl
    path = args.root / 'raw/ccre/mmc2.xlsx'
    book = openpyxl.load_workbook(path, read_only=True, data_only=True)
    sheet = book['Sheet1']
    iterator = sheet.iter_rows(values_only=True)
    headers = list(next(iterator))
    if len(headers) != len(set(headers)):
        raise ValueError('duplicate workbook headers')
    rows = [dict(zip(headers, row)) for row in iterator]
    ena = []
    for study in ('PRJEB39943', 'PRJEB51224'):
        with (args.feasibility / f'{study}.tsv').open() as stream:
            ena.extend(csv.DictReader(stream, delimiter='\t'))
    with (args.identity_audit / 'candidate_identity_screen.csv').open() as stream:
        overlap = list(csv.DictReader(stream))
    identities, outcomes = link_rows(rows, ena, overlap)
    dest = args.root / 'ccre_linkage'
    dest.mkdir(exist_ok=False)
    write_csv(dest / 'identity_qc.csv', identities, list(identities[0]))
    write_csv(dest / 'secondary_ast.csv', outcomes, list(outcomes[0]))
    primary_present = any('piperacillin' in h.lower() or 'tazobactam' in h.lower() for h in headers)
    report = {'source_url': 'https://ars.els-cdn.com/content/image/1-s2.0-S2666524725002496-mmc2.xlsx',
        'source_sha256': hashlib.sha256(path.read_bytes()).hexdigest(),
        'n_rows': len(rows), 'metadata_qc': dict(Counter(r['metadata_qc'] for r in identities)),
        'primary_piptazo_ast_present': primary_present,
        'primary_evaluable': 0 if not primary_present else 'REQUIRES_LABEL_MAPPING',
        'secondary_ertapenem_status_after_metadata_qc': dict(Counter(r['ast_status'] for r in outcomes
            if r['drug'] == 'ertapenem' and r['metadata_qc'] == 'PASS_METADATA_ONLY')),
        'performance_computed': False, 'independent_cohort_accepted': False,
        'reason': 'Missing primary AST; sequence identity and feature/model contracts are not cleared.',
        'data_contact': 'Appendix headers/first two rows seen before binary extraction rules; all secondary AST now parsed. No predictions joined. Not pristine blind intake.'}
    (dest / 'report.json').write_text(json.dumps(report, indent=2) + '\n')
    print(json.dumps(report, indent=2))


if __name__ == '__main__':
    main()
