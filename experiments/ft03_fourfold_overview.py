"""Plot reviewed aggregate interval counts; no sample data or model execution."""
from __future__ import annotations

import argparse
import json
from pathlib import Path

CATEGORIES = (
    ('superior_to_zero', 'Above +0.01', '#387795'),
    ('equivalent_to_zero', 'Inside margin', '#9CBCC9'),
    ('inferior_to_zero', 'Below -0.01', '#CB8361'),
    ('uncertain', 'Uncertain', '#D7DADD'),
    ('not_evaluable', 'Not estimable', '#D9B863'),
)


def load_summary(path: Path) -> dict:
    data = json.loads(path.read_text())
    if (data['margin'] != 0.01 or data['formal_tost'] is not False
            or data['multiplicity_corrected'] is not False or data['seeds'] != [42, 43, 44]):
        raise ValueError('Outside reviewed statistical scope')
    if [r['fold'] for r in data['rows']] != ['random', 'family', 'time', 'genome_clonal']:
        raise ValueError('Expected four folds in reviewed order')
    for row in data['rows']:
        expected_unit = 'cluster_id' if row['fold'] == 'genome_clonal' else 'genome_id'
        if row['primary_unit'] != expected_unit:
            raise ValueError('Wrong primary resampling unit')
        for key in ['graded_tasks', 'comparable_tasks', 'unevaluable_tasks', 'comparisons']:
            if type(row[key]) is not int or row[key] < 0:
                raise ValueError('Invalid denominator')
        if (row['graded_tasks'] != 17
                or row['comparable_tasks'] + row['unevaluable_tasks'] != 17
                or row['comparisons'] != row['comparable_tasks'] * 3):
            raise ValueError('Task and comparison denominators disagree')
        for unit in ['primary', 'ani99']:
            counts = row[unit]
            if (set(counts) != {key for key, _, _ in CATEGORIES}
                    or any(type(v) is not int or v < 0 for v in counts.values())
                    or sum(counts.values()) != row['comparisons']):
                raise ValueError('Invalid interval categories or total')
    return data


def render(data: dict, output: Path) -> None:
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.patches import Patch

    fig, ax = plt.subplots(figsize=(13, 10), facecolor='#FAFAF8')
    ax.set_facecolor('#FAFAF8')
    fig.subplots_adjust(left=0.25, right=0.94, top=0.78, bottom=0.25)
    fig.text(0.05, 0.94, 'FT03 | Four-fold interval summary', fontsize=23, weight='bold')
    fig.text(0.05, 0.90, data['snapshot_date'] + ' | Sealed counts; aggregate audit only', fontsize=12)
    fig.text(0.05, 0.865, '95% percentile intervals relative to the ±0.01 research margin', fontsize=12)
    fig.legend(handles=[Patch(color=c, label=n) for _, n, c in CATEGORIES],
               loc='upper left', bbox_to_anchor=(0.045, 0.84), ncol=5, frameon=False)
    positions, labels = [], []
    for i, row in enumerate(data['rows']):
        for j, unit in enumerate(['primary', 'ani99']):
            y = 10 - i * 3 - j
            positions.append(y)
            label = row['primary_unit'] if unit == 'primary' else 'ANI99'
            labels.append(row['fold'].replace('genome_', '') + ' / ' + label)
            left = 0
            for key, _, color in CATEGORIES:
                n = row[unit][key]
                if n:
                    ax.barh(y, n, left=left, color=color, height=0.7)
                    ax.text(left + n / 2, y, str(n), ha='center', va='center', fontsize=10)
                left += n
            ax.text(left + 0.6, y, 'n=' + str(left), va='center', fontsize=10)
    ax.set_yticks(positions, labels)
    ax.set_xlim(0, max(r['comparisons'] for r in data['rows']) + 6)
    ax.set_xlabel('Paired baseline comparisons (not independent tasks)')
    ax.xaxis.grid(True, alpha=0.2)
    ax.set_axisbelow(True)
    for spine in ax.spines.values():
        spine.set_visible(False)
    notes = [
        'Comparable / graded tasks: random 17/17; family 8/17; time 11/17; clonal 17/17.',
        'Family retains 9 unevaluable tasks; time retains 6. Time ANI99 also has 3 unestimable comparisons.',
        'Two resampling views reuse the same comparisons: do not add their counts or pool folds.',
        'No formal TOST or multiplicity correction; fitted ensembles are conditioned on, not retrained.',
        'Family positives retained under both units share one task with one minority-class sample.',
        'Scope: interval/category audit only; point-estimate, RQ5 and final report checks remain separate.',
    ]
    for i, note in enumerate(notes):
        fig.text(0.05, 0.19 - i * 0.028, note, fontsize=10)
    try:
        with output.open('xb') as stream:
            fig.savefig(stream, format='png', dpi=180, facecolor=fig.get_facecolor())
    finally:
        plt.close(fig)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--summary', type=Path, default=Path(__file__).resolve().parents[1]
                        / 'docs/ft03_interval_counts_2026-11-19.json')
    action = parser.add_mutually_exclusive_group(required=True)
    action.add_argument('--out', type=Path)
    action.add_argument('--check-only', action='store_true')
    args = parser.parse_args()
    summary = load_summary(args.summary)
    if args.check_only:
        print('Aggregate scope and denominators valid')
    else:
        render(summary, args.out)
