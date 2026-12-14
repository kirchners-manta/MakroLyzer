"""Summarize guarded snapshot experiments and check their scientific contracts."""

import argparse
import csv
import hashlib
from importlib.metadata import version
import json
from pathlib import Path
import pickle
import statistics
import sys

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from analyze import aligned_rmsd
from compare import coordinates, gradient_check, make_field
from experiment import native_first

ROOT = Path(__file__).resolve().parent


def main():
    """Verify repeatability/gradients and write paired costs, coordinates and plots."""
    parser = argparse.ArgumentParser()
    parser.add_argument('--candidate', choices=('recover', 'hybrid'), default='recover')
    args = parser.parse_args()
    candidate = args.candidate
    rows = []
    phase_checks = []
    for snapshot in sorted(ROOT.parent.glob('*/*.pkl')):
        endpoints = {}
        pair = {}
        with snapshot.open('rb') as stream:
            saved = pickle.load(stream)
        graph = saved['graph']
        moving_ids = saved['kwargs'].get('movable_nodes')
        moving = np.array([moving_ids is None or n in moving_ids for n in graph])
        candidate_data = None
        for policy in ('native', candidate):
            records = [json.loads(p.read_text()) for p in
                       sorted(ROOT.glob(f'{snapshot.stem}-{policy}-r*.json'))]
            assert len(records) == 3
            data = records[0]
            assert len({d['final_validation']['valid'] for d in records}) == 1
            endpoints[policy] = np.load(ROOT / f'{snapshot.stem}-{policy}-r0.npz')
            previous = np.load(ROOT.parent / f'{snapshot.stem}-native-r0.npz')
            for index in range(3):
                repeat = np.load(ROOT / f'{snapshot.stem}-{policy}-r{index}.npz')
                for stage in ('initial', 'intermediate', 'final'):
                    assert np.array_equal(repeat[stage], endpoints[policy][stage]), 'Nonrepeatable endpoint'
                    if policy == 'native':
                        assert np.array_equal(repeat[stage], previous[stage]), 'Native control drifted'
            assert np.array_equal(endpoints[policy]['initial'], previous['initial'])
            assert np.array_equal(endpoints[policy]['intermediate'][~moving], coordinates(graph)[~moving])
            row = {'name': snapshot.stem, 'policy': policy,
                   'first_median_seconds': statistics.median(d['first_seconds'] for d in records),
                   'final_median_seconds': statistics.median(d['final_seconds'] for d in records),
                   'recovery_median_seconds': statistics.median(d['recovery_seconds'] for d in records),
                   'total_median_seconds': statistics.median(d['total_seconds'] for d in records),
                   'total_min_seconds': min(d['total_seconds'] for d in records),
                   'total_max_seconds': max(d['total_seconds'] for d in records),
                   'valid': data['final_validation']['valid'], 'fallback': data['fallback'],
                   'final_energy': data['final_optimization']['final_energy'],
                   'final_rg_angstrom': data['final_rg_angstrom']}
            if policy == candidate:
                candidate_data = data
                row['prepared_recovery'] = 'prepared_recovery' in data['first_pass']
                row['native_over_candidate_total_ratio'] = pair['native']['total_median_seconds'] / row['total_median_seconds']
                row['aligned_final_rmsd_angstrom'] = aligned_rmsd(endpoints['native']['final'],
                                                                  endpoints[candidate]['final'])
            rows.append(row)
            pair[policy] = row
        # Reconstruct preparation separately, so derivative checking is excluded
        # from timing. The same 20 native iterations produce the actual SciPy
        # starting point; neither inputs nor chemistry are altered for the check.
        stages = [('selected_intermediate', endpoints[candidate]['intermediate'])]
        if candidate == 'hybrid' or 'prepared_recovery' in candidate_data['first_pass']:
            prepared, _ = native_first(graph, endpoints[candidate]['initial'], moving,
                                       min(20, saved['max_iterations']))
            stages.insert(0, ('prepared', prepared))
        for stage, xyz in stages:
            molecule, field = make_field(graph, xyz, moving)
            check = gradient_check(field, xyz, moving)
            phase_checks.append(dict(name=snapshot.stem, stage=stage, **check))
    columns = list(dict.fromkeys(k for row in rows for k in row))
    with (ROOT / f'{candidate}-summary.csv').open('w') as stream:
        writer = csv.DictWriter(stream, fieldnames=columns)
        writer.writeheader()
        writer.writerows(rows)
    (ROOT / f'{candidate}-phase-gradient-checks.json').write_text(json.dumps(phase_checks, indent=2) + '\n')
    lines = [f'| Snapshot | Native total (s) | {candidate} total (s) | Native/candidate final valid | Native fallback |',
             '|---|---:|---:|---|---|']
    for a, b in zip(rows[::2], rows[1::2]):
        lines.append(f"| {a['name']} | {a['total_median_seconds']:.3f} | "
                     f"{b['total_median_seconds']:.3f} | {a['valid']} / {b['valid']} | {b['fallback']} |")
    (ROOT / f'{candidate}-table.md').write_text('\n'.join(lines) + '\n')
    sources = list(ROOT.glob('*.py'))
    provenance = {'versions': {p: version(p) for p in ('rdkit', 'numpy', 'scipy', 'networkx')},
                  'threads': 1, 'capture_seed': 0, 'timing_repeats': 3,
                  'source_sha256': {p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in sources},
                  'parent_provenance': '../provenance.json',
                  'native_controls_bitwise_match_parent': True}
    (ROOT / f'{candidate}-provenance.json').write_text(json.dumps(provenance, indent=2) + '\n')

    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    fig, axis = plt.subplots(figsize=(10, 5), constrained_layout=True)
    x = np.arange(6)
    for policy, shift, color in (('native', -0.18, '#5276a4'), (candidate, 0.18, '#d58b39')):
        selected = [r for r in rows if r['policy'] == policy]
        axis.bar(x + shift, [r['first_median_seconds'] for r in selected], 0.36,
                 color=color, label='Native first pass' if policy == 'native' else 'Guarded first pass')
        axis.bar(x + shift, [r['final_median_seconds'] + r['recovery_median_seconds'] for r in selected],
                 0.36, bottom=[r['first_median_seconds'] for r in selected], color=color, alpha=0.35)
        for i, row in enumerate(selected):
            if not row['valid']:
                axis.text(i + shift, row['total_median_seconds'] + .1, 'FAIL',
                          color='#a52222', ha='center', fontweight='bold')
    axis.set_xticks(x, [r['name'].replace('-seed0', '') for r in rows[::2]], rotation=35, ha='right')
    axis.set_ylabel('Median seconds; native final pass/recovery pale')
    axis.set_title('Conditional recovery: captured UFF inputs')
    axis.legend(loc='upper left', fontsize=9)
    for suffix in ('png', 'svg'):
        fig.savefig(ROOT / f'{candidate}-comparison.{suffix}', dpi=160)
    print('\n'.join(lines))


if __name__ == '__main__':
    main()
