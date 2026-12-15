"""Report whole-plan acceptance, all attempted work and matched conformations."""

import csv
import hashlib
import json
from pathlib import Path
import statistics
import sys

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from analyze import aligned_rmsd

ROOT = Path(__file__).resolve().parent


def load_runs():
    """Load only declared jobs, verifying source plans and accepted final records."""
    manifest = json.loads((ROOT / 'manifest.json').read_text())
    assert manifest['active'] is None, 'Wait for all timing jobs to finish'
    assert len(manifest['completed']) == 36
    for name, digest in manifest['protocol']['source_sha256'].items():
        assert hashlib.sha256((ROOT.parent / name).read_bytes()).hexdigest() == digest, name
    for name, digest in manifest['protocol']['plans_sha256'].items():
        assert hashlib.sha256((ROOT / name).read_bytes()).hexdigest() == digest
    rows = []
    for entry in manifest['completed']:
        d = json.loads((ROOT / entry['output']).read_text())
        if d['status'] == 'complete':
            assert d['final_topology_verified'] and d['input_unchanged']
            assert d['final_optimization']['converged'] is True
            assert d['final_optimization'].get('scope', 'global') == 'global'
            if d['method'] == 'guarded':
                assert d['final_optimization']['max_iterations'] == 1500
        calls = [c for a in d.get('attempts', []) for c in a.get('backend_calls', [])]
        # A timeout also retains the active attempt's latest sidecar separately.
        if d['status'] == 'timed_out':
            calls += d.get('backend_calls', [])
        rows.append(dict(entry, replay_seconds=d.get('elapsed_seconds'),
                         final_energy=d.get('final_energy'),
                         rg_angstrom=d.get('final_radius_of_gyration_angstrom'),
                         optimizer_calls=len(calls),
                         completed_attempts=sum('seconds' in a for a in d.get('attempts', [])),
                         prepared_trials=sum(t.get('policy') == 'prep' for c in calls for t in c['trials']),
                         native_fallbacks=sum('native_fallback_reason' in c for c in calls),
                         strain_retries=sum(any(t.get('noise_scale') == .01 for t in c['trials']) for c in calls),
                         final_recoveries=sum(bool(c.get('final_recovery')) for c in calls),
                         placement_seconds=sum(c.get('seconds', 0) for c in calls if c['stage'] == 'placement'),
                         growth_seconds=sum(c.get('seconds', 0) for c in calls if c['stage'] == 'relaxation'),
                         final_seconds=sum(c.get('seconds', 0) for c in calls if c['stage'] == 'final')))
    return manifest, rows


def write_csv(name, rows):
    """Write a rectangular table, preserving undefined censored measurements."""
    columns = list(dict.fromkeys(k for row in rows for k in row))
    with (ROOT / name).open('w') as stream:
        writer = csv.DictWriter(stream, fieldnames=columns)
        writer.writeheader()
        writer.writerows(rows)


def main():
    """Separate matched successful speed comparisons from failed/censored work."""
    manifest, rows = load_runs()
    write_csv('runs.csv', rows)
    pairs = []
    groups = []
    for case in manifest['protocol']['cases']:
        for mode in ('global', 'local'):
            selected = [r for r in rows if r['family'] == case['family'] and r['relaxation'] == mode]
            for method in ('native', 'guarded'):
                subset = [r for r in selected if r['method'] == method]
                accepted = [r for r in subset if r['status'] == 'complete']
                groups.append({'family': case['family'], 'units': case['units'], 'relaxation': mode,
                               'method': method, 'accepted': len(accepted),
                               'failed': sum(r['status'] == 'geometry_failed' for r in subset),
                               'timed_out': sum(r['status'] == 'timed_out' for r in subset),
                               'accepted_wall_median_seconds': statistics.median(
                                   r['process_seconds'] for r in accepted) if accepted else None,
                               'accepted_replay_median_seconds': statistics.median(
                                   r['replay_seconds'] for r in accepted) if accepted else None,
                               'all_work_wall_seconds': sum(r['process_seconds'] for r in subset),
                               'attempts_started': sum(r['attempts'] for r in subset),
                               'native_fallbacks': sum(r['native_fallbacks'] for r in subset),
                               'prepared_trials': sum(r['prepared_trials'] for r in subset),
                               'final_recoveries': sum(r['final_recoveries'] for r in subset)})
            for seed in (0, 1, 2):
                a = next(r for r in selected if r['seed'] == seed and r['method'] == 'native')
                b = next(r for r in selected if r['seed'] == seed and r['method'] == 'guarded')
                pair = {'family': case['family'], 'units': case['units'], 'relaxation': mode,
                        'seed': seed, 'native_status': a['status'], 'guarded_status': b['status'],
                        'native_wall_seconds': a['process_seconds'],
                        'guarded_wall_seconds': b['process_seconds'],
                        'native_attempts': a['attempts'], 'guarded_attempts': b['attempts']}
                if a['status'] == b['status'] == 'complete':
                    native = np.load((ROOT / a['output']).with_suffix('.npz'))
                    guarded = np.load((ROOT / b['output']).with_suffix('.npz'))
                    assert np.array_equal(native['atom_ids'], guarded['atom_ids'])
                    pair.update(guarded_over_native_wall=b['process_seconds'] / a['process_seconds'],
                                guarded_over_native_replay=b['replay_seconds'] / a['replay_seconds'],
                                energy_difference_kcal_mol=b['final_energy'] - a['final_energy'],
                                rg_ratio=b['rg_angstrom'] / a['rg_angstrom'],
                                aligned_rmsd_angstrom=aligned_rmsd(native['xyz'], guarded['xyz']))
                pairs.append(pair)
    write_csv('groups.csv', groups)
    write_csv('pairs.csv', pairs)
    lines = ['| Family | Mode | Solver | Accepted | Failed | Timeout | Accepted median replay (s) | All process work (s) |',
             '|---|---|---|---:|---:|---:|---:|---:|']
    for g in groups:
        value = g['accepted_replay_median_seconds']
        shown = f'{value:.3f}' if value is not None else '—'
        lines.append(f"| {g['family']}{g['units']} | {g['relaxation']} | {g['method']} | "
                     f"{g['accepted']}/3 | {g['failed']} | {g['timed_out']} | {shown} | "
                     f"{g['all_work_wall_seconds']:.3f} |")
    (ROOT / 'table.md').write_text('\n'.join(lines) + '\n')
    matched = [p for p in pairs if 'guarded_over_native_wall' in p]
    verdict = {'jobs': len(rows), 'matched_successes': len(matched),
               'regressions': [p for p in pairs if p['native_status'] == 'complete' and p['guarded_status'] != 'complete'],
               'rescues': [p for p in pairs if p['native_status'] != 'complete' and p['guarded_status'] == 'complete'],
               'matched_wall_ratio_median': statistics.median(p['guarded_over_native_wall'] for p in matched) if matched else None}
    verdict['total_wall_seconds'] = {m: sum(r['process_seconds'] for r in rows if r['method'] == m)
                                     for m in ('native', 'guarded')}
    verdict['attempts_started'] = {m: sum(r['attempts'] for r in rows if r['method'] == m)
                                   for m in ('native', 'guarded')}
    verdict['stage_seconds'] = {m: {s: sum(r[s + '_seconds'] for r in rows if r['method'] == m)
                                   for s in ('placement', 'growth', 'final')}
                                for m in ('native', 'guarded')}
    (ROOT / 'verdict.json').write_text(json.dumps(verdict, indent=2) + '\n')

    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    fig, axes = plt.subplots(1, 2, figsize=(13, 5), constrained_layout=True)
    for method, color, shift in (('native', '#5276a4', -.18), ('guarded', '#d58b39', .18)):
        chosen = [g for g in groups if g['method'] == method]
        x = np.arange(len(chosen))
        axes[0].bar(x + shift, [g['all_work_wall_seconds'] for g in chosen], .36,
                    label=method, color=color)
        axes[1].bar(x + shift, [g['attempts_started'] for g in chosen], .36, label=method, color=color)
    labels = [g['family'] + str(g['units']) + '\n' + g['relaxation'] for g in groups if g['method'] == 'native']
    axes[0].set_ylabel('Total process seconds across all three seeds')
    axes[0].set_title('All work, including failed attempts/timeouts')
    axes[1].set_ylabel('Total strand attempts across three seeds')
    axes[1].set_yticks(range(6))
    axes[1].set_title('Attempts required; all jobs ultimately accepted')
    for axis in axes:
        axis.set_xticks(np.arange(len(labels)), labels, rotation=25, ha='right')
        axis.legend()
    for suffix in ('png', 'svg'):
        fig.savefig(ROOT / f'comparison.{suffix}', dpi=160)
    (ROOT / 'analysis-provenance.json').write_text(json.dumps({
        'analysis_sha256': hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        'manifest_sha256': hashlib.sha256((ROOT / 'manifest.json').read_bytes()).hexdigest(),
        'source_and_plan_hashes_verified': True}, indent=2) + '\n')
    print('\n'.join(lines))
    print(json.dumps(verdict, indent=2))


if __name__ == '__main__':
    main()
