"""Summarize controlled snapshot timings without claiming whole-build speedups."""

import csv
import hashlib
from importlib.metadata import version
import json
from pathlib import Path
import platform
import statistics
import subprocess

import numpy as np

ROOT = Path(__file__).resolve().parent


def aligned_rmsd(a, b):
    """Return atom-matched RMSD after translation/proper rotation, in Angstrom."""
    a = a - a.mean(axis=0)
    b = b - b.mean(axis=0)
    u, _, vt = np.linalg.svd(a.T @ b)
    correction = np.eye(3)
    correction[-1, -1] = np.linalg.det(u @ vt)
    return float(np.sqrt(np.mean(np.sum((a @ (u @ correction @ vt) - b) ** 2, axis=1))))


def main():
    """Write reproducible tables, solver component figures and code provenance."""
    snapshots = sorted(ROOT.glob('*/*.pkl'))
    for path in ROOT.glob('*/manifest.json'):
        manifest = json.loads(path.read_text())
        assert hashlib.sha256(Path(manifest['source']).read_bytes()).hexdigest() == manifest['source_sha256']
        for item in manifest['snapshots']:
            data = (path.parent / (item['name'] + '.pkl')).read_bytes()
            assert hashlib.sha256(data).hexdigest() == item['sha256']
    rows = []
    components = []
    for snapshot in snapshots:
        group = {}
        for method in ('native', 'lbfgsb'):
            records = [json.loads(p.read_text()) for p in
                       sorted(ROOT.glob(f'{snapshot.stem}-{method}-r*.json'))]
            assert len(records) == 3
            profile = json.loads((ROOT / f'profile-{snapshot.stem}-{method}-r0.json').read_text())
            reference = np.load(ROOT / f'{snapshot.stem}-{method}-r0.npz')
            profiled = np.load(ROOT / f'profile-{snapshot.stem}-{method}-r0.npz')
            for stage in ('initial', 'intermediate', 'final'):
                assert np.array_equal(reference[stage], profiled[stage]), 'Instrumentation altered results'
            # Timing repeats reuse the same input; they are not independent
            # samples of chemistry or evidence for a population success rate.
            assert len({r['final_validation']['valid'] for r in records}) == 1
            med = lambda key: statistics.median(r[key] for r in records)
            result = records[0]
            row = {'name': snapshot.stem, 'method': method,
                   'atoms': result['atoms'], 'movable_atoms': result['movable_atoms'],
                   'solver_median_seconds': med('solver_seconds'),
                   'solver_min_seconds': min(r['solver_seconds'] for r in records),
                   'solver_max_seconds': max(r['solver_seconds'] for r in records),
                   'final_median_seconds': med('native_final_seconds'),
                   'total_median_seconds': statistics.median(
                       r['setup_seconds'] + r['solver_seconds'] + r['native_final_seconds'] for r in records),
                   'final_valid': result['final_validation']['valid'],
                   'solver_status': result['status'],
                   'solver_message': result['message'],
                   'intermediate_energy': result['intermediate_energy'],
                   'intermediate_grad_inf': result['intermediate_grad_inf'],
                   'final_energy': result['final_optimization']['final_energy'],
                   'final_grad_inf': records[-1]['final_grad_inf'],
                   'final_grad_rms': records[-1]['final_grad_rms'],
                   'final_rg_angstrom': result['final_rg_angstrom'],
                   'peak_solver_rss_growth_kib': statistics.median(
                       r['peak_rss_after_solver_kib'] - r['peak_rss_before_solver_kib'] for r in records),
                   'gradient_scaled_error': records[-1]['correctness']['max_scaled_error']}
            rows.append(row)
            group[method] = row
            counts = profile['native_profile']
            field_seconds = counts['energy_seconds'] + counts['gradient_seconds']
            components.append(dict(name=snapshot.stem, method=method, **counts,
                                   solver_seconds=profile['solver_seconds'],
                                   field_fraction=field_seconds / profile['solver_seconds'],
                                   remaining_seconds=profile['solver_seconds'] - field_seconds))
        a = np.load(ROOT / f'{snapshot.stem}-native-r0.npz')['final']
        b = np.load(ROOT / f'{snapshot.stem}-lbfgsb-r0.npz')['final']
        group['lbfgsb']['aligned_rmsd_angstrom'] = aligned_rmsd(a, b)
        group['lbfgsb']['solver_speed_factor'] = (group['native']['solver_median_seconds'] /
                                                 group['lbfgsb']['solver_median_seconds'])
        group['lbfgsb']['total_speed_factor'] = (group['native']['total_median_seconds'] /
                                                group['lbfgsb']['total_median_seconds'])
    columns = list(dict.fromkeys(k for row in rows for k in row))
    with (ROOT / 'summary.csv').open('w') as stream:
        writer = csv.DictWriter(stream, fieldnames=columns)
        writer.writeheader()
        writer.writerows(rows)
    (ROOT / 'components.json').write_text(json.dumps(components, indent=2) + '\n')

    lines = ['| Snapshot | Atoms / movable | Solver native / alternative (s) | '
             'With final pass native / alternative (s) | Final valid native / alternative |',
             '|---|---:|---:|---:|---|']
    for a, b in zip(rows[::2], rows[1::2]):
        lines.append(f"| {a['name']} | {a['atoms']} / {a['movable_atoms']} | "
                     f"{a['solver_median_seconds']:.3f} / {b['solver_median_seconds']:.3f} | "
                     f"{a['total_median_seconds']:.3f} / {b['total_median_seconds']:.3f} | "
                     f"{a['final_valid']} / {b['final_valid']} |")
    (ROOT / 'table.md').write_text('\n'.join(lines) + '\n')

    project = ROOT.parents[3]
    sources = list((project / 'polymer_analysis/src/MakroLyzer/builder_modules/lignin').rglob('*.py'))
    sources += [project / 'polymer_analysis/src/MakroLyzer/builder_modules/globalHelpers.py']
    sources += list(ROOT.glob('*.py')) + [ROOT / 'uff_counts.cpp']
    provenance = {'python': platform.python_version(),
                  'versions': {p: version(p) for p in ('rdkit', 'scipy', 'numpy', 'networkx')},
                  'git': subprocess.check_output(['git', 'rev-parse', 'HEAD'], text=True).strip(),
                  'threads': {'OPENBLAS_NUM_THREADS': 1, 'OMP_NUM_THREADS': 1},
                  'timing_repeats': 3, 'independent_capture_seed': 0,
                  'perf': 'Unavailable: kernel.perf_event_paranoid=4',
                  'source_sha256': {str(p.relative_to(project)): hashlib.sha256(p.read_bytes()).hexdigest()
                                    for p in sources}}
    import rdkit
    native_library, = (Path(rdkit.__file__).resolve().parent.parent / 'rdkit.libs').glob(
        'libRDKitForceField-*.so*')
    provenance['native_library'] = str(native_library)
    provenance['native_library_sha256'] = hashlib.sha256(native_library.read_bytes()).hexdigest()
    (ROOT / 'provenance.json').write_text(json.dumps(provenance, indent=2) + '\n')

    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    fig, axes = plt.subplots(1, 2, figsize=(13, 5), constrained_layout=True)
    labels = [r['name'].replace('-seed0', '') for r in rows[::2]]
    x = np.arange(len(labels))
    for method, offset, color in (('native', -0.18, '#5276a4'), ('lbfgsb', 0.18, '#d58b39')):
        selected = [r for r in rows if r['method'] == method]
        axes[0].bar(x + offset, [r['solver_median_seconds'] for r in selected], 0.36,
                    color=color, label=method)
        axes[0].bar(x + offset, [r['final_median_seconds'] for r in selected], 0.36,
                    bottom=[r['solver_median_seconds'] for r in selected], color=color,
                    alpha=0.35)
        for index, row in enumerate(selected):
            if not row['final_valid']:
                height = row['solver_median_seconds'] + row['final_median_seconds']
                axes[0].text(index + offset, height + 0.1, 'FAIL', ha='center',
                             color='#a52222', fontsize=9, fontweight='bold')
    axes[0].set_title('Snapshot solver + native final pass (pale)')
    axes[0].set_ylabel('Median seconds; failures also shown')
    axes[0].legend()
    selected = [r for r in components if r['method'] == 'native']
    bottom = np.zeros(len(selected))
    for key, label, color in (('energy_seconds', 'UFF energy', '#5276a4'),
                              ('gradient_seconds', 'UFF gradient', '#6aab88'),
                              ('remaining_seconds', 'Other minimizer work', '#d58b39')):
        values = np.array([r[key] for r in selected])
        axes[1].bar(x, values, bottom=bottom, color=color, label=label)
        bottom += values
    axes[1].set_title('Native intermediate pass: instrumented components')
    axes[1].set_ylabel('Seconds (one diagnostic repeat)')
    axes[1].legend()
    for axis in axes:
        axis.set_xticks(x, labels, rotation=40, ha='right')
    for suffix in ('png', 'svg'):
        fig.savefig(ROOT / f'comparison.{suffix}', dpi=160)
    print('\n'.join(lines))


if __name__ == '__main__':
    main()
