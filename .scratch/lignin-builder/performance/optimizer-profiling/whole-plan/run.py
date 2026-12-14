"""Serial multi-seed whole-plan comparisons with explicit, finite job deadlines."""

import hashlib
from importlib.metadata import version
import json
import os
from pathlib import Path
import platform
import subprocess
import sys
import time

ROOT = Path(__file__).resolve().parent
PERFORMANCE = ROOT.parents[1]


def prepare():
    """Build fixed, reachable plans through public chemistry without any UFF."""
    from MakroLyzer.builder_modules.lignin.growth import LigninStrand
    cases = []
    for family, units, source in (
            ('beta', 14, PERFORMANCE / 'scaling-beta-ether/plan-14.json'),
            ('mixed', 16, PERFORMANCE / 'scaling-staged/plan-20.json')):
        raw = json.loads(source.read_text())
        seed = raw['seed']
        strand = LigninStrand(seed['monomer_type'], monomer_id=seed['monomer_id'])
        for step in raw['steps']:
            if len(strand.monomers) + len(step['incoming']) > units:
                break
            strand.add(step['linker'], tuple(t for _, t in step['incoming']),
                       target_id=step['target_id'], start_branch=step['start_branch'])
        assert len(strand.monomers) == units
        path = ROOT / f'plan-{family}{units}.json'
        if not path.exists():
            strand.save(path)
        assert json.loads(path.read_text()) == strand.to_dict()
        cases.append({'family': family, 'units': units, 'plan': path.name,
                      'placement': 'staged' if family == 'mixed' else 'full'})
    branch = LigninStrand('G', monomer_id=1)
    branch.add('beta-O-4', 'G')
    branch.add('beta-O-4', 'S')
    branch.add('biphenyl-ether-4-O-5', 'G', target_id=2, start_branch=True)
    branch.add('4-O-beta', 'H', target_id=4)
    branch.add('beta-O-4', 'G', target_id=3)
    # Reverse ethers leave the new head's beta site available, while its O4 is
    # consumed. Continue that branch through the available beta provider role.
    branch.add('4-O-beta', 'S', target_id=5)
    branch.add('4-O-beta', 'G', target_id=7)
    path = ROOT / 'plan-branched8.json'
    if not path.exists():
        branch.save(path)
    assert json.loads(path.read_text()) == branch.to_dict()
    cases.insert(0, {'family': 'branched', 'units': 8, 'plan': path.name, 'placement': 'full'})
    return cases


def main():
    """Run all declared pairs, retaining failures/timeouts and provenance."""
    cases = prepare()
    env = dict(os.environ, OPENBLAS_NUM_THREADS='1', OMP_NUM_THREADS='1',
               MPLCONFIGDIR='/tmp/makro-optimizer-mpl', XDG_CACHE_HOME='/tmp/makro-optimizer-cache')
    began = time.perf_counter()
    records = []
    sources = list(ROOT.glob('*.py')) + [ROOT.parent / 'guarded/experiment.py', ROOT.parent / 'compare.py']
    protocol = {'cases': cases, 'seeds': [0, 1, 2], 'relaxation': ['global', 'local'],
                'methods': ['native', 'guarded'], 'attempts': 2, 'cap': 500,
                'final_iterations': 1500, 'timeout_seconds_per_job': 90,
                'serial': True, 'threads': 1, 'synthetic': True,
                'python': platform.python_version(),
                'versions': {p: version(p) for p in ('rdkit', 'numpy', 'scipy', 'networkx')},
                'source_sha256': {str(p.relative_to(ROOT.parent)): hashlib.sha256(p.read_bytes()).hexdigest()
                                  for p in sources},
                'plans_sha256': {c['plan']: hashlib.sha256((ROOT / c['plan']).read_bytes()).hexdigest()
                                 for c in cases},
                'parent_provenance': '../provenance.json'}
    for case in cases:
        for seed in (0, 1, 2):
            for mode in ('global', 'local'):
                methods = ('native', 'guarded') if seed % 2 == 0 else ('guarded', 'native')
                for method in methods:
                    name = f"{case['family']}{case['units']}-{mode}-seed{seed}-{method}"
                    output = ROOT / f'{name}.json'
                    manifest = {'protocol': protocol, 'completed': records, 'active': name,
                                'elapsed_seconds': time.perf_counter() - began}
                    (ROOT / 'manifest.json').write_text(json.dumps(manifest, indent=2) + '\n')
                    if not output.exists():
                        command = [sys.executable, str(ROOT / 'replay.py'), str(ROOT / case['plan']),
                                   '--method', method, '--relaxation', mode, '--seed', str(seed),
                                   '--placement', case['placement'], '--attempts', '2', '--cap', '500',
                                   '--timeout', '90', '--output', str(output)]
                        with output.with_suffix('.log').open('x') as stream:
                            result = subprocess.run(command, env=env, stdout=stream, stderr=subprocess.STDOUT,
                                                    timeout=100)
                        assert result.returncode in (0, 1, 124), output.with_suffix('.log')
                    d = json.loads(output.read_text())
                    assert d['status'] in ('complete', 'geometry_failed', 'timed_out'), output
                    entry = dict(case, seed=seed, method=method, relaxation=mode, output=output.name,
                                 status=d['status'], process_seconds=d['process_seconds'],
                                 replay_seconds=d.get('elapsed_seconds'), attempts=len(d.get('attempts', [])))
                    records.append(entry)
                    print(f"{len(records)}/36 {name}: {d['status']} {d['process_seconds']:.2f}s", flush=True)
    (ROOT / 'manifest.json').write_text(json.dumps({'protocol': protocol, 'completed': records,
        'active': None, 'elapsed_seconds': time.perf_counter() - began}, indent=2) + '\n')


if __name__ == '__main__':
    main()
