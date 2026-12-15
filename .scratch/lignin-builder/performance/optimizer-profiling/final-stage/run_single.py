"""Test the uninterrupted final policy, sharing the just-measured native controls."""

import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
import time

ROOT = Path(__file__).resolve().parent
BASE = ROOT / 'whole-results'
OUT = ROOT / 'single-results'


def main():
    """Run eighteen new guarded jobs without discarding/relabeling native effort."""
    OUT.mkdir(exist_ok=True)
    base = json.loads((BASE / 'manifest.json').read_text())
    assert base['active'] is None
    protocol = dict(base['protocol'], final_policy='single3000',
                    native_control_source='../whole-results', controls_reused=True,
                    parent_provenance='../../provenance.json')
    sources = list(ROOT.glob('*.py')) + [ROOT.parent / 'whole-plan/backend.py',
        ROOT.parent / 'whole-plan/replay.py', ROOT.parent / 'guarded/experiment.py', ROOT.parent / 'compare.py']
    protocol['source_sha256'] = {str(p.relative_to(ROOT.parent)): hashlib.sha256(p.read_bytes()).hexdigest()
                                 for p in sources}
    snapshots = OUT / 'source-snapshots'
    snapshots.mkdir(exist_ok=True)
    for path in sources:
        data = path.read_bytes()
        (snapshots / (hashlib.sha256(data).hexdigest() + '.py')).write_bytes(data)
    for case in protocol['cases']:
        path = OUT / case['plan']
        data = (BASE / case['plan']).read_bytes()
        if not path.exists():
            path.write_bytes(data)
        assert path.read_bytes() == data
    env = dict(os.environ, OPENBLAS_NUM_THREADS='1', OMP_NUM_THREADS='1',
               MPLCONFIGDIR='/tmp/makro-optimizer-mpl', XDG_CACHE_HOME='/tmp/makro-optimizer-cache')
    records = []
    for entry in base['completed']:
        output = OUT / entry['output']
        if entry['method'] == 'native':
            for suffix in ('.json', '.npz', '.log'):
                source = (BASE / entry['output']).with_suffix(suffix)
                if source.exists() and not output.with_suffix(suffix).exists():
                    output.with_suffix(suffix).write_bytes(source.read_bytes())
            records.append(dict(entry, reused_native_control=True))
            continue
        name = output.stem
        (OUT / 'manifest.json').write_text(json.dumps({'protocol': protocol,
            'completed': records, 'active': name}, indent=2) + '\n')
        if not output.exists():
            began = time.perf_counter()
            with output.with_suffix('.log').open('x') as stream:
                result = subprocess.run([sys.executable, str(ROOT / 'replay_single.py'),
                    str(OUT / entry['plan']), '--method', 'guarded', '--relaxation', entry['relaxation'],
                    '--placement', entry['placement'], '--seed', str(entry['seed']), '--attempts', '2',
                    '--cap', '500', '--timeout', '90', '--output', str(output)], env=env,
                    stdout=stream, stderr=subprocess.STDOUT, timeout=100)
            assert result.returncode in (0, 1, 124), output.with_suffix('.log')
            seconds = time.perf_counter() - began
            d = json.loads(output.read_text())
            d.update(supervisor_seconds=d['process_seconds'], process_seconds=seconds,
                     initial_native_final_limit=3000, recovery_native_final_limit=1500)
            output.write_text(json.dumps(d, indent=2) + '\n')
        d = json.loads(output.read_text())
        assert d['status'] in ('complete', 'geometry_failed', 'timed_out')
        records.append(dict(entry, status=d['status'], process_seconds=d['process_seconds'],
                            replay_seconds=d.get('elapsed_seconds'), attempts=len(d.get('attempts', []))))
        print(f"{name}: {d['status']} {d['process_seconds']:.2f}s", flush=True)
    (OUT / 'manifest.json').write_text(json.dumps({'protocol': protocol, 'completed': records,
        'active': None}, indent=2) + '\n')


if __name__ == '__main__':
    main()
