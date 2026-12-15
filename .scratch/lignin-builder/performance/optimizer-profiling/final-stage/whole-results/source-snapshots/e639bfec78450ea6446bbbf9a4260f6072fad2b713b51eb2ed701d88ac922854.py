"""Repeat the declared 36-job protocol with fresh native controls and continuation."""

import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
import time

ROOT = Path(__file__).resolve().parent
WHOLE = ROOT.parent / 'whole-plan'
OUT = ROOT / 'whole-results'


def main():
    """Pin inputs/code before timing and retain every failure and retry."""
    OUT.mkdir(exist_ok=True)
    parent = json.loads((WHOLE / 'manifest.json').read_text())
    protocol = dict(parent['protocol'])
    protocol.update(final_policy='continue1500',
                    source_sha256={str(p.relative_to(ROOT.parent)): hashlib.sha256(p.read_bytes()).hexdigest()
                        for p in list(ROOT.glob('*.py')) + [WHOLE / 'backend.py', WHOLE / 'replay.py',
                            ROOT.parent / 'guarded/experiment.py', ROOT.parent / 'compare.py']})
    env = dict(os.environ, OPENBLAS_NUM_THREADS='1', OMP_NUM_THREADS='1', MAKRO_FINAL_POLICY='continue1500',
               MPLCONFIGDIR='/tmp/makro-optimizer-mpl', XDG_CACHE_HOME='/tmp/makro-optimizer-cache')
    for case in protocol['cases']:
        data = (WHOLE / case['plan']).read_bytes()
        target = OUT / case['plan']
        if target.exists():
            assert target.read_bytes() == data
        else:
            target.write_bytes(data)
    records = []
    began = time.perf_counter()
    for case in protocol['cases']:
        for seed in (0, 1, 2):
            for mode in ('global', 'local'):
                methods = ('native', 'guarded') if seed % 2 == 0 else ('guarded', 'native')
                for method in methods:
                    name = f"{case['family']}{case['units']}-{mode}-seed{seed}-{method}"
                    output = OUT / f'{name}.json'
                    (OUT / 'manifest.json').write_text(json.dumps({'protocol': protocol,
                        'completed': records, 'active': name, 'elapsed_seconds': time.perf_counter() - began}, indent=2) + '\n')
                    if not output.exists():
                        started = time.perf_counter()
                        with output.with_suffix('.log').open('x') as stream:
                            result = subprocess.run([sys.executable, str(ROOT / 'replay_final.py'),
                                str(OUT / case['plan']), '--method', method, '--relaxation', mode,
                                '--placement', case['placement'], '--seed', str(seed), '--attempts', '2',
                                '--cap', '500', '--timeout', '90', '--output', str(output)],
                                env=env, stdout=stream, stderr=subprocess.STDOUT, timeout=100)
                        assert result.returncode in (0, 1, 124), output.with_suffix('.log')
                        actual_process_seconds = time.perf_counter() - started
                        measured = json.loads(output.read_text())
                        measured['supervisor_seconds'] = measured['process_seconds']
                        measured['process_seconds'] = actual_process_seconds
                        output.write_text(json.dumps(measured, indent=2) + '\n')
                    d = json.loads(output.read_text())
                    assert d['status'] in ('complete', 'geometry_failed', 'timed_out'), output
                    entry = dict(case, seed=seed, method=method, relaxation=mode, output=output.name,
                                 status=d['status'], process_seconds=d['process_seconds'],
                                 replay_seconds=d.get('elapsed_seconds'), attempts=len(d.get('attempts', [])))
                    records.append(entry)
                    print(f"{len(records)}/36 {name}: {d['status']} {d['process_seconds']:.2f}s", flush=True)
    (OUT / 'manifest.json').write_text(json.dumps({'protocol': protocol, 'completed': records,
        'active': None, 'elapsed_seconds': time.perf_counter() - began}, indent=2) + '\n')


if __name__ == '__main__':
    main()
