"""Capture all five failed first attempts and their matched native successes serially."""

import json
import os
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parent
WHOLE = ROOT.parent / 'whole-plan'


def main():
    """Use the declared parent outcomes to choose cases, rather than invent states."""
    env = dict(os.environ, OPENBLAS_NUM_THREADS='1', OMP_NUM_THREADS='1',
               MPLCONFIGDIR='/tmp/makro-optimizer-mpl', XDG_CACHE_HOME='/tmp/makro-optimizer-cache')
    manifest = json.loads((WHOLE / 'manifest.json').read_text())
    jobs = []
    for entry in manifest['completed']:
        if entry['method'] != 'guarded':
            continue
        data = json.loads((WHOLE / entry['output']).read_text())
        if data['attempts'][0]['status'] != 'failed':
            continue
        for method in ('guarded', 'native'):
            jobs.append(entry['output'].replace('-guarded.json', f'-{method}.json'))
    assert len(jobs) == 10
    for index, job in enumerate(jobs, 1):
        target = ROOT / 'captures' / Path(job).stem
        if not (target / 'manifest.json').exists():
            with (ROOT / f'capture-{Path(job).stem}.log').open('x') as stream:
                subprocess.run([sys.executable, str(ROOT / 'capture.py'), job], env=env,
                               stdout=stream, stderr=subprocess.STDOUT, timeout=90, check=True)
        print(f'{index}/10 {job}', flush=True)
    (ROOT / 'capture-manifest.json').write_text(json.dumps({'jobs': jobs}, indent=2) + '\n')


if __name__ == '__main__':
    main()
