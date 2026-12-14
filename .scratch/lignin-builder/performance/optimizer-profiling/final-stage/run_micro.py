"""Serial final-state method comparison with declared budgets and deadlines."""

import json
import os
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parent


def main():
    """Compare both continuation budgets and final polishing on all ten inputs."""
    env = dict(os.environ, OPENBLAS_NUM_THREADS='1', OMP_NUM_THREADS='1',
               MPLCONFIGDIR='/tmp/makro-optimizer-mpl', XDG_CACHE_HOME='/tmp/makro-optimizer-cache')
    folders = sorted((ROOT / 'captures').iterdir())
    assert len(folders) == 10
    protocol = {'cases': [p.name for p in folders],
                'methods': ['native', 'continue500', 'continue1500', 'polish'],
                'continuation_extra_budgets': [500, 1500], 'polish_budget': 1500,
                'native_final_budget': 1500, 'timeout_seconds': 60, 'repeats': 1,
                'serial': True, 'threads': 1, 'selection': 'all five failed first attempts and matched native controls'}
    records = []
    (ROOT / 'micro-protocol.json').write_text(json.dumps(protocol, indent=2) + '\n')
    for folder in folders:
        for method in protocol['methods']:
            output = ROOT / f'{folder.name}-{method}.json'
            if not output.exists():
                with output.with_suffix('.log').open('x') as stream:
                    subprocess.run([sys.executable, str(ROOT / 'compare.py'), str(folder),
                        '--method', method, '--output', str(output)], env=env,
                        stdout=stream, stderr=subprocess.STDOUT, timeout=60, check=True)
            d = json.loads(output.read_text())
            records.append({'case': folder.name, 'method': method,
                            'valid': d['validation']['valid'], 'seconds': d['seconds']})
            (ROOT / 'micro-manifest.json').write_text(json.dumps(records, indent=2) + '\n')
            print(f"{len(records)}/40 {folder.name} {method}: "
                  f"valid={d['validation']['valid']} {d['seconds']:.3f}s", flush=True)


if __name__ == '__main__':
    main()
