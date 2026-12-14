"""Run the equal-budget history control on all ten inputs without filtering."""

import json
import os
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parent


def main():
    """Record all successes/failures; decide about whole builds from complete data."""
    env = dict(os.environ, OPENBLAS_NUM_THREADS='1', OMP_NUM_THREADS='1',
               MPLCONFIGDIR='/tmp/makro-optimizer-mpl', XDG_CACHE_HOME='/tmp/makro-optimizer-cache')
    folders = sorted((ROOT / 'captures').iterdir())
    assert len(folders) == 10
    for folder in folders:
        output = ROOT / f'{folder.name}-single3000.json'
        if not output.exists():
            with output.with_suffix('.log').open('x') as stream:
                subprocess.run([sys.executable, str(ROOT / 'history_control.py'), str(folder),
                                '--output', str(output)], env=env, stdout=stream,
                                stderr=subprocess.STDOUT, timeout=60, check=True)
        d = json.loads(output.read_text())
        print(f"{folder.name}: valid={d['validation']['valid']} {d['seconds']:.3f}s", flush=True)


if __name__ == '__main__':
    main()
