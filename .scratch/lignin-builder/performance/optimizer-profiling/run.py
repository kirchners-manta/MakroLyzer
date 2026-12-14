"""Run isolated captures and paired solver measurements serially with deadlines."""

import argparse
import json
import os
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parent


def run(command, log, timeout, profile=False):
    """Record each subprocess output; never silently treat a timeout as success."""
    env = dict(os.environ, OPENBLAS_NUM_THREADS='1', OMP_NUM_THREADS='1',
               MPLCONFIGDIR='/tmp/makro-optimizer-mpl', XDG_CACHE_HOME='/tmp/makro-optimizer-cache')
    if profile:
        import rdkit
        libraries = Path(rdkit.__file__).resolve().parent.parent / 'rdkit.libs'
        library, = libraries.glob('libRDKitForceField-*.so*')
        env.update(LD_PRELOAD=str(ROOT / 'uff_counts.so'), MAKRO_UFF_LIBRARY=str(library))
    if log.exists():
        log = log.with_name(log.stem + f'-retry{len(list(log.parent.glob(log.stem + "*")))}.log')
    with log.open('x') as stream:
        subprocess.run([sys.executable, *map(str, command)], env=env,
                       stdout=stream, stderr=subprocess.STDOUT, timeout=timeout, check=True)


def main():
    """Capture two chemistry families, then alternate method order across repeats."""
    parser = argparse.ArgumentParser()
    parser.add_argument('--profile', action='store_true')
    parser.add_argument('--repeats', type=int, default=3)
    args = parser.parse_args()
    for family in ('beta', 'mixed'):
        plan = ROOT.parent / ('scaling-beta-ether/plan-14.json' if family == 'beta'
                              else 'scaling-staged/plan-20.json')
        for mode in ('global', 'local'):
            folder = ROOT / f'{family}-{mode}'
            if not (folder / 'manifest.json').exists():
                run([ROOT / 'capture.py', plan, '--family', family, '--relaxation', mode,
                     '--output', folder], ROOT / f'capture-{family}-{mode}.log', 120)
            print(f'Captured {family}/{mode}', flush=True)
    snapshots = sorted(ROOT.glob('*/*.pkl'))
    assert len(snapshots) == 6
    for repeat in range(args.repeats):
        methods = ('native', 'lbfgsb') if repeat % 2 == 0 else ('lbfgsb', 'native')
        for snapshot in snapshots:
            for method in methods:
                prefix = 'profile-' if args.profile else ''
                output = ROOT / f'{prefix}{snapshot.stem}-{method}-r{repeat}.json'
                if not output.exists():
                    run([ROOT / 'compare.py', snapshot, '--method', method, '--output', output],
                        output.with_suffix('.log'), 90, profile=args.profile)
                result = json.loads(output.read_text())
                print(f"{output.stem}: {result['solver_seconds']:.3f}s solver, "
                      f"{result['native_final_seconds']:.3f}s final, "
                      f"accepted={result['final_validation']['valid']}", flush=True)


if __name__ == '__main__':
    main()
