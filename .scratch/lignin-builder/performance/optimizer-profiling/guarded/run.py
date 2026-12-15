"""Serial guarded/native snapshot comparison with a bounded worker per outcome."""

import argparse
import json
import os
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parent


def main():
    """Alternate native/hybrid order; retain failed and timed-out verdicts."""
    parser = argparse.ArgumentParser()
    parser.add_argument('--repeats', type=int, default=3)
    parser.add_argument('--candidate', choices=('hybrid', 'recover'), default='recover')
    args = parser.parse_args()
    env = dict(os.environ, OPENBLAS_NUM_THREADS='1', OMP_NUM_THREADS='1',
               MPLCONFIGDIR='/tmp/makro-optimizer-mpl', XDG_CACHE_HOME='/tmp/makro-optimizer-cache')
    snapshots = sorted(ROOT.parent.glob('*/*.pkl'))
    assert len(snapshots) == 6
    for repeat in range(args.repeats):
        policies = ('native', args.candidate) if repeat % 2 == 0 else (args.candidate, 'native')
        for snapshot in snapshots:
            for policy in policies:
                output = ROOT / f'{snapshot.stem}-{policy}-r{repeat}.json'
                if not output.exists():
                    with output.with_suffix('.log').open('x') as stream:
                        try:
                            result = subprocess.run([sys.executable, str(ROOT / 'experiment.py'),
                                str(snapshot), '--policy', policy, '--output', str(output)],
                                env=env, stdout=stream, stderr=subprocess.STDOUT, timeout=90)
                        except subprocess.TimeoutExpired:
                            output.write_text(json.dumps({'status': 'timed_out', 'timeout_seconds': 90}))
                            raise
                    assert result.returncode == 0, output.with_suffix('.log')
                d = json.loads(output.read_text())
                assert d.get('status') != 'timed_out'
                print(f"{output.stem}: valid={d['final_validation']['valid']}, "
                      f"fallback={d['fallback']}, total={d['total_seconds']:.3f}s", flush=True)


if __name__ == '__main__':
    main()
