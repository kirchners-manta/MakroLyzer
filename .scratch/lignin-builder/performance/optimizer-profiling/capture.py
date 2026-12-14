"""Capture exact pre-UFF inputs from real native-plan replay, without source edits.

Run from polymer_analysis/. Pickles are private diagnostic graphs written by this
script, never accepted structures or user input formats. Only load our own files.
"""

import argparse
from copy import deepcopy
import hashlib
from importlib.metadata import version
import json
from pathlib import Path
import pickle
import platform
import subprocess
import time

from MakroLyzer.builder_modules import globalHelpers as helpers
from MakroLyzer.builder_modules.lignin.builder import LigninBuilder


class Captured(BaseException):
    """Stop diagnostic replay before the final requested UFF call executes."""


def main():
    """Intercept the resolved optimizer boundary, retaining its exact arguments."""
    parser = argparse.ArgumentParser()
    parser.add_argument('plan', type=Path)
    parser.add_argument('--family', choices=('beta', 'mixed'), required=True)
    parser.add_argument('--relaxation', choices=('global', 'local'), required=True)
    parser.add_argument('--seed', type=int, default=0)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=False)
    original = helpers._optimize_structure
    wanted = {10, 14} if args.family == 'beta' else {15}
    saved = set()
    records = []
    started = time.perf_counter()

    def capture(graph, max_iterations=1500, **kwargs):
        """Save before coordinate noise, with resolved movable IDs and noise seed."""
        trace = helpers._OPTIMIZATION_CONTEXT.get()
        units = len({d['monomer_id'] for _, d in graph.nodes(data=True)})
        stage = 'relaxation' if args.family == 'beta' else 'placement'
        if units in wanted - saved and trace['stage'] == stage:
            name = f'{args.family}-{args.relaxation}-n{units}-seed{args.seed}'
            record = {'name': name, 'units': units, 'atoms': len(graph),
                      'stage': trace['stage'], 'step': trace['step'],
                      'phase': trace.get('phase'), 'call_index': len(trace['calls']) - 1,
                      'max_iterations': max_iterations, 'noise_seed': kwargs['noise_seed'],
                      'movable_atoms': len(kwargs.get('movable_nodes') or graph)}
            payload = {'graph': deepcopy(graph), 'kwargs': kwargs,
                       'max_iterations': max_iterations, 'metadata': record}
            with (args.output / f'{name}.pkl').open('xb') as stream:
                pickle.dump(payload, stream, protocol=5)
            record['sha256'] = hashlib.sha256((args.output / f'{name}.pkl').read_bytes()).hexdigest()
            records.append(record)
            saved.add(units)
            print(record, flush=True)
            if saved == wanted:
                raise Captured()
        return original(graph, max_iterations, **kwargs)

    helpers._optimize_structure = capture
    try:
        with helpers.optimization_trace(args.seed, intermediate_iterations=500, timings=True):
            LigninBuilder(json.loads(args.plan.read_text()), relaxation=args.relaxation,
                          placement='full' if args.family == 'beta' else 'staged').run()
    except Captured:
        pass
    finally:
        helpers._optimize_structure = original
    assert saved == wanted, 'Replay did not reach all requested snapshots'
    manifest = {'source': str(args.plan.resolve()),
                'source_sha256': hashlib.sha256(args.plan.read_bytes()).hexdigest(),
                'python': platform.python_version(), 'rdkit': version('rdkit'),
                'scipy': version('scipy'), 'git': subprocess.check_output(
                    ['git', 'rev-parse', 'HEAD'], text=True).strip(),
                'elapsed_seconds': time.perf_counter() - started, 'snapshots': records}
    (args.output / 'manifest.json').write_text(json.dumps(manifest, indent=2) + '\n')


if __name__ == '__main__':
    main()
