"""Equal-budget control: one native 3000 call versus two restarted 1500 calls.

This isolates the effect of resetting the optimizer between passes while keeping
the original noisy input, UFF interactions and convergence tolerances unchanged.
It is a diagnostic control, not a production default or relaxed acceptance rule.
"""

import argparse
import json
from pathlib import Path
import pickle
import time

import numpy as np

from methods import coordinates
from MakroLyzer.builder_modules import globalHelpers as helpers
from MakroLyzer.builder_modules.lignin.geometry import validate_geometry


def main():
    """Measure one uninterrupted native final pass on a captured pre-final input."""
    parser = argparse.ArgumentParser()
    parser.add_argument('capture', type=Path)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    if args.output.exists():
        parser.error('Choose a fresh output filename')
    with (args.capture / 'pre.pkl').open('rb') as stream:
        pre = pickle.load(stream)
    began = time.perf_counter()
    result = helpers._optimize_structure(pre['graph'], 3000, **pre['kwargs'])
    quality = validate_geometry(result)
    seconds = time.perf_counter() - began
    xyz = coordinates(result)
    record = {'case': args.capture.name, 'method': 'single3000', 'seconds': seconds,
              'validation': quality, 'optimization': result.graph['uff_optimization']}
    if pre['metadata']['source_method'] == 'native':
        baseline = np.load(args.capture / 'native-gradient.npz')['xyz']
        assert np.array_equal(xyz, baseline), 'Converged native control changed with a larger ceiling'
    args.output.write_text(json.dumps(record, indent=2) + '\n')
    np.savez(args.output.with_suffix('.npz'), xyz=xyz)
    print(f"{args.capture.name} single3000: valid={quality['valid']} {seconds:.3f}s", flush=True)


if __name__ == '__main__':
    main()
