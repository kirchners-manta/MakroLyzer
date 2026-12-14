"""Controlled final-stage comparisons from trusted captured replay coordinates."""

import argparse
import hashlib
import json
from pathlib import Path
import pickle
import time

import numpy as np

from methods import native_continuation, polish_then_native, coordinates, make_field
from MakroLyzer.builder_modules import globalHelpers as helpers
from MakroLyzer.builder_modules.lignin.geometry import validate_geometry


def main():
    """Measure one declared method from pre-final or rejected native-final input."""
    parser = argparse.ArgumentParser()
    parser.add_argument('capture', type=Path, help='Directory containing pre.pkl/post.pkl')
    parser.add_argument('--method', choices=('native', 'continue500', 'continue1500', 'polish'), required=True)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    if args.output.exists():
        parser.error('Choose a fresh output filename')
    with (args.capture / 'pre.pkl').open('rb') as stream:
        pre = pickle.load(stream)
    with (args.capture / 'post.pkl').open('rb') as stream:
        post = pickle.load(stream)
    began = time.perf_counter()
    if args.method == 'native':
        graph = helpers._optimize_structure(pre['graph'], pre['max_iterations'], **pre['kwargs'])
        details = {'validation': validate_geometry(graph)}
        baseline = np.load(args.capture / 'native-gradient.npz')
        assert np.array_equal(coordinates(graph), baseline['xyz']), 'Native control drift'
    elif args.method.startswith('continue'):
        graph, details = native_continuation(post['graph'], int(args.method.removeprefix('continue')),
            source_graph=pre['graph'], noise_seed=pre['kwargs']['noise_seed'])
    else:
        graph, details = polish_then_native(pre['graph'], helpers._optimize_structure,
            pre['max_iterations'], noise_seed=pre['kwargs']['noise_seed'])
    elapsed = time.perf_counter() - began
    xyz = coordinates(graph)
    molecule, field = make_field(graph, xyz, np.ones(len(graph), dtype=bool))
    energy = float(field.CalcEnergy())
    gradient = np.array(field.CalcGrad())
    centered = xyz - xyz.mean(axis=0)
    record = {'case': args.capture.name, 'method': args.method,
              'seconds': elapsed, 'details': details,
              'validation': validate_geometry(graph), 'optimization': graph.graph['uff_optimization'],
              'energy': energy, 'grad_inf': float(np.max(abs(gradient))),
              'grad_rms': float(np.sqrt(np.mean(gradient ** 2))),
              'rg_angstrom': float(np.sqrt(np.mean(np.sum(centered ** 2, axis=1)))),
              'pre_sha256': hashlib.sha256((args.capture / 'pre.pkl').read_bytes()).hexdigest(),
              'post_sha256': hashlib.sha256((args.capture / 'post.pkl').read_bytes()).hexdigest()}
    args.output.write_text(json.dumps(record, indent=2) + '\n')
    np.savez(args.output.with_suffix('.npz'), xyz=xyz)
    print(f"{args.capture.name} {args.method}: valid={record['validation']['valid']} "
          f"{elapsed:.3f}s residual={record['grad_inf']:.6g}", flush=True)


if __name__ == '__main__':
    main()
