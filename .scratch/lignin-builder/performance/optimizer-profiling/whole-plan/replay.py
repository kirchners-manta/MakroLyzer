"""Bounded multi-attempt whole-strand replay through the actual builder methods.

Run from polymer_analysis/. The parent kills a timed-out native worker, preserving
its last progress and completed attempts. No failed geometry is exported as XYZ.
Retries mirror the ensemble path: fresh plan/worker, seed+attempt, and incoming
torsion variation on later attempts. No topology search or candidate substitution.
"""

import argparse
from copy import deepcopy
from importlib.metadata import version
import hashlib
import json
from pathlib import Path
import platform
import subprocess
import sys
import time
import warnings


def main():
    """Supervise one solver/seed/mobility comparison or execute its native worker."""
    parser = argparse.ArgumentParser()
    parser.add_argument('plan', type=Path)
    parser.add_argument('--method', choices=('native', 'guarded'), required=True)
    parser.add_argument('--relaxation', choices=('global', 'local'), required=True)
    parser.add_argument('--placement', choices=('full', 'staged'), default='full')
    parser.add_argument('--seed', type=int, default=0)
    parser.add_argument('--attempts', type=int, default=2)
    parser.add_argument('--cap', type=int, default=500)
    parser.add_argument('--timeout', type=float, default=90)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--worker', action='store_true', help=argparse.SUPPRESS)
    args = parser.parse_args()
    if args.attempts < 1 or args.cap < 1 or args.timeout <= 0:
        parser.error('Attempts, cap and timeout must be positive')
    if args.output.exists():
        parser.error('Choose a fresh output filename')
    args.output.parent.mkdir(exist_ok=True, parents=True)
    if not args.worker:
        began = time.perf_counter()
        try:
            result = subprocess.run([sys.executable, __file__, *sys.argv[1:], '--worker'],
                                    timeout=args.timeout)
        except subprocess.TimeoutExpired:
            progress = args.output.with_suffix('.progress.json')
            data = json.loads(progress.read_text()) if progress.exists() else {}
            data.update(status='timed_out', timeout_seconds=args.timeout,
                        process_seconds=time.perf_counter() - began,
                        method=args.method, seed=args.seed, relaxation=args.relaxation)
            args.output.write_text(json.dumps(data, indent=2) + '\n')
            return 124
        if not args.output.exists():
            args.output.write_text(json.dumps({'status': 'preparation_failed',
                'exit_code': result.returncode, 'method': args.method,
                'process_seconds': time.perf_counter() - began}, indent=2) + '\n')
            return result.returncode or 2
        data = json.loads(args.output.read_text())
        data['process_seconds'] = time.perf_counter() - began
        args.output.write_text(json.dumps(data, indent=2) + '\n')
        return result.returncode

    import numpy as np
    from backend import coordinates, diagnostic_backend
    from MakroLyzer.builder_modules import globalHelpers as helpers
    from MakroLyzer.builder_modules.lignin.builder import LigninBuilder
    from MakroLyzer.builder_modules.lignin.geometry import validate_geometry
    from MakroLyzer.builder_modules.lignin.growth import LigninStrand
    from MakroLyzer.builder_modules.lignin.plan import matching_atoms

    raw_bytes = args.plan.read_bytes()
    raw = json.loads(raw_bytes)
    source = deepcopy(raw)
    template = LigninStrand.from_dict(raw)
    summary = {'plan': str(args.plan.resolve()), 'plan_sha256': hashlib.sha256(raw_bytes).hexdigest(),
               'units': len(template.monomers), 'steps': len(template.history),
               'method': args.method, 'relaxation': args.relaxation, 'placement': args.placement,
               'base_seed': args.seed, 'cap': args.cap, 'final_limit': 1500,
               'attempt_budget': args.attempts, 'attempts': [], 'status': 'running',
               'provenance': {'python': platform.python_version(),
                              'versions': {p: version(p) for p in ('rdkit', 'numpy', 'scipy', 'networkx')}}}
    began = time.perf_counter()
    last_progress = [0.0]
    active_backend = [None]

    def checkpoint(stage, graph, **kwargs):
        """Persist completed effort and current stage/counts before native work."""
        now = time.perf_counter()
        if now - last_progress[0] < 1:
            return
        last_progress[0] = now
        trace = helpers._OPTIMIZATION_CONTEXT.get()
        progress = dict(summary, last_stage=stage, last_step=trace['step'],
                        current_atoms=len(graph),
                        current_units=len({d['monomer_id'] for _, d in graph.nodes(data=True)}),
                        elapsed_seconds=now - began,
                        completed_optimizer_calls=max(0, len(trace['calls'])),
                        backend_calls=active_backend[0].calls if active_backend[0] else [], **kwargs)
        temp = args.output.with_suffix('.progress.tmp')
        temp.write_text(json.dumps(progress, indent=2) + '\n')
        temp.replace(args.output.with_suffix('.progress.json'))

    final = None
    for attempt in range(args.attempts):
        seed = args.seed + attempt
        strand = LigninStrand.from_dict(raw)
        worker = LigninBuilder(strand.to_dict(), max_iterations=1500,
                               relaxation=args.relaxation, placement=args.placement)
        worker.validate_recipe()
        record = {'attempt': attempt + 1, 'seed': seed, 'status': 'failed'}
        summary['attempts'].append(record)
        started = time.perf_counter()
        with helpers.optimization_trace(seed, intermediate_iterations=args.cap, timings=True) as trace:
            with diagnostic_backend(args.method) as backend, warnings.catch_warnings(record=True) as caught:
                active_backend[0] = backend
                warnings.simplefilter('always', RuntimeWarning)
                try:
                    with helpers.optimization_observer(checkpoint):
                        graph = worker.replay_plan(strand, placement_seed=seed if attempt else None)
                    matching_atoms(template.graph, graph)
                    quality = validate_geometry(graph)
                    record['validation'] = quality
                    if not quality['valid']:
                        raise ValueError('; '.join(quality['reasons']))
                except (RuntimeError, ValueError) as error:
                    record['error'] = str(error)
                else:
                    record['status'] = 'succeeded'
                    final = graph
                record['backend_calls'] = backend.calls
                record['warnings'] = [str(w.message) for w in caught]
                record['optimizer_calls'] = deepcopy(trace['calls'])
        record['seconds'] = time.perf_counter() - started
        assert raw == source and args.plan.read_bytes() == raw_bytes, 'Input plan changed'
        if final is not None:
            break
    summary.update(status='complete' if final is not None else 'geometry_failed',
                   elapsed_seconds=time.perf_counter() - began, input_unchanged=True)
    if final is not None:
        xyz = coordinates(final)
        centered = xyz - xyz.mean(axis=0)
        summary.update(final_energy=final.graph['uff_optimization']['final_energy'],
                       final_optimization=final.graph['uff_optimization'],
                       final_radius_of_gyration_angstrom=float(np.sqrt(np.mean(np.sum(centered ** 2, axis=1)))),
                       final_topology_verified=True)
        np.savez(args.output.with_suffix('.npz'), atom_ids=np.array(list(final)), xyz=xyz)
    args.output.write_text(json.dumps(summary, indent=2) + '\n')
    print(f"{args.method}/{args.relaxation} seed{args.seed}: {summary['status']}, "
          f"{summary['elapsed_seconds']:.3f}s including {len(summary['attempts'])} attempts", flush=True)
    return 0 if final is not None else 1


if __name__ == '__main__':
    raise SystemExit(main())
