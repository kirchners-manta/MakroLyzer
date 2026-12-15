"""Controlled native/L-BFGS-B microbenchmark on our trusted pre-UFF snapshots.

No production solver replacement. Both methods use independently built RDKit UFF
fields with identical atom order, coordinates, fixed points and all interactions.
Only the first minimization pass is compared; production retry logic is retained
in the subsequent unrestricted native-UFF check. Run each case in a fresh process.
"""

import argparse
from copy import deepcopy
import ctypes
import json
from pathlib import Path
import pickle
import resource
import time

import networkx as nx
import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem
from scipy.optimize import minimize

from MakroLyzer.builder_modules import globalHelpers as helpers
from MakroLyzer.builder_modules.lignin.geometry import validate_geometry


def coordinates(graph):
    """Return graph-order coordinates in Angstrom as an independent array."""
    return np.array([[graph.nodes[n][k] for k in ('x', 'y', 'z')] for n in graph])


def make_field(graph, xyz, moving):
    """Build the production UFF field, retaining the complete frozen environment."""
    molecule = helpers.molecule_from_graph(graph)
    assert AllChem.UFFHasAllMoleculeParams(molecule)
    conformer = Chem.Conformer(len(graph))
    conformer.Set3D(True)
    for i, point in enumerate(xyz):
        conformer.SetAtomPosition(i, tuple(map(float, point)))
    molecule.AddConformer(conformer)
    field = AllChem.UFFGetMoleculeForceField(molecule, ignoreInterfragInteractions=False)
    for i in np.flatnonzero(~moving):
        field.AddFixedPoint(int(i))
    if not moving.all():
        field.Initialize()
    return molecule, field


def write_coordinates(graph, xyz):
    """Return a fully independent graph, replacing only its coordinates."""
    result = deepcopy(graph)
    for node, point in zip(result, xyz):
        result.nodes[node].update(zip(('x', 'y', 'z'), map(float, point)))
    return result


def gradient_check(field, xyz, moving):
    """Check analytic free gradients against central differences on real chemistry.

    Test 24 coordinates (including the largest gradients) plus four random unit
    directions covering all free coordinates. Derivatives have kcal/mol/A units.
    Huge clash energies require wider five-point stencils for small derivatives
    to avoid subtracting nearly equal billion-kcal/mol floating-point numbers.
    """
    free = np.flatnonzero(np.repeat(moving, 3))
    x = xyz.ravel().copy()
    energy = float(field.CalcEnergy(tuple(x)))
    grad = np.array(field.CalcGrad(tuple(x)))
    rng = np.random.default_rng(42)
    selected = np.unique(np.concatenate((free[np.argsort(abs(grad[free]))[-8:]],
                                        rng.choice(free, min(16, len(free)), replace=False))))
    errors = []
    # A 1e-5-A step gave visible truncation error at near-linear initial angles
    # in the 14-unit snapshot. Use a smaller displacement without loosening the
    # derivative agreement threshold; the diagnostic report records the step.
    h = 1e-6
    for index in selected:
        steps = (0.01, 0.02) if abs(energy) > 1e6 and abs(grad[index]) < 1e3 else (h,)
        for step in steps:
            delta = np.zeros_like(x)
            delta[index] = step
            if len(steps) == 2:
                numerical = (-field.CalcEnergy(tuple(x + 2 * delta)) +
                             8 * field.CalcEnergy(tuple(x + delta)) -
                             8 * field.CalcEnergy(tuple(x - delta)) +
                             field.CalcEnergy(tuple(x - 2 * delta))) / (12 * step)
            else:
                numerical = (field.CalcEnergy(tuple(x + delta)) -
                             field.CalcEnergy(tuple(x - delta))) / (2 * step)
            errors.append(abs(numerical - grad[index]) / max(1, abs(numerical), abs(grad[index])))
    for _ in range(4):
        direction = np.zeros_like(x)
        direction[free] = rng.normal(size=len(free))
        direction /= np.linalg.norm(direction)
        numerical = (field.CalcEnergy(tuple(x + h * direction)) -
                     field.CalcEnergy(tuple(x - h * direction))) / (2 * h)
        analytic = float(grad @ direction)
        errors.append(abs(numerical - analytic) / max(1, abs(numerical), abs(analytic)))
    maximum = float(max(errors))
    assert maximum < 1e-4, maximum
    # Restore the energy/gradient evaluation point after the finite differences.
    field.CalcEnergy(tuple(x))
    return {'initial_energy': energy, 'max_scaled_error': maximum,
            'coordinate_checks': len(selected), 'directional_checks': 4, 'step_angstrom': h,
            'large_energy_small_derivative_stencils': [0.01, 0.02] if abs(energy) > 1e6 else []}


def main():
    """Measure one method from one immutable snapshot, with a native final check."""
    parser = argparse.ArgumentParser()
    parser.add_argument('snapshot', type=Path)
    parser.add_argument('--method', choices=('native', 'lbfgsb'), required=True)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    if args.output.exists():
        parser.error('Choose a fresh output filename')
    # Load only the diagnostic pickle created locally by capture.py.
    with args.snapshot.open('rb') as stream:
        saved = pickle.load(stream)
    graph = saved['graph']
    original = deepcopy(graph)
    kwargs = saved['kwargs']
    nodes = list(graph)
    moving = np.array([kwargs.get('movable_nodes') is None or n in kwargs['movable_nodes']
                       for n in nodes])
    start = coordinates(graph)
    xyz = start.copy()
    noise = np.random.default_rng(kwargs['noise_seed']).normal(0, 0.001, xyz.shape)
    xyz[moving] += noise[moving]
    free = np.flatnonzero(np.repeat(moving, 3))

    # Use a separate field for correctness checks and component microbenchmarks;
    # neither solver sees caches modified by these preliminary measurements.
    check_molecule, check_field = make_field(graph, xyz, moving)
    correctness = gradient_check(check_field, xyz, moving)
    probe_rng = np.random.default_rng(17)
    evaluation_times = []
    for _ in range(100):
        point = xyz.copy()
        point[moving] += probe_rng.normal(0, 1e-4, point[moving].shape)
        packed = tuple(point.ravel())
        began = time.perf_counter()
        check_field.CalcEnergy(packed)
        check_field.CalcGrad(packed)
        evaluation_times.append(time.perf_counter() - began)
    began = time.perf_counter()
    molecule, field = make_field(graph, xyz, moving)
    setup_seconds = time.perf_counter() - began
    initial_energy = float(field.CalcEnergy())
    assert abs(initial_energy - correctness['initial_energy']) < 1e-8
    calls = [0, 0.0, 0.0]
    base = xyz.ravel().copy()

    def objective(active):
        """Expand free coordinates, evaluate unchanged UFF, then select gradients."""
        began_callback = time.perf_counter()
        full = base.copy()
        full[free] = active
        packed = tuple(full)
        began_field = time.perf_counter()
        energy = float(field.CalcEnergy(packed))
        grad = np.asarray(field.CalcGrad(packed))
        calls[1] += time.perf_counter() - began_field
        calls[0] += 1
        selected = grad[free]
        calls[2] += time.perf_counter() - began_callback
        return energy, selected

    # Optional preload counters time the actual native UFF calls without perf
    # privileges. Ordinary comparison runs have no interposition or extra calls.
    process = ctypes.CDLL(None)
    profiler = getattr(process, 'uff_profile_reset', None)
    if profiler is not None:
        profiler()
    rss_before_solver = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    began = time.perf_counter()
    if args.method == 'native':
        status = int(field.Minimize(maxIts=saved['max_iterations']))
        optimized = molecule.GetConformer().GetPositions()
        message = 'native converged' if status == 0 else 'native iteration limit'
        iterations = evaluations = None  # Native API does not expose these counts.
    else:
        result = minimize(objective, base[free], jac=True, method='L-BFGS-B',
                          options={'maxiter': saved['max_iterations'], 'maxcor': 10,
                                   'gtol': 1e-4, 'ftol': 1e-12, 'maxls': 40,
                                   'maxfun': 20000})
        optimized = base.copy()
        optimized[free] = result.x
        optimized = optimized.reshape((-1, 3))
        status, message = int(result.status), str(result.message)
        iterations, evaluations = int(result.nit), int(result.nfev)
    solver_seconds = time.perf_counter() - began
    native_profile = None
    if profiler is not None:
        process.uff_profile_stop()
        native_profile = {}
        for key in ('energy_calls', 'gradient_calls', 'energy_seconds', 'gradient_seconds'):
            getter = getattr(process, 'uff_profile_' + key)
            getter.restype = ctypes.c_uint64 if key.endswith('calls') else ctypes.c_double
            native_profile[key] = getter()
        assert native_profile['energy_calls'] > 0 and native_profile['gradient_calls'] > 0
    rss_after_solver = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    assert np.isfinite(optimized).all()
    assert np.array_equal(optimized[~moving], start[~moving]), 'Frozen coordinates changed'
    end = tuple(optimized.ravel())
    energy = float(field.CalcEnergy(end))
    gradient = np.array(field.CalcGrad(end))[free]
    intermediate = write_coordinates(graph, optimized)
    intermediate.graph['uff_optimization'] = {
        'initial_energy': initial_energy, 'final_energy': energy,
        'converged': status == 0, 'status': status,
        'scope': 'global' if moving.all() else 'local'}
    intermediate_check = validate_geometry(intermediate, require_final=False)

    # A standalone solver success never certifies a structure. Apply the actual
    # production unrestricted native UFF (including its retry) and acceptance.
    began = time.perf_counter()
    final = helpers._optimize_structure(intermediate, 1500, noise_seed=1000,
                                        collect_timings=True)
    final_seconds = time.perf_counter() - began
    validation = validate_geometry(final)
    assert nx.utils.graphs_equal(graph, original), 'Input graph mutated'
    assert list(final) == nodes and dict(final.edges) == dict(graph.edges), 'Topology changed'
    final_xyz = coordinates(final)
    final_molecule, final_field = make_field(final, final_xyz, np.ones(len(graph), dtype=bool))
    final_field.CalcEnergy()
    final_gradient = np.array(final_field.CalcGrad())
    centered = final_xyz - final_xyz.mean(axis=0)
    record = dict(saved['metadata'], method=args.method, snapshot=str(args.snapshot.resolve()),
                  free_coordinates=len(free), setup_seconds=setup_seconds,
                  evaluation_pair_median_seconds=float(np.median(evaluation_times)),
                  evaluation_pair_p95_seconds=float(np.percentile(evaluation_times, 95)),
                  correctness=correctness, frozen_exact=True, input_unchanged=True,
                  topology_unchanged=True, solver_seconds=solver_seconds, status=status,
                  native_profile=native_profile,
                  peak_rss_before_solver_kib=rss_before_solver,
                  peak_rss_after_solver_kib=rss_after_solver,
                  message=message, iterations=iterations, evaluations=evaluations,
                  callback_count=calls[0], callback_field_seconds=calls[1],
                  callback_total_seconds=calls[2], initial_energy=initial_energy,
                  intermediate_energy=energy, intermediate_grad_inf=float(max(abs(gradient))),
                  intermediate_grad_rms=float(np.sqrt(np.mean(gradient ** 2))),
                  intermediate_validation=intermediate_check,
                  native_final_seconds=final_seconds, final_validation=validation,
                  final_optimization=final.graph['uff_optimization'],
                  final_grad_inf=float(np.max(abs(final_gradient))),
                  final_grad_rms=float(np.sqrt(np.mean(final_gradient ** 2))),
                  final_rg_angstrom=float(np.sqrt(np.mean(np.sum(centered ** 2, axis=1)))),
                  final_peak_rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
    args.output.write_text(json.dumps(record, indent=2) + '\n')
    # Coordinate arrays allow matched conformation comparisons without exporting
    # diagnostic intermediates as accepted XYZ structures.
    np.savez(args.output.with_suffix('.npz'), initial=xyz, intermediate=optimized, final=final_xyz)
    print({k: record[k] for k in ('name', 'method', 'solver_seconds', 'intermediate_energy',
                                 'intermediate_grad_inf', 'native_final_seconds',
                                 'final_validation', 'final_peak_rss_kib')}, flush=True)


if __name__ == '__main__':
    main()
