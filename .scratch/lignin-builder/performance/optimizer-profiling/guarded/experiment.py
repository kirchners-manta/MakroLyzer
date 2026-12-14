"""Diagnostic solver guards on captured production inputs; no builder changes.

Run from polymer_analysis/. The native control matches the earlier isolated
first-pass experiment, followed by the actual production final pass and checks.
Only trusted local snapshots produced by capture.py may be loaded here.
"""

import argparse
from copy import deepcopy
import hashlib
import json
from pathlib import Path
import pickle
import sys
import time

import networkx as nx
import numpy as np
from scipy.optimize import minimize

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from compare import coordinates, make_field, write_coordinates
from MakroLyzer.builder_modules import globalHelpers as helpers
from MakroLyzer.builder_modules.lignin.geometry import validate_geometry


def angle_diagnostics(graph, xyz):
    """Return the straightest bonded angle and its graph IDs, in degrees.

    Tiny cross products make the definition of adjacent torsions ill-conditioned.
    This observes geometry without changing any force-field terms or derivatives.
    """
    indices = {node: i for i, node in enumerate(graph)}
    straightest = (0.0, None)
    for middle in graph:
        neighbors = list(graph[middle])
        for i, a in enumerate(neighbors):
            for b in neighbors[i + 1:]:
                left = xyz[indices[a]] - xyz[indices[middle]]
                right = xyz[indices[b]] - xyz[indices[middle]]
                cosine = np.dot(left, right) / (np.linalg.norm(left) * np.linalg.norm(right))
                angle = float(np.degrees(np.arccos(np.clip(cosine, -1, 1))))
                if angle > straightest[0]:
                    straightest = (angle, [a, middle, b])
    return {'largest_bond_angle_degrees': straightest[0], 'atom_ids': straightest[1]}


def native_first(graph, xyz, moving, budget):
    """Return the original isolated native first-pass endpoint and diagnostics."""
    molecule, field = make_field(graph, xyz, moving)
    initial = float(field.CalcEnergy())
    status = int(field.Minimize(maxIts=budget))
    point = molecule.GetConformer().GetPositions()
    energy = float(field.CalcEnergy(tuple(point.ravel())))
    grad = np.array(field.CalcGrad(tuple(point.ravel()))).reshape((-1, 3))[moving]
    return point, {'solver': 'native', 'status': status, 'initial_energy': initial,
                   'energy': energy, 'grad_inf': float(np.max(abs(grad)))}


def first_pass(graph, xyz, moving, budget, policy, *, trace=False):
    """Run one policy, recording preparation and any original-input fallback.

    Preparation consumes 20 of the intermediate iteration budget. A fallback is
    one additional original-budget native attempt; all its elapsed time is
    counted. No policy changes the final native budget or acceptance criteria.
    """
    if policy == 'native':
        point, details = native_first(graph, xyz, moving, budget)
        return point, details, False
    prepared = xyz.copy()
    preparation = None
    prep_seconds = 0.0
    has_preparation = policy in ('prep', 'hybrid')
    has_guard = policy in ('guarded', 'hybrid', 'strict-guarded', 'recover')
    prep_budget = min(20, max(0, budget - 1)) if has_preparation else 0
    if prep_budget:
        began = time.perf_counter()
        prepared, preparation = native_first(graph, xyz, moving, prep_budget)
        prep_seconds = time.perf_counter() - began
    molecule, field = make_field(graph, prepared, moving)
    base = prepared.ravel().copy()
    free = np.flatnonzero(np.repeat(moving, 3))
    accepted = []
    evaluations = [0]

    def objective(active):
        """Evaluate unchanged RDKit UFF energy and analytic free gradients."""
        full = base.copy()
        full[free] = active
        packed = tuple(full)
        energy = float(field.CalcEnergy(packed))
        gradient = np.array(field.CalcGrad(packed))[free]
        evaluations[0] += 1
        return energy, gradient

    def callback(active):
        """Record accepted-iterate signals for diagnosis, outside field changes."""
        # These diagnostic re-evaluations are included in measured solver time.
        energy, gradient = objective(active)
        accepted.append({'energy': energy, 'grad_inf': float(np.max(abs(gradient))),
                         'evaluations': evaluations[0]})

    options = {'maxiter': budget - prep_budget,
               'maxcor': 10, 'gtol': 1e-4,
               'ftol': 0.0 if policy in ('strict', 'strict-guarded') else 1e-12,
               'maxls': 40, 'maxfun': 20000}
    result = minimize(objective, base[free], jac=True, method='L-BFGS-B',
                      options=options, callback=callback if trace else None)
    point = base.copy()
    point[free] = result.x
    point = point.reshape((-1, 3))
    energy, grad = objective(result.x)
    details = {'solver': 'lbfgsb', 'status': int(result.status), 'message': str(result.message),
               'iterations': int(result.nit), 'evaluations': int(result.nfev),
               'diagnostic_evaluations': evaluations[0], 'energy': energy,
               'grad_inf': float(np.max(abs(grad))), 'options': options,
               'accepted_iterates': accepted, 'preparation': preparation,
               'preparation_seconds': prep_seconds}
    fallback = False
    # Relative-energy convergence can occur despite large forces. A claimed
    # success must satisfy SciPy's requested gradient tolerance before this
    # experimental guard accepts it. Iteration-capped finite warm starts remain
    # eligible for the full native final pass, as in ordinary intermediate UFF.
    reason = None
    if not np.isfinite(point).all() or not np.isfinite(energy):
        reason = 'nonfinite solver endpoint'
    elif result.status > 1:
        reason = 'solver failed line search or evaluation'
    elif result.status == 0 and details['grad_inf'] > options['gtol']:
        reason = 'energy convergence without requested gradient convergence'
    if policy == 'recover' and reason:
        # Prepare only after a rejected speculative solve. Starting again from
        # the original input avoids committing its ill-conditioned endpoint.
        # There is at most one prepared retry, then one native control fallback.
        began = time.perf_counter()
        point, recovery, _ = first_pass(graph, xyz, moving, budget, 'prep', trace=trace)
        details.update(prepared_recovery=recovery, prepared_recovery_reason=reason,
                       prepared_recovery_seconds=time.perf_counter() - began)
        if (np.isfinite(point).all() and np.isfinite(recovery['energy'])
                and recovery['status'] <= 1
                and (recovery['status'] != 0 or recovery['grad_inf'] <= options['gtol'])):
            reason = None
    if has_guard and reason:
        began = time.perf_counter()
        point, control = native_first(graph, xyz, moving, budget)
        details.update(fallback_reason=reason, fallback_control=control,
                       fallback_seconds=time.perf_counter() - began)
        fallback = True
    return point, details, fallback


def final_check(graph, point):
    """Apply unchanged production unrestricted native UFF and final validation."""
    intermediate = write_coordinates(graph, point)
    final = helpers._optimize_structure(intermediate, 1500, noise_seed=1000,
                                        collect_timings=True)
    return final, validate_geometry(final)


def main():
    """Measure one snapshot/policy and optionally assert the final-valid symptom."""
    parser = argparse.ArgumentParser()
    parser.add_argument('snapshot', type=Path)
    parser.add_argument('--policy', choices=('plain', 'strict', 'prep', 'guarded',
                                           'hybrid', 'strict-guarded', 'recover', 'native'), required=True)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--assert-valid', action='store_true')
    parser.add_argument('--trace', action='store_true', help='Record accepted iterates in diagnostic runs')
    args = parser.parse_args()
    if args.output.exists():
        parser.error('Choose a fresh output filename')
    with args.snapshot.open('rb') as stream:
        saved = pickle.load(stream)
    graph = saved['graph']
    before = deepcopy(graph)
    original = coordinates(graph)
    moving_ids = saved['kwargs'].get('movable_nodes')
    moving = np.array([moving_ids is None or n in moving_ids for n in graph])
    xyz = original.copy()
    noise = np.random.default_rng(saved['kwargs']['noise_seed']).normal(0, 0.001, xyz.shape)
    xyz[moving] += noise[moving]
    began = time.perf_counter()
    point, details, fallback = first_pass(graph, xyz, moving, saved['max_iterations'],
                                         args.policy, trace=args.trace)
    first_seconds = time.perf_counter() - began
    assert np.array_equal(point[~moving], original[~moving]), 'Frozen coordinates changed'
    began = time.perf_counter()
    final, validation = final_check(graph, point)
    final_seconds = time.perf_counter() - began
    failed_final = None
    recovery_seconds = 0.0
    if args.policy in ('guarded', 'hybrid', 'strict-guarded', 'recover') and not validation['valid'] and not fallback:
        # A final failure also triggers one deterministic original-input native
        # fallback. Keep the failed attempt in cost and diagnostics; never reuse
        # a failed final geometry as the new initial condition for the control.
        failed_final = validation
        began = time.perf_counter()
        point, control = native_first(graph, xyz, moving, saved['max_iterations'])
        assert np.array_equal(point[~moving], original[~moving])
        final, validation = final_check(graph, point)
        recovery_seconds = time.perf_counter() - began
        details.update(fallback_reason='failed final acceptance', fallback_control=control)
        fallback = True
    final_xyz = coordinates(final)
    assert nx.utils.graphs_equal(graph, before), 'Input graph mutated'
    assert list(final) == list(graph) and dict(final.edges) == dict(graph.edges), 'Topology changed'
    centered = final_xyz - final_xyz.mean(axis=0)
    record = dict(saved['metadata'], policy=args.policy, first_seconds=first_seconds,
                  final_seconds=final_seconds, recovery_seconds=recovery_seconds,
                  total_seconds=first_seconds + final_seconds + recovery_seconds,
                  first_pass=details, fallback=fallback, failed_final=failed_final,
                  final_validation=validation, final_optimization=final.graph['uff_optimization'],
                  initial_angles=angle_diagnostics(graph, xyz),
                  first_angles=angle_diagnostics(graph, point),
                  final_rg_angstrom=float(np.sqrt(np.mean(np.sum(centered ** 2, axis=1)))),
                  snapshot_sha256=hashlib.sha256(args.snapshot.read_bytes()).hexdigest(),
                  input_unchanged=True, topology_unchanged=True, frozen_exact=True)
    args.output.write_text(json.dumps(record, indent=2) + '\n')
    np.savez(args.output.with_suffix('.npz'), initial=xyz, intermediate=point, final=final_xyz)
    print(f"[guarded-UFF] {saved['metadata']['name']} {args.policy}: "
          f"valid={validation['valid']}, fallback={fallback}, "
          f"total={record['total_seconds']:.3f}s, gradient={details['grad_inf']:.6g}", flush=True)
    if args.assert_valid:
        assert validation['valid'], validation['reasons']


if __name__ == '__main__':
    main()
