"""Bounded final-stage alternatives with unchanged UFF and native acceptance.

Helpers return independent graphs and scalar diagnostics. Energies are kcal/mol,
coordinates Angstrom and gradients kcal/mol/Angstrom. Final optimization releases
all atoms. Native continuation reconstructs the original field at its original
setup coordinates, then installs the endpoint. It adds no new noise and does
not retain a previous BFGS Hessian.
"""

from copy import deepcopy
from pathlib import Path
import sys
import time

import networkx as nx
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / 'whole-plan'))
from backend import ReplayBackend, coordinates, first_pass, make_field, write_coordinates
from MakroLyzer.builder_modules.lignin.geometry import validate_geometry


def continuation_field(graph, source_graph, noise_seed):
    """Reconstruct the selected original native field, preserving its interactions.

    Field construction can depend on initial coordinates. Building directly at
    the endpoint would subtly change the potential. Recreate the selected native
    noise trial at its original setup point, then move its conformer to the saved
    endpoint without rebuilding contributions. This also handles a selected
    production 0.01-A strain retry. Native minimizer history is not persisted.
    """
    selected = graph.graph['uff_optimization']
    index = min(range(len(selected['minimizations'])),
                key=lambda i: (abs(selected['minimizations'][i]['final_energy'] - selected['final_energy'])
                               if selected['minimizations'][i]['final_energy'] is not None else float('inf')))
    scale = .001 if index == 0 else .01
    initial = coordinates(source_graph)
    initial += np.random.default_rng(noise_seed).normal(0, scale, initial.shape)
    molecule, field = make_field(source_graph, initial, np.ones(len(graph), dtype=bool))
    assert list(source_graph) == list(graph)
    for i, point in enumerate(coordinates(graph)):
        molecule.GetConformer().SetAtomPosition(i, tuple(map(float, point)))
    field.Initialize()
    energy = float(field.CalcEnergy())
    assert abs(energy - selected['final_energy']) < 1e-8, 'Original field reconstruction drift'
    return molecule, field


def native_continuation(graph, budget=500, *, source_graph, noise_seed):
    """Continue the selected endpoint with native tolerances and no new noise.

    Reconstruct the selected original field before setting endpoint coordinates,
    preserving its interaction membership and the original native tolerances.
    """
    before = deepcopy(graph)
    point = coordinates(graph)
    began = time.perf_counter()
    molecule, field = continuation_field(graph, source_graph, noise_seed)
    initial = float(field.CalcEnergy())
    status = int(field.Minimize(maxIts=budget, forceTol=1e-4, energyTol=1e-6))
    final = float(field.CalcEnergy())
    xyz = molecule.GetConformer().GetPositions()
    assert np.isfinite(xyz).all() and np.isfinite([initial, final]).all()
    result = write_coordinates(graph, xyz)
    result.graph['uff_optimization'] = {
        'converged': status == 0, 'status': status, 'initial_energy': initial,
        'final_energy': final, 'max_iterations': budget,
        'minimizations': [{'status': status, 'initial_energy': initial, 'final_energy': final}]}
    quality = validate_geometry(result)
    details = {'budget': budget, 'seconds': time.perf_counter() - began,
               'initial_energy': initial, 'final_energy': final,
               'rebuilt_field_energy_difference': initial - graph.graph['uff_optimization']['final_energy'],
               'validation': quality}
    assert nx.utils.graphs_equal(graph, before)
    return result, details


def polish_then_native(graph, native, budget=1500, *, noise_seed=0, collect_timings=True):
    """Prepare all coordinates with L-BFGS-B, then run the original native final.

    Use the original noisy final input for speculative/prepared alternatives.
    Quality-first selection avoids choosing an unusable low-energy endpoint.
    SciPy success never certifies a structure; the untouched native function and
    existing validator supply acceptance. Rejected polishing falls back to native
    from the original pre-final graph. All speculative/recovery cost is counted.
    """
    before = deepcopy(graph)
    xyz = coordinates(graph)
    xyz += np.random.default_rng(noise_seed).normal(0, .001, xyz.shape)
    moving = np.ones(len(graph), dtype=bool)
    began = time.perf_counter()
    trials = []
    candidates = []
    for policy in ('plain', 'prep'):
        started = time.perf_counter()
        try:
            point, details, _ = first_pass(graph, xyz, moving, budget, policy)
            trial = dict(policy=policy, seconds=time.perf_counter() - started, **details)
            if np.isfinite(point).all() and np.isfinite(details['energy']):
                candidate = write_coordinates(graph, point)
                candidate.graph['uff_optimization'] = {
                    'initial_energy': details['energy'], 'final_energy': details['energy']}
                quality = validate_geometry(candidate, require_final=False)
                trial['warm_start_validation'] = quality
                candidates.append(((not quality['valid'], len(quality['reasons']), details['energy']), candidate))
            trial['rejected_by_residual_guard'] = ReplayBackend.rejected(point, details)
        except (RuntimeError, ValueError) as error:
            trial = {'policy': policy, 'seconds': time.perf_counter() - started, 'error': str(error)}
        trials.append(trial)
        if (candidates and not min(candidates, key=lambda x: x[0])[0][0]
                and trial.get('rejected_by_residual_guard') is False):
            break
    usable = [c for key, c in sorted(candidates, key=lambda x: x[0]) if not key[0]]
    start = usable[0] if usable else graph
    preparation_seconds = time.perf_counter() - began
    started = time.perf_counter()
    result = native(start, budget, noise_seed=noise_seed, collect_timings=collect_timings)
    quality = validate_geometry(result)
    record = {'trials': trials, 'preparation_seconds': preparation_seconds,
              'native_seconds': time.perf_counter() - started,
              'fallback_to_unpolished_input': not bool(usable), 'validation': quality}
    assert nx.utils.graphs_equal(graph, before)
    return result, record
