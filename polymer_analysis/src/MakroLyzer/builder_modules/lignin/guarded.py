"""Experimental guarded intermediate UFF optimization for lignin replay.

SciPy proposes warm starts using the same RDKit UFF potential. Native UFF
continues to certify unrestricted final geometry; a failed speculative solve
falls back to the original graph and native optimizer.
"""

from copy import deepcopy

import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem
from scipy.optimize import minimize

from MakroLyzer.builder_modules import globalHelpers
from MakroLyzer.builder_modules.lignin.geometry import validate_geometry
from MakroLyzer.builder_modules.lignin.placement import use_relaxed_placement


def _coordinates(graph):
    """Return graph-order coordinates as an independent array in angstrom."""
    return np.array([[graph.nodes[n][key] for key in ('x', 'y', 'z')] for n in graph], dtype=float)


def _field(graph, positions, moving):
    """Build the full UFF potential with optional fixed atoms at given positions."""
    molecule = globalHelpers.molecule_from_graph(graph)
    if not AllChem.UFFHasAllMoleculeParams(molecule):
        raise ValueError('UFF parameters are unavailable for one or more atoms.')
    conformer = Chem.Conformer(len(graph))
    conformer.Set3D(True)
    for index, position in enumerate(positions):
        conformer.SetAtomPosition(index, tuple(map(float, position)))
    molecule.AddConformer(conformer)
    field = AllChem.UFFGetMoleculeForceField(molecule, ignoreInterfragInteractions=False)
    if field is None:
        raise ValueError('Could not construct the UFF force field.')
    for index in np.flatnonzero(~moving):
        field.AddFixedPoint(int(index))
    if not moving.all():
        field.Initialize()
    return molecule, field


def _write_coordinates(graph, positions):
    """Return an independent graph containing the given graph-order coordinates."""
    result = deepcopy(graph)
    for node, position in zip(result, positions):
        result.nodes[node].update(zip(('x', 'y', 'z'), map(float, position)))
    return result


def _trial(graph, positions, moving, budget, prepare):
    """Try SciPy UFF, optionally preceded by a short native preparation.

    Return coordinates, energy in kcal/mol, and compact solver diagnostics.
    A preparation uses at most 20 iterations from the same intermediate budget.
    """
    prep_budget = min(20, max(0, budget - 1)) if prepare else 0
    prepared = positions.copy()
    if prep_budget:
        molecule, field = _field(graph, prepared, moving)
        field.Minimize(maxIts=prep_budget)
        prepared = molecule.GetConformer().GetPositions()
    molecule, field = _field(graph, prepared, moving)
    base = prepared.ravel().copy()
    free = np.flatnonzero(np.repeat(moving, 3))

    def objective(active):
        """Evaluate UFF energy and the analytic gradient of movable coordinates."""
        full = base.copy()
        full[free] = active
        packed = tuple(full)
        return float(field.CalcEnergy(packed)), np.asarray(field.CalcGrad(packed))[free]

    result = minimize(objective, base[free], jac=True, method='L-BFGS-B',
                      options={'maxiter': budget - prep_budget, 'maxcor': 10,
                               'gtol': 1e-4, 'ftol': 1e-12, 'maxls': 40, 'maxfun': 20000})
    point = base.copy()
    point[free] = result.x
    point = point.reshape((-1, 3))
    energy, gradient = objective(result.x)
    gradient_max = float(np.max(np.abs(gradient)))
    accepted = (np.isfinite(point).all() and np.isfinite(energy) and np.isfinite(gradient_max)
                and result.status <= 1 and (result.status != 0 or gradient_max <= 1e-4))
    return point, energy, {'policy': 'prepared' if prepare else 'plain',
                           'status': int(result.status), 'iterations': int(result.nit),
                           'energy': energy if np.isfinite(energy) else None,
                           'gradient_max': gradient_max if np.isfinite(gradient_max) else None,
                           'accepted': bool(accepted)}


class GuardedOptimizer:
    """Provide bounded guarded intermediate proposals for one strand attempt."""

    def __init__(self, native, *, require_convergence=True):
        """Store native UFF and its convergence policy, without a recovery graph."""
        self.native = native
        self.require_convergence = require_convergence
        self.last_growth = None

    def _intermediate(self, graph, budget, stage, diagnostics, options):
        """Try guarded proposals, placement recovery, then native UFF."""
        positions = _coordinates(graph)
        if not len(graph) or not np.isfinite(positions).all():
            raise ValueError('Optimization requires a nonempty graph with finite coordinates.')
        movable = options.get('movable_nodes')
        moving = np.array([movable is None or node in movable for node in graph])
        trials = diagnostics.setdefault('guarded_trials', [])
        candidate = None
        # Match the native 0.001 Å displacement and its 0.01 Å strain retry.
        for scale in (0.001, 0.01):
            noisy = positions.copy()
            noise = np.random.default_rng(options['noise_seed']).normal(0, scale, noisy.shape)
            noisy[moving] += noise[moving]
            selected = None
            for prepare in (False, True):
                try:
                    point, energy, details = _trial(graph, noisy, moving, budget, prepare)
                except (RuntimeError, ValueError) as error:
                    trials.append({'policy': 'prepared' if prepare else 'plain', 'error': str(error),
                                   'noise_scale': scale})
                    continue
                details['noise_scale'] = scale
                trials.append(details)
                if details['accepted']:
                    selected = (point, energy)
                    break
            if selected is None:
                break
            molecule, field = _field(graph, noisy, moving)
            strained = any(abs(np.linalg.norm(selected[0][bond.GetBeginAtomIdx()] -
                                               selected[0][bond.GetEndAtomIdx()]) -
                               AllChem.GetUFFBondStretchParams(molecule, bond.GetBeginAtomIdx(),
                                                               bond.GetEndAtomIdx())[1]) >
                           0.15 * AllChem.GetUFFBondStretchParams(molecule, bond.GetBeginAtomIdx(),
                                                                 bond.GetEndAtomIdx())[1]
                           for bond in molecule.GetBonds())
            initial = float(field.CalcEnergy())
            if candidate is None or selected[1] < candidate[1]:
                candidate = (selected[0], selected[1], initial)
            if not strained:
                break
        if candidate is not None:
            point, energy, initial = candidate
            result = _write_coordinates(graph, point)
            result.graph['uff_optimization'] = {
                'converged': False, 'status': 1, 'initial_energy': initial, 'final_energy': energy,
                'max_iterations': budget,
                'minimizations': [{'status': 1, 'initial_energy': initial, 'final_energy': energy}]}
            if movable is not None:
                result.graph['uff_optimization'].update(scope='local', movable_atoms=int(moving.sum()),
                                                       fixed_atoms=int((~moving).sum()))
            quality = validate_geometry(result, require_final=False)
            diagnostics['guarded_validation'] = quality
            if quality['valid']:
                return result
        if stage == 'relaxation' and movable is None:
            # Full placement ranks candidates after UFF but commits the initial
            # coordinates. Recover the checked placement before sending that
            # same initial geometry to native UFF. Local replay keeps its scope.
            try:
                recovery = use_relaxed_placement(graph, mode='full')
            except ValueError as error:
                diagnostics['guarded_placement_validation'] = {'valid': False, 'reasons': [str(error)]}
                recovery = graph
            if recovery is not graph:
                quality = validate_geometry(recovery, require_final=False)
                diagnostics['guarded_placement_validation'] = quality
                if quality['valid']:
                    return recovery
        diagnostics['guarded_fallback'] = True
        diagnostics['guarded_fallback_budget'] = budget
        result = self.native(graph, budget, **options)
        result.graph['uff_optimization'].update(converged=False, status=1)
        return result

    def __call__(self, graph, budget, *, stage, diagnostics, **options):
        """Return an optimized graph and append guarded work to its trace record."""
        if stage in ('placement', 'relaxation'):
            result = self._intermediate(graph, budget, stage, diagnostics, options)
            if stage == 'relaxation':
                # If growth needed placement recovery, start any final retry
                # from those recovered coordinates instead of the failed input.
                recovered = diagnostics.get('guarded_placement_validation', {}).get('valid')
                self.last_growth = (deepcopy(result if recovered else graph), budget, deepcopy(options))
            return result
        if stage != 'final':
            return self.native(graph, budget, **options)
        diagnostics['guarded_native_budgets'] = [budget]
        try:
            result = self.native(graph, budget, **options)
            quality = validate_geometry(result, require_convergence=self.require_convergence)
        except (RuntimeError, ValueError) as error:
            result = None
            quality = {'valid': False, 'reasons': [str(error)]}
        diagnostics['guarded_first_final_validation'] = quality
        if not quality['valid'] and self.last_growth is not None:
            # Retry from the original pre-growth graph, never a failed final.
            source, growth_budget, growth_options = self.last_growth
            diagnostics['guarded_final_recovery'] = True
            growth_budget = min(500, growth_budget)
            diagnostics['guarded_native_budgets'].append(growth_budget)
            recovery = self.native(source, growth_budget, **growth_options)
            diagnostics['guarded_native_budgets'].append(min(1500, budget))
            result = self.native(recovery, min(1500, budget), **options)
            diagnostics['guarded_recovery_validation'] = validate_geometry(
                result, require_convergence=self.require_convergence)
        if result is None:
            raise RuntimeError('; '.join(quality['reasons']))
        return result
