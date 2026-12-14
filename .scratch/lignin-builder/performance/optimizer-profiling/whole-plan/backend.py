"""Process-local experimental UFF backend for complete production plan replay.

Production files are never edited or installed. Intercept the resolved optimizer
boundary only within a context. Seed and final relaxation remain native; all
placement/growth calls share the real noise seeds, budgets and movable graph IDs.
"""

from contextlib import contextmanager
from copy import deepcopy
from pathlib import Path
import sys
import time

import networkx as nx
import numpy as np
from rdkit.Chem import AllChem

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / 'guarded'))
from experiment import coordinates, first_pass, make_field, write_coordinates
from MakroLyzer.builder_modules import globalHelpers as helpers
from MakroLyzer.builder_modules.lignin.geometry import validate_geometry


class ReplayBackend:
    """Record all speculative/recovery work while preserving the optimizer seam."""

    def __init__(self, native, method):
        """Retain the original optimizer and method for one fresh strand attempt."""
        self.native = native
        self.method = method
        self.calls = []
        self.last_growth = None

    @staticmethod
    def rejected(point, details):
        """Reject nonfinite/failed endpoints and energy-only claimed convergence."""
        return (not np.isfinite(point).all() or not np.isfinite(details['energy'])
                or not np.isfinite(details['grad_inf']) or details['status'] > 1
                or (details['status'] == 0 and details['grad_inf'] > 1e-4))

    @staticmethod
    def strained(molecule, point):
        """Apply production's 15% UFF bond-length trigger for a noise retry."""
        for bond in molecule.GetBonds():
            a, b = bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()
            _, reference = AllChem.GetUFFBondStretchParams(molecule, a, b)
            if abs(np.linalg.norm(point[a] - point[b]) - reference) > .15 * reference:
                return True
        return False

    def trial(self, graph, moving, noise_seed, budget, scale, record):
        """Run speculative UFF and at most one prepared retry from the same input."""
        point = coordinates(graph)
        noise = np.random.default_rng(noise_seed).normal(0, scale, point.shape)
        point[moving] += noise[moving]
        molecule, field = make_field(graph, point, moving)
        initial = float(field.CalcEnergy())
        details = None
        for policy in ('plain', 'prep'):
            began = time.perf_counter()
            try:
                candidate, details, _ = first_pass(graph, point, moving, budget, policy)
            except (RuntimeError, ValueError) as error:
                record['trials'].append({'policy': policy, 'noise_scale': scale,
                                         'error': str(error),
                                         'seconds': time.perf_counter() - began})
                continue
            accepted = not self.rejected(candidate, details)
            record['trials'].append({'policy': policy, 'noise_scale': scale,
                                     'seconds': time.perf_counter() - began,
                                     'accepted_as_warm_start': accepted, **details})
            if accepted:
                assert np.array_equal(candidate[~moving], coordinates(graph)[~moving])
                return candidate, initial, details['energy'], molecule
        return None

    def intermediate(self, graph, budget, kwargs, record):
        """Preserve full-field interactions, coordinate isolation and strain retry.

        The 0.01-A noise retry uses the original input and noise seed, exactly as
        production does. A rejected/invalid warm start uses one full native call,
        including production's own strain retry, from the original graph.
        """
        moving_ids = kwargs.get('movable_nodes')
        moving = np.array([moving_ids is None or n in moving_ids for n in graph])
        original = deepcopy(graph)
        candidate = self.trial(graph, moving, kwargs['noise_seed'], budget, .001, record)
        if candidate is not None and self.strained(candidate[3], candidate[0]):
            retry = self.trial(graph, moving, kwargs['noise_seed'], budget, .01, record)
            if retry is not None and retry[2] < candidate[2]:
                candidate = retry
        if candidate is None:
            record['native_fallback_reason'] = 'rejected alternative and prepared endpoints'
        else:
            point, initial, energy, _ = candidate
            result = write_coordinates(graph, point)
            # Warm starts are deliberately uncertified: the builder must obtain
            # convergence from its unrestricted native final pass before export.
            result.graph['uff_optimization'] = {
                'converged': False, 'status': 1, 'initial_energy': initial,
                'final_energy': energy, 'max_iterations': budget,
                'minimizations': [{'status': 1, 'initial_energy': initial, 'final_energy': energy}]}
            if moving_ids is not None:
                result.graph['uff_optimization'].update(scope='local', movable_atoms=int(moving.sum()),
                                                       fixed_atoms=int((~moving).sum()))
            quality = validate_geometry(result, require_final=False)
            record['warm_start_validation'] = quality
            if quality['valid']:
                assert nx.utils.graphs_equal(graph, original), 'Optimizer mutated its input'
                assert np.array_equal(coordinates(result)[~moving], coordinates(graph)[~moving])
                return result
            record['native_fallback_reason'] = 'warm-start bond/clash validation failed'
        result = self.native(graph, budget, **kwargs)
        assert nx.utils.graphs_equal(graph, original), 'Native fallback mutated its input'
        assert np.array_equal(coordinates(result)[~moving], coordinates(graph)[~moving])
        # A native intermediate fallback also remains a warm start for this
        # experiment; it cannot substitute for the final native certificate.
        result.graph['uff_optimization'].update(converged=False, status=1)
        return result

    def __call__(self, graph, max_iterations=1500, **kwargs):
        """Dispatch the actual production stage, retaining native final acceptance."""
        trace = helpers._OPTIMIZATION_CONTEXT.get()
        stage = trace['stage'] if trace else 'unscoped'
        record = {'stage': stage, 'step': trace.get('step') if trace else None,
                  'phase': trace.get('phase') if trace else None,
                  'atoms': len(graph), 'budget': max_iterations, 'trials': []}
        self.calls.append(record)
        began = time.perf_counter()
        try:
            if self.method == 'native' or stage not in ('placement', 'relaxation', 'final'):
                return self.native(graph, max_iterations, **kwargs)
            if stage != 'final':
                if stage == 'relaxation':
                    # Preserve the last complete pre-growth product for bounded
                    # final recovery. Its chemistry is already committed/verified.
                    self.last_growth = (deepcopy(graph), max_iterations, deepcopy(kwargs))
                return self.intermediate(graph, max_iterations, kwargs, record)
            try:
                result = self.native(graph, max_iterations, **kwargs)
                quality = validate_geometry(result)
            except (RuntimeError, ValueError) as error:
                record['first_final_error'] = str(error)
                result, quality = None, {'valid': False, 'reasons': [str(error)]}
            record['first_final_validation'] = quality
            if not quality['valid'] and self.last_growth is not None:
                source, budget, source_options = self.last_growth
                record['final_recovery'] = True
                record['failed_final_validation'] = quality
                native_growth = self.native(source, budget, **source_options)
                result = self.native(native_growth, max_iterations, **kwargs)
                record['recovered_final_validation'] = validate_geometry(result)
            if result is None:
                raise RuntimeError('; '.join(quality['reasons']))
            return result
        except (RuntimeError, ValueError) as error:
            record['error'] = str(error)
            raise
        finally:
            record['seconds'] = time.perf_counter() - began


@contextmanager
def diagnostic_backend(method):
    """Temporarily replace only the private optimizer, restoring it on all exits."""
    if method not in ('native', 'guarded'):
        raise ValueError('Unknown diagnostic solver')
    original = helpers._optimize_structure
    backend = ReplayBackend(original, method)
    helpers._optimize_structure = backend
    try:
        yield backend
    finally:
        helpers._optimize_structure = original
