"""Whole-plan experiment: one bounded native continuation before old recovery."""

from contextlib import contextmanager
from copy import deepcopy
import os
import time

from methods import native_continuation, ReplayBackend
from MakroLyzer.builder_modules import globalHelpers as helpers
from MakroLyzer.builder_modules.lignin.geometry import validate_geometry


class FinalBackend(ReplayBackend):
    """Keep the old guarded growth policy and change only final failure handling."""

    def __call__(self, graph, max_iterations=1500, **kwargs):
        """Try one no-noise continuation, then the original bounded recovery path."""
        trace = helpers._OPTIMIZATION_CONTEXT.get()
        if self.method == 'native' or trace is None or trace['stage'] != 'final':
            return super().__call__(graph, max_iterations, **kwargs)
        record = {'stage': 'final', 'step': trace.get('step'), 'phase': trace.get('phase'),
                  'atoms': len(graph), 'budget': max_iterations, 'trials': [],
                  'final_policy': 'continue1500'}
        self.calls.append(record)
        began = time.perf_counter()
        try:
            try:
                result = self.native(graph, max_iterations, **kwargs)
                quality = validate_geometry(result)
                record['first_final_optimization'] = deepcopy(result.graph['uff_optimization'])
            except (RuntimeError, ValueError) as error:
                record['first_final_error'] = str(error)
                result, quality = None, {'valid': False, 'reasons': [str(error)]}
            record['first_final_validation'] = quality
            # Continue only finite native endpoints whose sole failure is
            # convergence. Bond/clash failures retain the old recovery path.
            if (result is not None and not quality['valid']
                    and quality.get('max_relative_bond_error', float('inf')) <= quality['bond_tolerance']
                    and quality.get('severe_clashes', 1) == 0
                    and not result.graph['uff_optimization']['converged']):
                try:
                    continued, details = native_continuation(result, 1500,
                        source_graph=graph, noise_seed=kwargs['noise_seed'])
                    record['continuation'] = details
                    if details['validation']['valid']:
                        return continued
                except (RuntimeError, ValueError) as error:
                    record['continuation_error'] = str(error)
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
        finally:
            record['seconds'] = time.perf_counter() - began


@contextmanager
def diagnostic_final_backend(method):
    """Install the final-stage variant only inside one isolated replay process."""
    if os.environ.get('MAKRO_FINAL_POLICY', 'continue1500') != 'continue1500':
        raise ValueError('Unknown final-stage experiment')
    native = helpers._optimize_structure
    backend = FinalBackend(native, method)
    helpers._optimize_structure = backend
    try:
        yield backend
    finally:
        helpers._optimize_structure = native
