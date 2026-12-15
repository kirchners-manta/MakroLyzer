"""Equal-budget uninterrupted final optimization, retaining the native algorithm."""

from contextlib import contextmanager

from methods import ReplayBackend
from MakroLyzer.builder_modules import globalHelpers as helpers


@contextmanager
def diagnostic_single_backend(method):
    """Allow 3000 iterations on the first native final; keep old recovery limits.

    This has the same initial final ceiling as 1500+1500 continuation, but avoids
    resetting numerical optimizer information halfway through. Convergence
    tolerances, noise, UFF terms and all intermediate behavior remain unchanged.
    Native controls retain their original 1500 limit. All actual limits are
    recorded, and the original private optimizer is restored on every exit.
    """
    original = helpers._optimize_structure
    extended = [False]
    backend = None

    def native_final(graph, max_iterations=1500, **kwargs):
        trace = helpers._OPTIMIZATION_CONTEXT.get()
        if (trace and trace['stage'] == 'final' and max_iterations == 1500 and not extended[0]):
            extended[0] = True
            backend.calls[-1].update(final_policy='single3000', initial_native_limit=3000,
                                    recovery_native_limit=1500)
            return original(graph, 3000, **kwargs)
        return original(graph, max_iterations, **kwargs)

    backend = ReplayBackend(original if method == 'native' else native_final, method)
    helpers._optimize_structure = backend
    try:
        yield backend
    finally:
        helpers._optimize_structure = original
