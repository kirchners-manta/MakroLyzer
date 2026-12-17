"""Shared full or staged UFF evaluation of complete placement trial products."""

from contextlib import contextmanager
from contextvars import ContextVar
from copy import deepcopy

from MakroLyzer.builder_modules import globalHelpers
from MakroLyzer.builder_modules.lignin.geometry import validate_geometry


PLACEMENT_POLICY_VERSION = 1
SCREEN_ITERATIONS = 100
REFINE_CANDIDATES = 2
_MODE = ContextVar('lignin_placement_evaluation', default=None)


@contextmanager
def placement_evaluation(mode):
    """Scope full/staged selection to a replay, including nested connectors."""
    if mode not in ('full', 'staged'):
        raise ValueError("placement must be 'full' or 'staged'.")
    token = _MODE.set({'mode': mode, 'winner': None})
    try:
        yield
    finally:
        _MODE.reset(token)


def _quality(graph):
    """Rank usable intermediate geometry before energy (kcal/mol).

    Partial or constrained convergence is not final acceptance. Finite energies,
    bond strain and severe contacts use the same checks as final validation.
    """
    quality = validate_geometry(graph, require_final=False)
    return (not quality['valid'], len(quality['reasons']),
            graph.graph['uff_optimization']['final_energy'])


def _relax(graph, max_iterations, phase):
    """Relax a trial with trace labeling, retaining the enclosing seed/budget."""
    with globalHelpers.optimization_phase(phase):
        return globalHelpers.optimize_structure(graph, max_iterations=max_iterations)


def select_placement(trials, max_iterations=1500, *, second_pass=False):
    """Return the winning payload from ordered (complete graph, payload) trials.

    Full mode preserves the original candidate order, energy ranking and optional
    unconditional second pass. Staged mode screens every candidate for at most
    100 iterations, refines the best two, and widens to the rest only if neither
    yields usable intermediate geometry. Resinol's second pass is conditional on
    nonconvergence or poor geometry. Initial-coordinate payloads are retained:
    placement protocols stay intact; the builder can then warm-start from the
    matching relaxed whole product after committing its chemical topology.
    """
    if not trials:
        raise ValueError('Placement requires at least one complete trial product.')
    state = _MODE.get()
    if state is None or state['mode'] == 'full':
        best_energy, best_payload = float('inf'), None
        for graph, payload in trials:
            relaxed = globalHelpers.optimize_structure(graph, max_iterations=max_iterations)
            energy = relaxed.graph['uff_optimization']['final_energy']
            if second_pass:
                retried = globalHelpers.optimize_structure(relaxed, max_iterations=max_iterations)
                retried_energy = retried.graph['uff_optimization']['final_energy']
                if retried_energy < energy:
                    relaxed, energy = retried, retried_energy
            if energy < best_energy:
                best_energy, best_payload = energy, payload
                if state is not None:
                    state['winner'] = relaxed
        return best_payload

    screened = []
    for index, (graph, payload) in enumerate(trials):
        try:
            relaxed = _relax(graph, min(max_iterations, SCREEN_ITERATIONS), 'screen')
            screened.append((_quality(relaxed), index, relaxed, payload))
        except (ValueError, RuntimeError):
            # Keep trying other real products after an optimizer failure; the
            # enclosing trace retains the precise error and candidate effort.
            continue
    if not screened:
        raise RuntimeError('No placement candidate survived staged UFF screening.')
    screened.sort(key=lambda item: (item[0], item[1]))
    refined = []
    for rank, (_, index, graph, payload) in enumerate(screened):
        try:
            relaxed = _relax(graph, max_iterations, 'refine')
            quality = _quality(relaxed)
            if second_pass and (quality[0] or not relaxed.graph['uff_optimization']['converged']):
                try:
                    retried = _relax(relaxed, max_iterations, 'retry')
                except (ValueError, RuntimeError):
                    retried = None
                if retried is not None and _quality(retried) < quality:
                    relaxed, quality = retried, _quality(retried)
            refined.append((quality, index, payload, relaxed))
        except (ValueError, RuntimeError):
            pass
        if rank + 1 >= REFINE_CANDIDATES and any(not item[0][0] for item in refined):
            break
    if not refined:
        raise RuntimeError('No placement candidate survived staged UFF refinement.')
    # A finite imperfect seed may improve in subsequent growth. Returning it
    # never bypasses the unrestricted final pass or ensemble acceptance checks.
    winner = min(refined, key=lambda item: (item[0], item[1]))
    state['winner'] = winner[3]
    return winner[2]


def use_relaxed_placement(graph, *, mode='staged'):
    """Return a coordinate copy from the matching winning product for this mode.

    Connectors still follow their initial-coordinate placement protocol. Only
    after the complete chemistry is committed does the builder reuse every
    relaxed coordinate, including any moved old atoms, through a verified atom
    mapping. Guarded recovery in full mode also copies the winner's UFF record
    because the coordinates already come from a completed relaxation.
    """
    state = _MODE.get()
    if state is None or state['mode'] != mode or state['winner'] is None:
        return graph
    from MakroLyzer.builder_modules.lignin.plan import matching_atoms
    winner = state['winner']
    mapping = matching_atoms(graph, winner)
    result = graph.copy()
    for node, source in mapping.items():
        result.nodes[node].update((key, winner.nodes[source][key]) for key in ('x', 'y', 'z'))
    if mode == 'full':
        result.graph['uff_optimization'] = deepcopy(winner.graph['uff_optimization'])
    return result
