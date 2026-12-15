"""Scientific regression checks on the real captured UFF failure and local input.

Run with pytest from polymer_analysis/. These tests intentionally use trusted
captured intermediates rather than cutting molecules into unreachable fragments.
They cover the diagnostic prototype, not an installed production solver backend.
"""

from copy import deepcopy
from pathlib import Path
import pickle
import subprocess
import sys

import networkx as nx
import numpy as np

from experiment import coordinates, final_check, first_pass

ROOT = Path(__file__).resolve().parent


def load_case(mode='global'):
    """Return the immutable replay input and the actual production noise/mobility."""
    path = ROOT.parent / f'beta-{mode}/beta-{mode}-n14-seed0.pkl'
    with path.open('rb') as stream:
        saved = pickle.load(stream)
    graph = saved['graph']
    moving_ids = saved['kwargs'].get('movable_nodes')
    moving = np.array([moving_ids is None or n in moving_ids for n in graph])
    xyz = coordinates(graph)
    noise = np.random.default_rng(saved['kwargs']['noise_seed']).normal(0, 0.001, xyz.shape)
    xyz[moving] += noise[moving]
    return graph, xyz, moving, saved['max_iterations']


def test_plain_solver_reproduces_the_original_failure():
    """Keep the red control: solver success with huge forces fails final UFF."""
    graph, xyz, moving, budget = load_case()
    point, details, fallback = first_pass(graph, xyz, moving, budget, 'plain')
    assert details['status'] == 0 and details['grad_inf'] > 1e6
    assert not fallback
    _, validation = final_check(graph, point)
    assert not validation['valid']
    assert validation['reasons'] == ['Final UFF optimization did not converge.']


def test_prepared_recovery_fixes_the_captured_failure():
    """A rejected endpoint gets one prepared retry while input chemistry stays intact."""
    graph, xyz, moving, budget = load_case()
    before = deepcopy(graph)
    point, details, fallback = first_pass(graph, xyz, moving, budget, 'recover')
    assert 'prepared_recovery' in details and not fallback
    assert details['prepared_recovery']['options']['maxiter'] == budget - 20
    assert nx.utils.graphs_equal(graph, before)
    final, validation = final_check(graph, point)
    assert validation['valid']
    assert list(final) == list(graph) and dict(final.edges) == dict(graph.edges)


def test_direct_guard_replays_the_original_native_control():
    """If recovery is disabled, fallback must start from the original coordinates."""
    graph, xyz, moving, budget = load_case()
    point, details, fallback = first_pass(graph, xyz, moving, budget, 'guarded')
    assert fallback
    assert details['fallback_reason'] == 'energy convergence without requested gradient convergence'
    control = np.load(ROOT.parent / 'beta-global-n14-seed0-native-r0.npz')
    assert np.array_equal(point, control['intermediate'])
    final, validation = final_check(graph, point)
    assert validation['valid']
    assert np.array_equal(coordinates(final), control['final'])


def test_local_solver_preserves_exact_fixed_coordinates():
    """Retain the complete field/environment while moving only the actual region."""
    graph, xyz, moving, budget = load_case('local')
    assert moving.any() and (~moving).any()
    before = deepcopy(graph)
    point, _, _ = first_pass(graph, xyz, moving, budget, 'recover')
    assert np.array_equal(point[~moving], coordinates(graph)[~moving])
    assert nx.utils.graphs_equal(graph, before)
    _, validation = final_check(graph, point)
    assert validation['valid']


def test_final_acceptance_failure_triggers_original_input_fallback(tmp_path):
    """Exercise the second guard with the actual strict-stopping failure path.

    Disabling relative-energy stopping reaches the iteration ceiling at the bad
    endpoint; it bypasses the claimed-success guard, then fails final convergence.
    No mocked failure or invented molecular state is required.
    """
    import json
    output = tmp_path / 'strict-guarded.json'
    result = subprocess.run([sys.executable, str(ROOT / 'experiment.py'),
        str(ROOT.parent / 'beta-global/beta-global-n14-seed0.pkl'),
        '--policy', 'strict-guarded', '--assert-valid', '--output', str(output)],
        capture_output=True, text=True, timeout=90)
    assert result.returncode == 0, result.stdout + result.stderr
    data = json.loads(output.read_text())
    assert data['fallback'] and data['failed_final'] is not None
    assert data['first_pass']['fallback_reason'] == 'failed final acceptance'
    assert data['recovery_seconds'] > 0
    control = np.load(ROOT.parent / 'beta-global-n14-seed0-native-r0.npz')
    recovered = np.load(output.with_suffix('.npz'))
    assert np.array_equal(recovered['intermediate'], control['intermediate'])
    assert np.array_equal(recovered['final'], control['final'])
