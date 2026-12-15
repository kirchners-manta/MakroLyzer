"""Final-stage scientific regressions on real captured production endpoints."""

from copy import deepcopy
import json
from pathlib import Path
import pickle

import networkx as nx
import numpy as np
import pytest

from methods import native_continuation, continuation_field, coordinates
from final_backend import diagnostic_final_backend
from single_backend import diagnostic_single_backend
from MakroLyzer.builder_modules import globalHelpers as helpers
from MakroLyzer.builder_modules.lignin.builder import LigninBuilder
from MakroLyzer.builder_modules.lignin.geometry import validate_geometry

ROOT = Path(__file__).resolve().parent


def load_case(name):
    """Load only the trusted pre/post inputs captured from the declared jobs."""
    folder = ROOT / 'captures' / name
    with (folder / 'pre.pkl').open('rb') as stream:
        pre = pickle.load(stream)
    with (folder / 'post.pkl').open('rb') as stream:
        post = pickle.load(stream)
    return pre, post, folder


def test_original_field_and_no_noise_continuation_preserve_the_input():
    """Preserve actual field membership and geometry before native continuation."""
    pre, post, folder = load_case('mixed16-global-seed1-guarded')
    before = deepcopy(post['graph'])
    molecule, field = continuation_field(post['graph'], pre['graph'], pre['kwargs']['noise_seed'])
    expected = np.load(folder / 'native-gradient.npz')
    assert np.array_equal(molecule.GetConformer().GetPositions(), expected['xyz'])
    assert abs(field.CalcEnergy() - post['metadata']['native_field_energy']) < 1e-8
    assert np.max(abs(np.array(field.CalcGrad()) - expected['gradient'])) < 1e-8
    result, info = native_continuation(post['graph'], 1500,
        source_graph=pre['graph'], noise_seed=pre['kwargs']['noise_seed'])
    assert info['validation']['valid']
    assert result.graph['uff_optimization']['converged'] is True
    assert nx.utils.graphs_equal(post['graph'], before)
    assert list(result) == list(before) and dict(result.edges) == dict(before.edges)


def test_failed_continuation_is_not_accepted():
    """The actual beta-ether failure remains failed after a bounded extension."""
    pre, post, _ = load_case('beta14-global-seed0-guarded')
    result, info = native_continuation(post['graph'], 500,
        source_graph=pre['graph'], noise_seed=pre['kwargs']['noise_seed'])
    assert not info['validation']['valid']
    assert not result.graph['uff_optimization']['converged']
    assert 'Final UFF optimization did not converge.' in info['validation']['reasons']


def test_real_builder_continues_one_failed_final_before_growth_recovery(monkeypatch):
    """Exercise the new branch at the real native boundary with valid UFF geometry."""
    original = helpers._optimize_structure
    hits = []

    def failed_final(graph, max_iterations=1500, **kwargs):
        result = original(graph, max_iterations, **kwargs)
        trace = helpers._OPTIMIZATION_CONTEXT.get()
        if trace['stage'] == 'final':
            hits.append(1)
            result.graph['uff_optimization'].update(status=1, converged=False)
        return result

    monkeypatch.setattr(helpers, '_optimize_structure', failed_final)
    raw = json.loads((ROOT.parents[1] / 'scaling-staged/plan-4.json').read_text())
    with helpers.optimization_trace(0, intermediate_iterations=500):
        with diagnostic_final_backend('guarded') as backend:
            graph = LigninBuilder(raw, relaxation='local', placement='staged').run()
    assert helpers._optimize_structure is failed_final
    assert len(hits) == 1
    final = next(c for c in backend.calls if c['stage'] == 'final')
    assert final['continuation']['validation']['valid']
    assert 'final_recovery' not in final
    assert validate_geometry(graph)['valid']


def test_final_policy_scope_is_restored_on_error():
    """A failed diagnostic run cannot leave the private optimizer patched."""
    original = helpers._optimize_structure
    with pytest.raises(RuntimeError):
        with diagnostic_final_backend('guarded'):
            raise RuntimeError('scope failure')
    assert helpers._optimize_structure is original


def test_uninterrupted_pass_resolves_captured_beta_failure():
    """The real beta failure passes at the same total 3000-iteration ceiling.

    Two restarted 1500 passes failed on this input. This regression uses one
    native call from its actual pre-final input and unchanged force/energy tolerances.
    """
    pre, post, _ = load_case('beta14-global-seed0-guarded')
    assert not post['graph'].graph['uff_optimization']['converged']
    before = deepcopy(pre['graph'])
    result = helpers._optimize_structure(pre['graph'], 3000, **pre['kwargs'])
    assert validate_geometry(result)['valid']
    assert nx.utils.graphs_equal(pre['graph'], before)


def test_single_policy_changes_only_first_final_ceiling(monkeypatch):
    """Intermediate caps stay at 500 while the final native pass can reach 3000."""
    original = helpers._optimize_structure
    calls = []

    def observed(graph, max_iterations=1500, **kwargs):
        trace = helpers._OPTIMIZATION_CONTEXT.get()
        calls.append((trace['stage'], max_iterations))
        return original(graph, max_iterations, **kwargs)

    monkeypatch.setattr(helpers, '_optimize_structure', observed)
    raw = json.loads((ROOT.parents[1] / 'scaling-staged/plan-4.json').read_text())
    with helpers.optimization_trace(0, intermediate_iterations=500):
        with diagnostic_single_backend('guarded'):
            result = LigninBuilder(raw, relaxation='local', placement='staged').run()
    assert helpers._optimize_structure is observed
    assert [budget for stage, budget in calls if stage == 'final'] == [3000]
    assert all(budget <= 500 for stage, budget in calls if stage in ('placement', 'relaxation'))
    assert result.graph['uff_optimization']['max_iterations'] == 3000
    assert validate_geometry(result)['valid']


def test_single_policy_keeps_original_recovery_budget(monkeypatch):
    """One failed enlarged final does not silently enlarge every recovery pass.

    Inject only a nonconvergent status at the actual native boundary; coordinates,
    energies and chemistry come from real UFF. Recovery must remain 500/1500.
    """
    original = helpers._optimize_structure
    final_budgets = []

    def failed_first(graph, max_iterations=1500, **kwargs):
        result = original(graph, max_iterations, **kwargs)
        if helpers._OPTIMIZATION_CONTEXT.get()['stage'] == 'final':
            final_budgets.append(max_iterations)
            if len(final_budgets) == 1:
                result.graph['uff_optimization'].update(status=1, converged=False)
        return result

    monkeypatch.setattr(helpers, '_optimize_structure', failed_first)
    raw = json.loads((ROOT.parents[1] / 'scaling-staged/plan-4.json').read_text())
    with helpers.optimization_trace(0, intermediate_iterations=500):
        with diagnostic_single_backend('guarded') as backend:
            result = LigninBuilder(raw, relaxation='local', placement='staged').run()
    assert helpers._optimize_structure is failed_first
    assert final_budgets == [3000, 500, 1500]
    assert next(c for c in backend.calls if c['stage'] == 'final')['final_recovery']
    assert validate_geometry(result)['valid']
