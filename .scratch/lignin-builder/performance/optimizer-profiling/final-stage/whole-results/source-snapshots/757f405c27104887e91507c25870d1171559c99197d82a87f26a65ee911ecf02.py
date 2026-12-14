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
