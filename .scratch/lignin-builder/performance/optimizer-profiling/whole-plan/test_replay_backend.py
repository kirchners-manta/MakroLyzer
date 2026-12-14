"""Exercise the experimental seam through real native-plan builder entry points."""

from copy import deepcopy
import json
from pathlib import Path

import pytest

from backend import diagnostic_backend
from MakroLyzer.builder_modules import globalHelpers as helpers
from MakroLyzer.builder_modules.lignin.builder import LigninBuilder
from MakroLyzer.builder_modules.lignin.geometry import validate_geometry
from MakroLyzer.builder_modules.lignin.growth import LigninStrand
from MakroLyzer.builder_modules.lignin.plan import matching_atoms

ROOT = Path(__file__).resolve().parents[2]


@pytest.mark.parametrize('mode', ['global', 'local'])
def test_real_staged_placement_growth_and_native_final(mode):
    """All internal trial products use the hook; final native acceptance stays required."""
    raw = json.loads((ROOT / 'scaling-staged/plan-4.json').read_text())
    before = deepcopy(raw)
    original = helpers._optimize_structure
    with helpers.optimization_trace(0, intermediate_iterations=500):
        with diagnostic_backend('guarded') as backend:
            graph = LigninBuilder(raw, relaxation=mode, placement='staged').run()
    assert helpers._optimize_structure is original
    assert raw == before
    assert validate_geometry(graph)['valid']
    matching_atoms(LigninStrand.from_dict(raw).graph, graph)
    assert any(c['stage'] == 'placement' and c['trials'] for c in backend.calls)
    assert any(c['stage'] == 'relaxation' and c['trials'] for c in backend.calls)
    assert all(not c['trials'] for c in backend.calls if c['stage'] in ('seed', 'final'))
    assert graph.graph['uff_optimization']['converged'] is True
    assert graph.graph['uff_optimization'].get('scope', 'global') == 'global'


def test_failed_native_final_gets_one_original_growth_fallback(monkeypatch):
    """Inject nonconvergence at the real native optimizer boundary on valid chemistry.

    Geometry/energies are produced by actual UFF. Only the first final status is
    made nonconvergent to exercise bounded recovery without invented graph states.
    """
    native = helpers._optimize_structure
    final_calls = []

    def fail_first_final(graph, max_iterations=1500, **kwargs):
        result = native(graph, max_iterations, **kwargs)
        trace = helpers._OPTIMIZATION_CONTEXT.get()
        if trace['stage'] == 'final' and max_iterations == 1500:
            final_calls.append(graph)
            if len(final_calls) == 1:
                result.graph['uff_optimization'].update(converged=False, status=1)
        return result

    monkeypatch.setattr(helpers, '_optimize_structure', fail_first_final)
    raw = json.loads((ROOT / 'scaling-staged/plan-4.json').read_text())
    with helpers.optimization_trace(0, intermediate_iterations=500):
        with diagnostic_backend('guarded') as backend:
            graph = LigninBuilder(raw, relaxation='local', placement='staged').run()
    assert helpers._optimize_structure is fail_first_final
    assert len(final_calls) == 2
    final_record = next(c for c in backend.calls if c['stage'] == 'final')
    assert final_record['final_recovery']
    assert not final_record['failed_final_validation']['valid']
    assert final_record['recovered_final_validation']['valid']
    assert validate_geometry(graph)['valid']


def test_malformed_native_plan_fails_before_optimization():
    """Invalid user target IDs remain rejected at the normal plan boundary."""
    raw = json.loads((ROOT / 'scaling-staged/plan-4.json').read_text())
    raw['steps'][0]['target_id'] = 9999
    with diagnostic_backend('guarded') as backend:
        with pytest.raises(ValueError):
            LigninBuilder(raw).run()
    assert backend.calls == []


def test_exception_restores_the_original_optimizer():
    """Diagnostic failure cannot leave a patched backend in the shared process."""
    original = helpers._optimize_structure
    with pytest.raises(RuntimeError, match='scope failure'):
        with diagnostic_backend('guarded'):
            raise RuntimeError('scope failure')
    assert helpers._optimize_structure is original
