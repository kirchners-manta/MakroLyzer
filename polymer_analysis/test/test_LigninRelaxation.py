"""Local growth through actual recipes, UFF calls and ensemble archive replay."""

from copy import deepcopy

import numpy as np
import pytest

from MakroLyzer.builder_modules import globalHelpers
from MakroLyzer.builder_modules.lignin.builder import LigninBuilder
from MakroLyzer.builder_modules.lignin.connections import LINKAGE_OPERATIONS
from MakroLyzer.builder_modules.lignin.ensemble import LigninEnsembleResult
from MakroLyzer.builder_modules.lignin.geometry import validate_geometry
from MakroLyzer.builder_modules.lignin.growth import LigninStrand
from MakroLyzer.builder_modules.lignin.plan import matching_atoms
from MakroLyzer.builder_modules.lignin.targets import LigninTargets


ETHER = 'beta-O-4'


def linear_plan(units):
    """Create a real theoretical G strand without running placement or UFF."""
    strand = LigninStrand('G', monomer_id=10)
    for _ in range(units - 1):
        strand.add(ETHER, 'G')
    return strand


def positions(graph, nodes):
    """Read Cartesian coordinates in Angstrom in the supplied node order."""
    return np.array([[graph.nodes[n][key] for key in ('x', 'y', 'z')] for n in nodes])


def observe_fixed_atoms(monkeypatch):
    """Check every real constrained minimization, including connector trials."""
    original = globalHelpers._optimize_structure
    observed = []

    def optimize(graph, max_iterations=1500, **kwargs):
        moving = kwargs.get('movable_nodes')
        fixed = [node for node in graph if moving is not None and node not in moving]
        before = positions(graph, fixed)
        result = original(graph, max_iterations, **kwargs)
        if moving is not None:
            assert np.array_equal(before, positions(result, fixed))
            assert np.array_equal(before, positions(graph, fixed))
            assert result.graph['uff_optimization']['scope'] == 'local'
        observed.append((moving, len(fixed), result.graph['uff_optimization']))
        return result

    monkeypatch.setattr(globalHelpers, '_optimize_structure', optimize)
    return observed


def test_local_growth_keeps_remote_atoms_fixed_and_final_pass_free(monkeypatch):
    observed = observe_fixed_atoms(monkeypatch)
    strand = linear_plan(10)
    before = strand.to_dict()
    with globalHelpers.optimization_trace() as trace:
        graph = LigninBuilder(before, relaxation='local').run()
    assert strand.to_dict() == before
    assert matching_atoms(strand.graph, graph)
    assert validate_geometry(graph)['valid']
    assert any(fixed > 0 for _, fixed, _ in observed)
    assert observed[-1][0] is None
    assert 'scope' not in graph.graph['uff_optimization']
    assert all(call['scope'] == 'local' for call in trace['calls'][:-1])
    assert globalHelpers._OPTIMIZATION_REGION.get() is None


@pytest.mark.parametrize('linker', tuple(LINKAGE_OPERATIONS))
def test_local_replay_covers_all_directional_operations(linker, monkeypatch):
    """Composite/precursor trial products must include all incoming/provider atoms."""
    observed = observe_fixed_atoms(monkeypatch)
    strand = LigninStrand('G', monomer_id=30)
    if linker == 'spirodienone-beta-1':
        strand.add(ETHER, 'S')
    count = len(LINKAGE_OPERATIONS[linker].incoming_roles)
    strand.add(linker, ('G',) * count)
    with globalHelpers.optimization_trace() as trace:
        graph = LigninBuilder(strand.to_dict(), relaxation='local').run()
    assert matching_atoms(strand.graph, graph)
    assert validate_geometry(graph)['valid']
    local = [call for call in trace['calls'] if call.get('scope') == 'local']
    assert local
    if LINKAGE_OPERATIONS[linker].relaxes_placement:
        assert any(call['stage'] == 'placement' for call in local)
    assert observed[-1][0] is None


def test_branch_to_older_unit_uses_explicit_participants(monkeypatch):
    """The active attachment is not necessarily the latest/highest monomer ID."""
    observed = observe_fixed_atoms(monkeypatch)
    strand = linear_plan(4)
    strand.add('biphenyl-ether-4-O-5', 'G', target_id=11, start_branch=True)
    strand.add('4-O-beta', 'H', target_id=14)
    graph = LigninBuilder(strand.to_dict(), relaxation='local').run()
    assert matching_atoms(strand.graph, graph)
    assert validate_geometry(graph)['valid']
    assert observed[-1][0] is None


def automatic(mode='local'):
    """Small automatic request suitable for complete save/replay workflows."""
    return {'mode': 'lignin-automatic', 'schema_version': 1,
            'request': LigninTargets(3, 1, allowed_monomers=['G'], allowed_motifs=[ETHER]).to_dict(),
            'search': {'candidate_limit': 1, 'keep': 1, 'proposal_limit': 50},
            'geometry': {'relaxation': mode, 'attempts_per_strand': 1, 'max_candidates': 1}}


def test_local_mode_round_trips_and_replays_without_search(tmp_path, monkeypatch):
    result = LigninBuilder(automatic(), output_dir=tmp_path/'first').run()
    assert result.status == 'complete'
    data = result.data
    assert data['geometry']['settings']['local_policy_version'] == 1
    assert LigninEnsembleResult.from_dict(data).data == data

    def forbid_search(*args, **kwargs):
        pytest.fail('A saved local ensemble started topology search.')

    monkeypatch.setattr('MakroLyzer.builder_modules.lignin.ensemble.search_ensembles', forbid_search)
    replay = LigninBuilder(tmp_path/'first'/'construction-histories'/'ensemble.json').run()
    assert replay.status == 'complete'
    assert replay.data['coordinates'] == data['coordinates']
    assert replay.data['geometry']['settings']['relaxation'] == 'local'
    assert any(call.get('scope') == 'local'
               for attempt in replay.data['geometry']['attempts'] for call in attempt['optimizations'])
    assert all(graph.graph['uff_optimization'].get('scope', 'global') == 'global'
               for graph in replay.graphs.values())


@pytest.mark.parametrize('mode', ['unknown', None, False, [], {}])
def test_invalid_mode_fails_before_search(mode, monkeypatch):
    def forbid_search(*args, **kwargs):
        pytest.fail('Invalid local settings reached search.')
    monkeypatch.setattr('MakroLyzer.builder_modules.lignin.ensemble.search_ensembles', forbid_search)
    with pytest.raises(ValueError, match='relaxation'):
        LigninBuilder(automatic(mode)).run()


def test_old_archive_defaults_to_global():
    data = LigninBuilder(automatic('global'), topology_only=True).run().data
    data['geometry']['settings'].pop('relaxation')
    data['geometry']['settings'].pop('local_policy_version')
    assert LigninEnsembleResult.from_dict(data).data == data
    result = LigninBuilder(data).run()
    assert result.status == 'complete'
    assert all('scope' not in call for attempt in result.data['geometry']['attempts']
               for call in attempt['optimizations'])


def test_final_nonconvergence_cannot_reuse_local_minimum(monkeypatch, tmp_path):
    """Inject real optimizer nonconvergence only on the final unrestricted pass."""
    original = globalHelpers._optimize_structure
    def optimize(graph, max_iterations=1500, **kwargs):
        result = original(graph, max_iterations, **kwargs)
        trace = globalHelpers._OPTIMIZATION_CONTEXT.get()
        if trace['stage'] == 'final':
            result.graph['uff_optimization'].update(status=1, converged=False)
        return result
    monkeypatch.setattr(globalHelpers, '_optimize_structure', optimize)
    result = LigninBuilder(automatic(), output_dir=tmp_path/'failed').run()
    assert result.status == 'geometry_failed'
    assert not list((tmp_path/'failed').rglob('*.xyz'))
    assert globalHelpers._OPTIMIZATION_REGION.get() is None
    assert LigninEnsembleResult.from_dict(result.data).data == result.data


def test_local_convergence_is_insufficient_for_final_acceptance():
    graph = LigninBuilder(linear_plan(2).to_dict()).run()
    # This represents the real intermediate result contract, not final success.
    with globalHelpers.optimization_region(lambda product: set(product)):
        local = globalHelpers.optimize_structure(graph)
    assert local.graph['uff_optimization']['converged']
    assert 'unrestricted' in ' '.join(validate_geometry(local)['reasons'])


def test_frozen_coordinates_survive_real_strained_bond_retry(monkeypatch):
    """A reachable one-iteration growth run exercises the larger-noise retry."""
    observed = observe_fixed_atoms(monkeypatch)
    with pytest.warns(RuntimeWarning), globalHelpers.optimization_trace():
        with pytest.raises(RuntimeError, match='converge'):
            LigninBuilder(linear_plan(8).to_dict(), max_iterations=1, relaxation='local').run()
    assert any(fixed > 0 and len(record['minimizations']) == 2
               for _, fixed, record in observed)
    assert globalHelpers._OPTIMIZATION_REGION.get() is None


@pytest.mark.parametrize('version', [True, 0, 2, '1'])
def test_invalid_policy_version_fails_before_work(version):
    request = automatic()
    request['geometry']['local_policy_version'] = version
    with pytest.raises(ValueError, match='policy version'):
        LigninBuilder(request).run()


def test_local_archive_rejects_inconsistent_scope_counts():
    data = LigninBuilder(automatic()).run().data
    altered = deepcopy(data)
    local = next(call for attempt in altered['geometry']['attempts']
                 for call in attempt['optimizations'] if call.get('scope') == 'local')
    local['fixed_atoms'] += 1
    with pytest.raises(ValueError, match='atom counts'):
        LigninEnsembleResult.from_dict(altered)
    altered = deepcopy(data)
    altered['geometry']['settings']['relaxation'] = 'global'
    altered['geometry']['settings']['local_policy_version'] = None
    with pytest.raises(ValueError, match='scope'):
        LigninEnsembleResult.from_dict(altered)


def test_local_topology_only_never_calls_uff(monkeypatch):
    def forbidden(*args, **kwargs):
        pytest.fail('A local topology-only request entered UFF.')
    monkeypatch.setattr(globalHelpers, 'optimize_structure', forbidden)
    result = LigninBuilder(automatic(), topology_only=True).run()
    assert result.status == 'topology_only'
    assert result.data['geometry']['attempts'] == []


def test_omitted_and_explicit_global_mode_are_identical():
    explicit = automatic('global')
    omitted = deepcopy(explicit)
    omitted['geometry'].pop('relaxation')
    assert LigninBuilder(explicit).run().data == LigninBuilder(omitted).run().data


def test_local_optimizer_error_cleans_scope_before_next_run(monkeypatch):
    original = globalHelpers._optimize_structure
    def fail_local(graph, max_iterations=1500, **kwargs):
        if kwargs.get('movable_nodes') is not None:
            raise RuntimeError('Injected optimizer failure on a valid local product.')
        return original(graph, max_iterations, **kwargs)
    monkeypatch.setattr(globalHelpers, '_optimize_structure', fail_local)
    result = LigninBuilder(automatic()).run()
    assert result.status == 'geometry_failed'
    assert globalHelpers._OPTIMIZATION_REGION.get() is None
    assert LigninBuilder(automatic('global')).run().status == 'complete'


def test_local_mode_respects_intermediate_cap_and_full_final_budget():
    request = automatic()
    request['geometry']['intermediate_iterations'] = 100
    result = LigninBuilder(request).run()
    assert result.status == 'complete'
    calls = result.data['geometry']['attempts'][0]['optimizations']
    assert all(call['max_iterations'] == 100 for call in calls if call.get('scope') == 'local')
    assert calls[-1]['stage'] == 'final'
    assert calls[-1]['max_iterations'] == 1500


def test_profiling_timings_do_not_change_optimizer_results():
    graph = LigninBuilder(linear_plan(2).to_dict()).run()
    with globalHelpers.optimization_trace() as ordinary:
        first = globalHelpers.optimize_structure(graph)
    with globalHelpers.optimization_trace(timings=True) as measured:
        second = globalHelpers.optimize_structure(graph)
    assert np.array_equal(positions(first, list(first)), positions(second, list(second)))
    diagnostics = deepcopy(second.graph['uff_optimization'])
    timings = diagnostics.pop('timings')
    assert all(value >= 0 for value in timings.values())
    assert diagnostics == first.graph['uff_optimization']
    assert 'elapsed_seconds' not in ordinary['calls'][0]
    assert measured['calls'][0]['elapsed_seconds'] >= sum(timings.values())
