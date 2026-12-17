"""Placement through real connector products, replay and archive inputs."""

from copy import deepcopy

import pytest

from MakroLyzer.builder_modules import globalHelpers
from MakroLyzer.builder_modules.lignin.builder import LigninBuilder
from MakroLyzer.builder_modules.lignin.connections import LINKAGE_OPERATIONS
from MakroLyzer.builder_modules.lignin.ensemble import LigninEnsembleResult
from MakroLyzer.builder_modules.lignin.geometry import validate_geometry
from MakroLyzer.builder_modules.lignin.growth import LigninStrand
from MakroLyzer.builder_modules.lignin.placement import SCREEN_ITERATIONS
from MakroLyzer.builder_modules.lignin.plan import matching_atoms
from MakroLyzer.builder_modules.lignin.targets import LigninTargets


EXPENSIVE_LINKERS = tuple(name for name, operation in LINKAGE_OPERATIONS.items()
                          if operation.relaxes_placement)

# Screening trials may reach their short budget and still be ranked for
# refinement. These tests use a separate, longer budget for final UFF.
ignore_screen_iteration_warning = pytest.mark.filterwarnings(
    rf'ignore:^UFF did not converge within {SCREEN_ITERATIONS} iterations; returning latest geometry\.$:RuntimeWarning'
)


def motif_plan(linker):
    """Use actual chemical prerequisites and all incoming units of an operation."""
    strand = LigninStrand('G')
    if linker == 'spirodienone-beta-1':
        strand.add('beta-O-4', 'S')
    strand.add(linker, ('G',) * len(LINKAGE_OPERATIONS[linker].incoming_roles))
    return strand


def request(placement='staged', relaxation='global'):
    """A minimal real automatic resinol request exercises internal UFF trials."""
    return {'mode': 'lignin-automatic', 'schema_version': 1,
            'request': LigninTargets(2, 1, allowed_monomers=['G'],
                                    allowed_motifs=['resinol-beta-beta']).to_dict(),
            'search': {'candidate_limit': 1, 'keep': 1, 'proposal_limit': 30},
            'geometry': {'placement': placement, 'relaxation': relaxation,
                         'attempts_per_strand': 1, 'max_candidates': 1}}


@pytest.mark.parametrize('relaxation', ['global', 'local'])
@pytest.mark.parametrize('linker', EXPENSIVE_LINKERS)
@ignore_screen_iteration_warning
def test_staged_products_preserve_chemistry_and_final_acceptance(linker, relaxation):
    strand = motif_plan(linker)
    with globalHelpers.optimization_trace() as trace:
        graph = LigninBuilder(strand.to_dict(), placement='staged', relaxation=relaxation).run()
    assert matching_atoms(strand.graph, graph)
    assert validate_geometry(graph)['valid']
    screens = [c for c in trace['calls'] if c.get('phase') == 'screen']
    assert screens and all(c['max_iterations'] <= SCREEN_ITERATIONS for c in screens)
    assert any(c.get('phase') == 'refine' for c in trace['calls'])
    assert all(c['stage'] == 'placement' for c in trace['calls'] if 'phase' in c)
    assert trace['calls'][-1]['stage'] == 'final'
    assert 'phase' not in trace['calls'][-1]
    assert graph.graph['uff_optimization'].get('scope', 'global') == 'global'


@ignore_screen_iteration_warning
def test_staging_reduces_full_budget_resinol_trials():
    strand = motif_plan('resinol-beta-beta')
    with globalHelpers.optimization_trace() as full:
        LigninBuilder(strand.to_dict()).run()
    with globalHelpers.optimization_trace() as staged:
        graph = LigninBuilder(strand.to_dict(), placement='staged').run()
    old = [c for c in full['calls'] if c['stage'] == 'placement']
    expensive = [c for c in staged['calls'] if c.get('phase') in ('refine', 'retry')]
    assert len(expensive) < len(old)
    assert validate_geometry(graph)['valid']


def test_guarded_full_reuses_checked_placement_after_growth_solver_failure(monkeypatch):
    """Keep the relaxed dibenzodioxocin when the separate growth solve fails."""
    from MakroLyzer.builder_modules.lignin import guarded

    original = guarded._trial

    def fail_growth(graph, positions, moving, budget, prepare):
        context = globalHelpers._OPTIMIZATION_CONTEXT.get()
        if context['stage'] == 'relaxation':
            raise RuntimeError('Injected solver failure after successful placement.')
        return original(graph, positions, moving, budget, prepare)

    monkeypatch.setattr(guarded, '_trial', fail_growth)
    strand = motif_plan('dibenzodioxocin-5-5/4-O-beta')
    with globalHelpers.optimization_trace(optimizer='guarded') as trace:
        graph = LigninBuilder(strand.to_dict(), placement='full').run()

    placements = [call for call in trace['calls'] if call['stage'] == 'placement']
    winner = min(placements, key=lambda call: call['final_energy'])
    growth = next(call for call in trace['calls'] if call['stage'] == 'relaxation')
    assert growth['guarded_placement_validation']['valid']
    assert not growth.get('guarded_fallback')
    assert growth['final_energy'] == winner['final_energy']
    assert trace['calls'][-1]['stage'] == 'final'
    assert matching_atoms(strand.graph, graph)
    assert validate_geometry(graph)['valid']


@ignore_screen_iteration_warning
def test_failed_shortlist_expands_to_other_real_products(monkeypatch):
    original = globalHelpers._optimize_structure
    failed_refinements = []
    def fail_first_two(graph, max_iterations=1500, **kwargs):
        context = globalHelpers._OPTIMIZATION_CONTEXT.get()
        if context.get('phase') == 'refine' and len(failed_refinements) < 2:
            failed_refinements.append(context['step'])
            raise RuntimeError('Injected UFF failure for a complete placement trial.')
        return original(graph, max_iterations, **kwargs)
    monkeypatch.setattr(globalHelpers, '_optimize_structure', fail_first_two)
    with globalHelpers.optimization_trace() as trace:
        graph = LigninBuilder(motif_plan('resinol-beta-beta').to_dict(), placement='staged').run()
    assert len(failed_refinements) == 2
    assert sum(c.get('phase') == 'refine' for c in trace['calls']) >= 3
    assert validate_geometry(graph)['valid']
    assert 'phase' not in trace


def test_staged_archive_replay_is_deterministic(tmp_path):
    source = LigninBuilder(request(relaxation='local'), output_dir=tmp_path/'run').run()
    assert source.status == 'complete'
    saved = source.data
    assert saved['geometry']['settings']['placement_policy_version'] == 1
    assert LigninEnsembleResult.from_dict(saved).data == saved
    replay = LigninBuilder(tmp_path/'run'/'construction-histories'/'ensemble.json').run()
    assert replay.status == 'complete'
    assert replay.data['coordinates'] == saved['coordinates']
    corrupt = deepcopy(saved)
    corrupt['geometry']['settings']['placement'] = 'full'
    corrupt['geometry']['settings']['placement_policy_version'] = None
    with pytest.raises(ValueError, match='phase'):
        LigninEnsembleResult.from_dict(corrupt)


@pytest.mark.parametrize('value', [None, False, [], 'invalid'])
def test_invalid_placement_rejected_before_search(value, monkeypatch):
    def forbidden(*args, **kwargs):
        pytest.fail('Invalid placement reached search.')
    monkeypatch.setattr('MakroLyzer.builder_modules.lignin.ensemble.search_ensembles', forbidden)
    with pytest.raises(ValueError, match='placement'):
        LigninBuilder(request(value)).run()


def test_old_archives_and_explicit_full_remain_equivalent():
    explicit = request('full')
    omitted = deepcopy(explicit)
    omitted['geometry'].pop('placement')
    assert LigninBuilder(explicit).run().data == LigninBuilder(omitted).run().data
    saved = LigninBuilder(omitted).run().data
    saved['geometry']['settings'].pop('placement')
    saved['geometry']['settings'].pop('placement_policy_version')
    assert LigninEnsembleResult.from_dict(saved).data == saved
    assert LigninBuilder(saved).run().status == 'complete'


def test_staged_trial_failures_are_reported_without_failed_xyz(monkeypatch, tmp_path):
    original = globalHelpers._optimize_structure
    def fail_placement(graph, max_iterations=1500, **kwargs):
        if globalHelpers._OPTIMIZATION_CONTEXT.get().get('phase') is not None:
            raise RuntimeError('Injected UFF failure for valid trial chemistry.')
        return original(graph, max_iterations, **kwargs)
    monkeypatch.setattr(globalHelpers, '_optimize_structure', fail_placement)
    result = LigninBuilder(request(), output_dir=tmp_path/'failed').run()
    assert result.status == 'geometry_failed'
    assert not list((tmp_path/'failed').rglob('*.xyz'))
    assert LigninEnsembleResult.from_dict(result.data).data == result.data


@pytest.mark.parametrize('version', [True, 0, 2, '1'])
def test_invalid_staged_version_fails_before_work(version):
    data = request()
    data['geometry']['placement_policy_version'] = version
    with pytest.raises(ValueError, match='placement policy version'):
        LigninBuilder(data).run()


def test_staged_topology_only_never_optimizes(monkeypatch):
    def forbidden(*args, **kwargs):
        pytest.fail('Staged topology-only input reached UFF.')
    monkeypatch.setattr(globalHelpers, 'optimize_structure', forbidden)
    result = LigninBuilder(request(), topology_only=True).run()
    assert result.status == 'topology_only'
    assert result.data['geometry']['attempts'] == []
