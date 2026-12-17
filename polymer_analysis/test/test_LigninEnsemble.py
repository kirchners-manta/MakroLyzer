"""Automatic CLI/Python workflows, real UFF replay and persisted-result boundaries."""

from copy import deepcopy
import json
from pathlib import Path

import numpy as np
import pytest

from MakroLyzer.builder_modules import globalHelpers
from MakroLyzer.builder_modules.BuilderBase import BuilderOutputHandler
from MakroLyzer.builder_modules.lignin.builder import LigninBuilder
from MakroLyzer.builder_modules.lignin.ensemble import LigninEnsembleResult
from MakroLyzer.builder_modules.lignin.geometry import validate_geometry
from MakroLyzer.builder_modules.lignin.growth import LigninStrand
from MakroLyzer.builder_modules.lignin.plan import matching_atoms
from MakroLyzer.builder_modules.lignin.targets import LigninTargets
from MakroLyzer.MakroLyzer import main


ETHER = 'beta-O-4'


def automatic(units=3, strands=1, *, enabled=True, motifs=(ETHER,), kinds=('G',), targets=None):
    """Small real automatic input with bounded search/replay work."""
    return {'mode': 'lignin-automatic', 'schema_version': 1,
            'request': LigninTargets(units, strands, allowed_monomers=list(kinds),
                                    allowed_motifs=list(motifs), targets=targets).to_dict(),
            'search': {'seed': 7, 'candidate_limit': 4, 'keep': 4, 'proposal_limit': 200},
            'geometry': {'enabled': enabled, 'attempts_per_strand': 2, 'max_candidates': 4}}


def forbid_uff(*args, **kwargs):
    pytest.fail('A topology-only/save/load/validation workflow entered UFF.')


def force_nonconvergence(monkeypatch, predicate):
    """Inject documented optimizer nonconvergence while retaining real chemistry.

    This is the actual UFF boundary; every trial still relaxes a valid product.
    Only convergence metadata is altered, matching iteration-limit behavior.
    """
    original = globalHelpers._optimize_structure
    def optimize(graph, max_iterations=1500, **kwargs):
        result = original(graph, max_iterations, **kwargs)
        context = globalHelpers._OPTIMIZATION_CONTEXT.get()
        if predicate(context, graph):
            result.graph['uff_optimization'].update(converged=False, status=1)
        return result
    monkeypatch.setattr(globalHelpers, '_optimize_structure', optimize)


def assert_result(result):
    """Round-trip output through strict validation, without invoking geometry."""
    data = result.to_dict()
    json.dumps(data, allow_nan=False)
    restored = LigninEnsembleResult.from_dict(data)
    assert restored.to_dict() == data
    assert restored.status == result.status
    if result.status == 'complete':
        selected = next(c for c in data['candidates'] if c['id'] == data['selected_candidate_id'])
        for plan in selected['plans']:
            strand = LigninStrand.from_dict(plan)
            graph = restored.graphs[strand.strand_id]
            assert matching_atoms(strand.graph, graph) == {node: node for node in graph}
            assert validate_geometry(graph)['valid']
    return data


def test_topology_only_never_optimizes_and_persists_all_ranked_plans(tmp_path, monkeypatch):
    monkeypatch.setattr(globalHelpers, 'optimize_structure', forbid_uff)
    request = automatic(6, 2, enabled=False, kinds=('G', 'S'))
    before = deepcopy(request)
    result = LigninBuilder(request, BuilderOutputHandler(tmp_path/'sample.xyz')).run()
    assert request == before
    assert result.status == 'topology_only'
    assert result.graphs == {}
    assert not list(tmp_path.glob('*.xyz'))
    data = assert_result(result)
    assert len(data['candidates']) > 1
    assert data['geometry']['attempts'] == []
    assert data['geometry']['status'] == 'skipped'
    assert data['report']['hard_constraints_met']
    assert LigninEnsembleResult.load(tmp_path/'sample.json').to_dict() == data
    with pytest.raises(FileExistsError):
        result.save(tmp_path/'sample.json')


@pytest.mark.parametrize('units,strands', [(1, 1), (3, 1), (4, 2)])
def test_real_automatic_replay_with_verified_product_geometry(units, strands, tmp_path):
    result = LigninBuilder(automatic(units, strands),
                           BuilderOutputHandler(tmp_path/'sample.xyz')).run()
    assert result.status == 'complete'
    assert len(result.graphs) == strands
    data = assert_result(result)
    assert data['target_status'] == 'targets_met'
    assert len(data['outputs']['xyz']) == strands
    assert len(list(tmp_path.glob('*.xyz'))) == strands
    assert all(record['optimizations'] for record in data['geometry']['attempts']
               if record['status'] != 'cached')
    assert all('minimizations' in call for record in data['geometry']['attempts']
               for call in record.get('optimizations', []))
    assert LigninEnsembleResult.load(tmp_path/'sample.json').status == 'complete'


def test_real_composite_replay_records_internal_placement_optimizations():
    request = automatic(3, 1, motifs=('spirodienone-beta-1',))
    request['search'].update(candidate_limit=1, keep=1)
    result = LigninBuilder(request).run()
    assert result.status == 'complete'
    calls = result.data['geometry']['attempts'][0]['optimizations']
    assert any(call['stage'] == 'placement' for call in calls)
    assert any(call['stage'] == 'relaxation' for call in calls)
    assert any(call['stage'] == 'final' for call in calls)
    assert_result(result)


def test_intermediate_iterations_keep_full_final_optimization_and_archive_replay(tmp_path):
    """Cap real composite trials while preserving final UFF and saved settings."""
    request = automatic(3, 1, motifs=('spirodienone-beta-1',))
    request['search'].update(candidate_limit=1, keep=1)
    request['geometry']['intermediate_iterations'] = 100
    result = LigninBuilder(request).run()
    assert result.status == 'complete'
    data = assert_result(result)
    calls = data['geometry']['attempts'][0]['optimizations']
    for stage in ('placement', 'relaxation', 'final'):
        stage_calls = [call for call in calls if call['stage'] == stage]
        assert stage_calls
        assert all(call['max_iterations'] == (1500 if stage == 'final' else 100)
                   for call in stage_calls)
    archive = result.save(tmp_path/'staged.json')
    replayed = LigninBuilder(archive).run()
    assert replayed.status == 'complete'
    assert replayed.data['geometry']['settings']['intermediate_iterations'] == 100
    assert replayed.data['report'] == data['report']
    assert_result(replayed)


def test_guarded_real_replay_and_archive_round_trip(tmp_path):
    """Guarded proposals still require the native final and survive archive replay."""
    request = automatic(3, 1, motifs=('spirodienone-beta-1',))
    request['search'].update(candidate_limit=1, keep=1)
    request['geometry'].update(optimizer='guarded', intermediate_iterations=100)
    result = LigninBuilder(request).run()
    assert result.status == 'complete'
    data = assert_result(result)
    calls = data['geometry']['attempts'][0]['optimizations']
    assert any(call.get('guarded_trials') for call in calls)
    final = next(call for call in calls if call['stage'] == 'final')
    assert final['guarded_native_budgets'][0] == 1500
    assert final['converged'] is True
    archive = result.save(tmp_path/'guarded.json')
    replayed = LigninBuilder(archive).run()
    assert replayed.status == 'complete'
    assert replayed.data['geometry']['settings']['optimizer'] == 'guarded'
    assert_result(replayed)


@pytest.mark.parametrize('relaxation,placement', [('local', 'full'), ('global', 'staged')])
def test_guarded_composes_with_existing_geometry_modes(relaxation, placement):
    """Existing local regions and staged placement remain usable with guarded UFF."""
    request = automatic(3, 1, motifs=('spirodienone-beta-1',))
    request['search'].update(candidate_limit=1, keep=1)
    request['geometry'].update(optimizer='guarded', relaxation=relaxation,
                               placement=placement, intermediate_iterations=100)
    result = LigninBuilder(request).run()
    assert result.status == 'complete'
    calls = result.data['geometry']['attempts'][0]['optimizations']
    assert any(call.get('guarded_trials') for call in calls)
    assert any(call['stage'] == 'final' and call['converged'] for call in calls)
    assert_result(result)


def test_guarded_rejected_trials_fall_back_to_native(monkeypatch):
    """Failed speculative proposals use native UFF and retain final certification."""
    from MakroLyzer.builder_modules.lignin import guarded
    def reject(*args, **kwargs):
        raise ValueError('Injected guarded solver failure')
    monkeypatch.setattr(guarded, '_trial', reject)
    request = automatic(2, 1)
    request['search'].update(candidate_limit=1, keep=1)
    request['geometry'].update(optimizer='guarded', intermediate_iterations=100)
    result = LigninBuilder(request).run()
    assert result.status == 'complete'
    calls = result.data['geometry']['attempts'][0]['optimizations']
    assert any(call.get('guarded_fallback') for call in calls)
    assert any(call['stage'] == 'final' and call['converged'] for call in calls)
    assert_result(result)


@pytest.mark.parametrize('persistent', [False, True])
def test_invalid_growth_retries_from_last_checked_prefix(monkeypatch, persistent):
    """A stretched bond at the UFF boundary must never reach the next addition."""
    native = globalHelpers._optimize_structure
    connect = LigninBuilder._connect_monomers
    prefixes = []
    growth_steps = []

    def observe_prefix(self, chain, *args, **kwargs):
        prefixes.append(tuple((node, attrs['x'], attrs['y'], attrs['z'])
                              for node, attrs in chain.nodes(data=True)))
        return connect(self, chain, *args, **kwargs)

    def stretch_bond(graph, max_iterations=1500, **kwargs):
        result = native(graph, max_iterations, **kwargs)
        context = globalHelpers._OPTIMIZATION_CONTEXT.get()
        if context['stage'] == 'relaxation':
            step = context['step']
            growth_steps.append(step)
            if step == 1 and (persistent or growth_steps.count(step) == 1):
                # Model a finite UFF output with a stretched C–H bond, as
                # observed in the rejected softwood conformer.
                for node, attrs in result.nodes(data=True):
                    if attrs['element'] == 'H' and result.nodes[next(iter(result[node]))]['element'] == 'C':
                        attrs['x'] += 3.0
                        break
        return result

    monkeypatch.setattr(LigninBuilder, '_connect_monomers', observe_prefix)
    monkeypatch.setattr(globalHelpers, '_optimize_structure', stretch_bond)
    request = automatic(4, 1)
    request['geometry'].update(attempts_per_strand=1, max_candidates=1)
    result = LigninBuilder(request).run()
    assert growth_steps == ([0, 1, 1] if persistent else [0, 1, 1, 2])
    assert prefixes[1] == prefixes[2]
    attempt = result.data['geometry']['attempts'][0]
    if persistent:
        assert result.status == 'geometry_failed'
        assert 'Growth step 2' in attempt['error']
        assert 'bond length' in attempt['error']
        assert all(call['stage'] != 'final' for call in attempt['optimizations'])
    else:
        assert result.status == 'complete'
    assert_result(result)


def test_invalid_final_retries_from_checked_full_strand(monkeypatch, tmp_path):
    """A bad final geometry may be retried without rebuilding the strand."""
    native = globalHelpers._optimize_structure
    final_inputs = []
    growth_steps = []

    def damage_first_final(graph, max_iterations=1500, **kwargs):
        result = native(graph, max_iterations, **kwargs)
        context = globalHelpers._OPTIMIZATION_CONTEXT.get()
        if context['stage'] == 'relaxation':
            growth_steps.append(context['step'])
        if context['stage'] == 'final':
            final_inputs.append(tuple((node, attrs['x'], attrs['y'], attrs['z'])
                                      for node, attrs in graph.nodes(data=True)))
            if len(final_inputs) == 1:
                # Leave the topology and optimizer status intact when
                # simulating a distorted final geometry.
                hydrogen = next(node for node, attrs in result.nodes(data=True) if attrs['element'] == 'H')
                result.nodes[hydrogen]['x'] += 3.0
        return result

    monkeypatch.setattr(globalHelpers, '_optimize_structure', damage_first_final)
    request = automatic(3, 1)
    request['geometry'].update(attempts_per_strand=1, max_candidates=1)
    result = LigninBuilder(request, output_dir=tmp_path / 'retry').run()
    assert growth_steps == [0, 1]
    assert len(final_inputs) == 2 and final_inputs[0] == final_inputs[1]
    assert result.status == 'complete'
    diagnostics = tmp_path / 'retry-diagnostics'
    rejected = json.loads((diagnostics / 'attempt-0-final.json').read_text())
    recovered = json.loads((diagnostics / 'attempt-0-final-retry.json').read_text())
    assert not rejected['validation']['valid']
    assert recovered['validation']['valid']
    assert_result(result)


def test_guarded_failed_finals_record_recovery_without_accepting_geometry(monkeypatch):
    """Both failed native finals and recovery remain visible without an XYZ."""
    force_nonconvergence(monkeypatch, lambda context, graph: context['stage'] in ('relaxation', 'final'))
    request = automatic(2, 1)
    request['search'].update(candidate_limit=1, keep=1)
    request['geometry'].update(optimizer='guarded', intermediate_iterations=100,
                               attempts_per_strand=1, max_candidates=1)
    result = LigninBuilder(request).run()
    assert result.status == 'geometry_failed'
    assert not result.graphs
    calls = result.data['geometry']['attempts'][0]['optimizations']
    final = next(call for call in calls if call['stage'] == 'final')
    assert final['guarded_native_budgets'] == [1500, 100, 1500]
    assert final['guarded_final_recovery']
    assert not final['guarded_first_final_validation']['valid']
    assert not final['guarded_recovery_validation']['valid']
    assert_result(result)


def test_guarded_final_recovery_can_certify_a_real_product(monkeypatch):
    """A failed first final can be rescued by the recorded native recovery."""
    native = globalHelpers._optimize_structure
    final_calls = []

    def fail_first_final(graph, max_iterations=1500, **kwargs):
        result = native(graph, max_iterations, **kwargs)
        context = globalHelpers._OPTIMIZATION_CONTEXT.get()
        if context['stage'] == 'final':
            final_calls.append(max_iterations)
            if len(final_calls) == 1:
                result.graph['uff_optimization'].update(converged=False, status=1)
        return result

    monkeypatch.setattr(globalHelpers, '_optimize_structure', fail_first_final)
    request = automatic(2, 1)
    request['search'].update(candidate_limit=1, keep=1)
    request['geometry'].update(optimizer='guarded', attempts_per_strand=1, max_candidates=1)
    result = LigninBuilder(request).run()
    assert result.status == 'complete'
    calls = result.data['geometry']['attempts'][0]['optimizations']
    final = next(call for call in calls if call['stage'] == 'final')
    assert final_calls == final['guarded_native_budgets'] == [1500, 500, 1500]
    assert not final['guarded_first_final_validation']['valid']
    assert final['guarded_recovery_validation']['valid']
    assert_result(result)


@pytest.mark.parametrize('optimizer', ['unknown', None, 1, []])
def test_invalid_optimizer_fails_at_input_boundary(optimizer, monkeypatch):
    """Reject unknown optimizer choices before starting a search."""
    import MakroLyzer.builder_modules.lignin.ensemble as ensemble
    monkeypatch.setattr(ensemble, 'search_ensembles', forbid_uff)
    request = automatic()
    request['geometry']['optimizer'] = optimizer
    with pytest.raises(ValueError):
        LigninBuilder(request).run()


def test_archives_without_optimizer_remain_loadable(monkeypatch):
    """Archives predating guarded optimization retain the native default."""
    data = LigninBuilder(automatic(enabled=False)).run().to_dict()
    data['geometry']['settings'].pop('optimizer')
    monkeypatch.setattr(globalHelpers, 'optimize_structure', forbid_uff)
    assert LigninEnsembleResult.from_dict(data).to_dict() == data


@pytest.mark.parametrize('budget', [0, -1, True, 1.5, '100'])
def test_invalid_intermediate_iterations_fail_before_search(budget, monkeypatch):
    """Reject invalid iteration caps at the automatic input boundary."""
    import MakroLyzer.builder_modules.lignin.ensemble as ensemble
    monkeypatch.setattr(ensemble, 'search_ensembles', forbid_uff)
    request = automatic()
    request['geometry']['intermediate_iterations'] = budget
    with pytest.raises(ValueError):
        LigninBuilder(request).run()


def test_archives_without_intermediate_iterations_remain_loadable(monkeypatch):
    """Older version-1 geometry settings retain their original full-budget behavior."""
    data = LigninBuilder(automatic(enabled=False)).run().to_dict()
    data['geometry']['settings'].pop('intermediate_iterations', None)
    monkeypatch.setattr(globalHelpers, 'optimize_structure', forbid_uff)
    assert LigninEnsembleResult.from_dict(data).to_dict() == data


def test_intermediate_iterations_do_not_bypass_failed_geometry(tmp_path, monkeypatch):
    """A bounded optimizer failure still produces no accepted coordinates or XYZ."""
    force_nonconvergence(monkeypatch, lambda context, graph: True)
    request = automatic()
    request['geometry']['intermediate_iterations'] = 100
    result = LigninBuilder(request, BuilderOutputHandler(tmp_path/'failed.xyz')).run()
    assert result.status == 'geometry_failed'
    assert not result.graphs
    assert not list(tmp_path.glob('*.xyz'))
    assert_result(result)


def test_retry_from_fresh_templates_succeeds_after_optimizer_failure(monkeypatch):
    force_nonconvergence(monkeypatch, lambda context, graph: context['seed'] == 0)
    request = automatic(2, 1)
    request['search'].update(candidate_limit=1, keep=1)
    result = LigninBuilder(request).run()
    assert result.status == 'complete'
    attempts = result.data['geometry']['attempts']
    assert [record['status'] for record in attempts] == ['failed', 'succeeded']
    assert [record['seed'] for record in attempts] == [0, 1]
    assert attempts[0]['optimizations'] and attempts[1]['optimizations']
    assert not attempts[0]['optimizations'][-1]['converged']
    assert_result(result)


def test_next_candidate_fallback_reports_the_ensemble_actually_realized(monkeypatch):
    force_nonconvergence(monkeypatch, lambda context, graph: context['seed'] == 0)
    request = automatic(1, 1, kinds=('H', 'S'), targets={
        'Mn': {'value': 160, 'tolerance': .1}})
    request['search'].update(candidate_limit=10, keep=3)
    request['geometry']['attempts_per_strand'] = 1
    result = LigninBuilder(request).run()
    data = assert_result(result)
    assert result.status == 'complete'
    assert data['selected_candidate_id'] == data['candidates'][1]['id']
    assert data['report'] == data['candidates'][1]['report']
    assert data['candidates'][0]['report']['targets_met']
    assert data['target_status'] == 'targets_not_met'
    assert data['report']['actual']['composition'] != data['candidates'][0]['report']['actual']['composition']
    assert [record['status'] for record in data['geometry']['attempts']] == ['failed', 'succeeded']


def test_all_candidates_failed_save_diagnostics_and_export_no_xyz(tmp_path, monkeypatch):
    force_nonconvergence(monkeypatch, lambda context, graph: True)
    request = automatic(1, 1, kinds=('H', 'S'))
    request['search'].update(candidate_limit=10, keep=3)
    result = LigninBuilder(request, BuilderOutputHandler(tmp_path/'failed.xyz')).run()
    data = assert_result(result)
    assert result.status == 'geometry_failed'
    assert result.graphs == {}
    assert data['selected_candidate_id'] is None
    assert data['report'] is None
    assert data['target_status'] == 'not_selected'
    assert all(record['status'] == 'failed' for record in data['geometry']['attempts'])
    assert len(data['geometry']['attempts']) == 4  # Two candidates, two retries each.
    assert not list(tmp_path.glob('*.xyz'))
    assert LigninEnsembleResult.load(tmp_path/'failed.json').status == 'geometry_failed'


def test_unmet_targets_can_still_have_successful_geometry():
    request = automatic(2, 1, motifs=(ETHER, 'biphenyl-ether-5-O-4'), targets={
        'motif_ratios': {ETHER: {'value': .8, 'tolerance': .31},
                        'biphenyl-ether-5-O-4': {'value': .8, 'tolerance': .31}}})
    result = LigninBuilder(request).run()
    assert result.status == 'complete'
    assert result.data['geometry']['status'] == 'succeeded'
    assert result.data['target_status'] == 'targets_not_met'
    assert_result(result)


def test_exhausted_search_writes_report_without_entering_geometry(monkeypatch, tmp_path):
    monkeypatch.setattr(globalHelpers, 'optimize_structure', forbid_uff)
    request = automatic(3, 1)
    request['search']['proposal_limit'] = 0
    result = LigninBuilder(request, BuilderOutputHandler(tmp_path/'empty.xyz')).run()
    assert result.status == 'search_exhausted'
    assert not list(tmp_path.glob('*.xyz'))
    assert result.data['geometry']['attempts'] == []
    assert_result(result)


def test_reports_and_xyz_files_do_not_overwrite_prior_outputs(tmp_path):
    request = automatic(1, 1)
    old_xyz = tmp_path/'sample_frag0.xyz'
    old_xyz.write_text('existing coordinates')
    old_json = tmp_path/'sample.json'
    old_json.write_text('existing report')
    result = LigninBuilder(request, BuilderOutputHandler(tmp_path/'sample.xyz')).run()
    assert old_xyz.read_text() == 'existing coordinates'
    assert old_json.read_text() == 'existing report'
    assert Path(result.data['outputs']['report']).name == 'sample_1.json'
    assert Path(result.data['outputs']['xyz'][0]['path']).name == 'sample_frag0_1.xyz'


def test_plain_target_json_and_report_only_python_output(tmp_path):
    request = LigninTargets(1, 1, allowed_monomers=['G']).to_dict()
    result = LigninBuilder(request, report_file=tmp_path/'result.json', topology_only=True).run()
    assert result.status == 'topology_only'
    assert LigninEnsembleResult.load(tmp_path/'result.json').status == 'topology_only'
    assert not list(tmp_path.glob('*.xyz'))


@pytest.mark.parametrize('topology_only', [False, True])
def test_actual_cli_accepts_automatic_requests_and_writes_ensemble_outputs(tmp_path, monkeypatch, topology_only):
    request = tmp_path/'request.json'
    request.write_text(json.dumps(automatic(2, 1)))
    argv = ['MakroLyzer', '-buildLignin', str(request), '--lignin-file', str(tmp_path/'out.xyz'),
            '--lignin-report', str(tmp_path/'report.json')]
    if topology_only:
        argv.append('--lignin-topology-only')
    monkeypatch.setattr('sys.argv', argv)
    main()
    result = LigninEnsembleResult.load(tmp_path/'out'/'construction-histories'/'report.json')
    assert result.status == ('topology_only' if topology_only else 'complete')
    assert len(list((tmp_path/'out'/'structures').glob('*.xyz'))) == (0 if topology_only else 1)
    assert (tmp_path/'out'/'report.md').is_file()
    assert (tmp_path/'out'/'info.txt').is_file()


def test_cli_failure_has_nonzero_exit_after_saving_failure_report(tmp_path, monkeypatch):
    request = automatic(3, 1)
    request['search']['proposal_limit'] = 0
    path = tmp_path/'request.json'
    path.write_text(json.dumps(request))
    monkeypatch.setattr('sys.argv', ['MakroLyzer', '-buildLignin', str(path),
                                    '--lignin-file', str(tmp_path/'out.xyz')])
    with pytest.raises(SystemExit) as exc:
        main()
    assert exc.value.code == 1
    assert LigninEnsembleResult.load(tmp_path/'out'/'construction-histories'/'ensemble.json').status == 'search_exhausted'


@pytest.mark.parametrize('field,value', [
    ('schema_version', True), ('schema_version', 2), ('request', {}), ('search', []),
    ('geometry', []), ('unknown', 1), ('search', {'keep': 0}), ('search', {'unknown': 1}),
    ('geometry', {'enabled': 1}), ('geometry', {'attempts_per_strand': 0}),
    ('geometry', {'max_candidates': False}), ('geometry', {'seed': -1}),
    ('geometry', {'unknown': 1}),
])
def test_automatic_validation_precedes_search_and_geometry(field, value, monkeypatch):
    request = automatic()
    request[field] = value
    monkeypatch.setattr(globalHelpers, 'optimize_structure', forbid_uff)
    with pytest.raises(ValueError):
        LigninBuilder(request).run()


@pytest.mark.parametrize('kwargs', [{'topology_only': True}, {'report_file': 'result.json'}])
def test_automatic_only_options_reject_explicit_recipes(kwargs):
    with pytest.raises(ValueError):
        LigninBuilder({'monomer': ['G'], 'linker': []}, **kwargs).run()


def test_result_views_are_isolated_and_load_runs_no_uff(monkeypatch):
    result = LigninBuilder(automatic(1, 1)).run()
    before = result.to_dict()
    result.graphs[0].nodes[0]['x'] += 100
    result.data['request']['total_units'] = 999
    assert result.to_dict() == before
    monkeypatch.setattr(globalHelpers, 'optimize_structure', forbid_uff)
    assert LigninEnsembleResult.from_dict(before).to_dict() == before


@pytest.mark.parametrize('mutation', [
    lambda d: d.update(schema_version=True),
    lambda d: d.update(selected_candidate_id=999),
    lambda d: d.update(target_status='targets_not_met'),
    lambda d: d['candidates'][0]['report']['actual'].update(Mn=1),
    lambda d: d['candidates'].append(deepcopy(d['candidates'][0])),
    lambda d: d['coordinates'][0]['atoms'].pop(),
    lambda d: d['coordinates'][0]['atoms'][0].update(id=9999),
    lambda d: d['coordinates'][0]['atoms'][0].update(position=[True, 0, 0]),
    lambda d: d['coordinates'][0]['atoms'][0].update(position=[100, 100, 100]),
    lambda d: d['geometry']['attempts'][0].update(candidate_id=9999),
    lambda d: d['geometry']['attempts'][0].update(strand_id=9999),
    lambda d: d.update(status='geometry_failed'),
])
def test_inconsistent_persisted_results_are_rejected(mutation):
    result = LigninBuilder(automatic(1, 1)).run().to_dict()
    mutation(result)
    with pytest.raises(ValueError):
        LigninEnsembleResult.from_dict(result)


def test_duplicate_json_input_fields_are_rejected(tmp_path):
    path = tmp_path/'duplicate.json'
    path.write_text('{"mode":"lignin-targets","mode":"lignin-automatic"}')
    with pytest.raises(ValueError, match='Duplicate JSON'):
        LigninBuilder(path)


@pytest.mark.parametrize('motif,units', [
    ('phenylcoumaran-beta-5', 2), ('resinol-beta-beta', 2),
    ('biphenyl-ether-5-O-4', 2), ('1,2-diarylpropane-1,3-diol-beta-1', 2),
    ('dibenzodioxocin-5-5/4-O-beta', 3),
])
def test_other_real_motif_geometries_pass_automatic_acceptance(motif, units):
    request = automatic(units, 1, motifs=(motif,))
    request['search'].update(candidate_limit=2, keep=2)
    result = LigninBuilder(request).run()
    assert result.status == 'complete'
    assert_result(result)


def test_convergence_flag_alone_does_not_accept_distorted_final_geometry(monkeypatch, tmp_path):
    original = globalHelpers._optimize_structure
    def distorted(graph, max_iterations=1500, **kwargs):
        result = original(graph, max_iterations, **kwargs)
        result.nodes[next(iter(result))]['x'] += 100
        return result
    monkeypatch.setattr(globalHelpers, '_optimize_structure', distorted)
    request = automatic(1, 1)
    request['search'].update(candidate_limit=1, keep=1)
    result = LigninBuilder(request, BuilderOutputHandler(tmp_path/'bad.xyz')).run()
    assert result.status == 'geometry_failed'
    assert not list(tmp_path.glob('*.xyz'))
    assert all(not a['validation']['valid'] for a in result.data['geometry']['attempts'])
    assert any('bond' in reason for a in result.data['geometry']['attempts']
               for reason in a['validation']['reasons'])
    assert_result(result)


def test_successful_strands_are_reused_when_falling_back(monkeypatch):
    # Let single units converge, but fail the first dimer attempts. Later
    # candidates can reuse identical successful single-strand realizations.
    force_nonconvergence(monkeypatch, lambda context, graph: len(graph) > 25 and context['seed'] < 4)
    request = automatic(3, 2)
    request['search'].update(candidate_limit=30, keep=10, proposal_limit=300)
    request['geometry'].update(attempts_per_strand=1, max_candidates=10)
    result = LigninBuilder(request).run()
    assert result.status == 'complete'
    assert any(a['status'] == 'cached' for a in result.data['geometry']['attempts'])
    assert_result(result)


def test_retry_torsions_preserve_bonds_ring_closures_and_existing_units():
    from MakroLyzer.builder_modules.lignin.geometry import vary_incoming_torsions
    request = automatic(2, 1)
    result = LigninBuilder(request).run()
    graph = result.graphs[0]
    original = deepcopy(graph)
    incoming_id = max(data['monomer_id'] for _, data in graph.nodes(data=True))
    vary_incoming_torsions(graph, [incoming_id], np.random.default_rng(42))
    changed = False
    for node, data in graph.nodes(data=True):
        point = np.array([data[key] for key in ('x', 'y', 'z')])
        before = np.array([original.nodes[node][key] for key in ('x', 'y', 'z')])
        if data['monomer_id'] != incoming_id:
            np.testing.assert_array_equal(point, before)
        changed |= not np.allclose(point, before)
    assert changed
    for left, right in graph.edges:
        distance = lambda g: np.linalg.norm([g.nodes[left][key]-g.nodes[right][key]
                                             for key in ('x', 'y', 'z')])
        assert distance(graph) == pytest.approx(distance(original))
    matching_atoms(original, graph)


@pytest.mark.parametrize('mutation', [
    lambda d: d['geometry']['attempts'].clear(),
    lambda d: d['geometry']['attempts'][0].update(candidate_id=True),
    lambda d: d['geometry']['attempts'][0].update(attempt=999),
    lambda d: d['geometry']['settings'].pop('enabled'),
    lambda d: d['geometry']['settings'].update(max_candidates=0),
    lambda d: d['outputs'].update(xyz=[{'strand_id':999,'path':'wrong.xyz'}]),
    lambda d: d['provenance'].update(python=None),
    lambda d: d['report']['actual'].update(total_units=True),
    lambda d: d['coordinates'][0].update(optimization={'converged':True, 'status':0}),
])
def test_saved_geometry_metadata_and_output_references_are_validated(mutation):
    data = LigninBuilder(automatic(1, 1)).run().to_dict()
    mutation(data)
    with pytest.raises(ValueError):
        LigninEnsembleResult.from_dict(data)


def test_optimizer_exceptions_are_recorded_and_retried(monkeypatch):
    original = globalHelpers._optimize_structure
    def fail_first(graph, max_iterations=1500, **kwargs):
        if globalHelpers._OPTIMIZATION_CONTEXT.get()['seed'] == 0:
            raise RuntimeError('Force-field construction failed in the first attempt.')
        return original(graph, max_iterations, **kwargs)
    monkeypatch.setattr(globalHelpers, '_optimize_structure', fail_first)
    request = automatic(1, 1)
    request['search'].update(candidate_limit=1, keep=1)
    result = LigninBuilder(request).run()
    assert result.status == 'complete'
    failed = result.data['geometry']['attempts'][0]
    assert failed['status'] == 'failed'
    assert failed['optimizations'][0]['status'] == 'failed'
    assert 'Force-field' in failed['optimizations'][0]['error']
    assert_result(result)


def test_real_automatic_branched_ensemble_replay():
    request = automatic(6, 1, motifs=(ETHER, 'biphenyl-ether-5-O-4'), targets={
        'branching_density': {'value': 100/6, 'tolerance': 1},
        'mean_branch_size': {'value': 2, 'tolerance': 1}})
    request['search'].update(seed=5, candidate_limit=5, keep=3, proposal_limit=300)
    request['geometry'].update(attempts_per_strand=2, max_candidates=3)
    result = LigninBuilder(request).run()
    assert result.status == 'complete'
    assert result.data['target_status'] == 'targets_met'
    assert result.data['report']['actual']['extra_arms'] == 1
    assert_result(result)


@pytest.mark.parametrize('flag', ['--lignin-topology-only', '--lignin-report'])
def test_automatic_cli_options_require_a_lignin_request(flag, monkeypatch):
    from MakroLyzer.input_handling.readInput import readCommandLine
    argv = ['MakroLyzer', flag]
    if flag == '--lignin-report':
        argv.append('result.json')
    monkeypatch.setattr('sys.argv', argv)
    with pytest.raises(SystemExit) as exc:
        readCommandLine()
    assert exc.value.code == 2


@pytest.mark.parametrize('intermediate', [None, 100])
def test_uff_iteration_budget_reaches_internal_trials_and_is_persisted(intermediate):
    request = automatic(3, 1, motifs=('spirodienone-beta-1',))
    request['search'].update(candidate_limit=1, keep=1)
    request['geometry'].update(attempts_per_strand=1, max_candidates=1)
    request['geometry']['intermediate_iterations'] = intermediate
    result = LigninBuilder(request, max_iterations=3).run()
    data = assert_result(result)
    assert data['geometry']['settings']['max_iterations'] == 3
    calls = [call for attempt in data['geometry']['attempts'] for call in attempt['optimizations']]
    assert any(call['stage'] == 'placement' for call in calls)
    assert all(call['max_iterations'] == 3 for call in calls)
    assert any(attempt['warnings'] for attempt in data['geometry']['attempts'])


@pytest.mark.parametrize('source_status', ['topology_only', 'complete', 'geometry_failed'])
def test_cli_replays_saved_ensemble_without_search(source_status, tmp_path, monkeypatch, capsys):
    """The ensemble JSON is direct CLI input and preserves the original plans."""
    request = automatic(4, 2, enabled=source_status != 'topology_only')
    with monkeypatch.context() as source_patch:
        if source_status == 'geometry_failed':
            force_nonconvergence(source_patch, lambda context, graph: True)
        saved = LigninBuilder(request, output_dir=tmp_path/'original').run()
    assert saved.status == source_status
    path = tmp_path/'original'/'construction-histories'/'ensemble.json'
    original_bytes = path.read_bytes()
    original = saved.data
    candidate = next((item for item in original['candidates']
                      if item['id'] == original['selected_candidate_id']), original['candidates'][0])

    def no_search(*args, **kwargs):
        pytest.fail('Archive replay started another theoretical search.')
    monkeypatch.setattr('MakroLyzer.builder_modules.lignin.ensemble.search_ensembles', no_search)
    monkeypatch.chdir(tmp_path)
    # Use the exact simple command proposed by the user, with default outputs.
    monkeypatch.setattr('sys.argv', ['MakroLyzer', '-buildLignin', str(path)])
    main()
    terminal = capsys.readouterr()
    assert 'Lignin output: lignin\n' in terminal.out
    assert '[Lignin ' in terminal.err
    assert 'Finished: complete' in terminal.err
    replayed = LigninEnsembleResult.load(tmp_path/'lignin'/'construction-histories'/'ensemble.json')
    data = assert_result(replayed)
    assert data['status'] == 'complete'
    assert data['candidates'] == [candidate]
    assert data['selected_candidate_id'] == candidate['id']
    assert data['report'] == candidate['report']
    assert data['search'] == original['search']
    assert len(list((tmp_path/'lignin'/'structures').glob('*.xyz'))) == 2
    assert path.read_bytes() == original_bytes


def test_archive_replay_keeps_previously_selected_fallback_candidate(tmp_path, monkeypatch):
    """A realized fallback must not silently revert to the first ranked plan."""
    request = automatic(1, 1, kinds=('H', 'S'), targets={'Mn': {'value': 160, 'tolerance': .1}})
    request['search'].update(candidate_limit=10, keep=3)
    request['geometry']['attempts_per_strand'] = 1
    with monkeypatch.context() as source_patch:
        force_nonconvergence(source_patch, lambda context, graph: context['seed'] == 0)
        source = LigninBuilder(request).run()
    data = source.data
    assert data['selected_candidate_id'] != data['candidates'][0]['id']
    source.save(tmp_path/'source.json')
    replayed = LigninBuilder(tmp_path/'source.json', max_iterations=1700).run()
    result = assert_result(replayed)
    assert replayed.status == 'complete'
    assert result['selected_candidate_id'] == data['selected_candidate_id']
    assert result['report'] == data['report']
    assert result['geometry']['settings']['max_iterations'] == 1700


def test_archive_replay_failure_saves_theory_and_no_xyz(tmp_path, monkeypatch):
    """Replay failure retains diagnostics through the same CLI failure contract."""
    source = LigninBuilder(automatic(2, 1, enabled=False)).run()
    source.save(tmp_path/'theory.json')
    force_nonconvergence(monkeypatch, lambda context, graph: True)
    monkeypatch.setattr('sys.argv', ['MakroLyzer', '-buildLignin', str(tmp_path/'theory.json'),
                                    '--lignin-output-dir', str(tmp_path/'failed')])
    with pytest.raises(SystemExit) as exc:
        main()
    assert exc.value.code == 1
    saved = LigninEnsembleResult.load(tmp_path/'failed'/'construction-histories'/'ensemble.json')
    assert saved.status == 'geometry_failed'
    assert saved.data['candidates'] == [source.data['candidates'][0]]
    assert not list((tmp_path/'failed'/'structures').iterdir())
    assert (tmp_path/'failed'/'construction-histories'/'strand0.json').is_file()


@pytest.mark.parametrize('invalid', ['no_candidates', 'inconsistent_report'])
def test_unbuildable_archive_is_rejected_before_geometry_or_output(invalid, tmp_path, monkeypatch):
    """Validate complete archive contents before replay, including empty searches."""
    request = automatic(2, 1, enabled=False)
    if invalid == 'no_candidates':
        request['search']['proposal_limit'] = 0
    data = LigninBuilder(request).run().data
    if invalid == 'inconsistent_report':
        data['candidates'][0]['report']['actual']['total_units'] += 1
    monkeypatch.setattr(globalHelpers, 'optimize_structure', forbid_uff)
    with pytest.raises(ValueError):
        LigninBuilder(data, output_dir=tmp_path/'invalid').run()
    assert not (tmp_path/'invalid').exists()


def test_archive_topology_only_never_optimizes(tmp_path, monkeypatch):
    """The topology-only switch still overrides geometry for archived inputs."""
    source = LigninBuilder(automatic(2, 1)).run()
    monkeypatch.setattr(globalHelpers, 'optimize_structure', forbid_uff)
    result = LigninBuilder(source.data, topology_only=True, output_dir=tmp_path/'theory').run()
    data = assert_result(result)
    assert data['status'] == 'topology_only'
    assert data['geometry']['attempts'] == []
    assert not list((tmp_path/'theory'/'structures').iterdir())


def test_progress_reports_real_build_without_changing_results(tmp_path, capsys):
    """Live reporting must preserve seeded search, UFF coordinates and archives."""
    request = automatic(5, 1)
    request['search']['candidate_limit'] = 1
    quiet = LigninBuilder(request).run()
    assert '[Lignin ' not in capsys.readouterr().err
    live = LigninBuilder(request, progress=True, output_dir=tmp_path/'live').run()
    output = capsys.readouterr().err
    for message in ('Validating input', 'Searching theoretical', 'Search finished',
                    'strand 1/1 (5 units)', 'attempt 1/2', 'Growth step 1/4',
                    'UFF', 'rough growth remaining', 'Final UFF',
                    'Checking chemistry and geometry', 'Writing structures', 'Finished: complete'):
        assert message in output
    quiet_data, live_data = quiet.data, live.data
    quiet_data.pop('outputs')
    live_data.pop('outputs')
    assert quiet_data == live_data


def test_progress_topology_only_and_archive_replay(tmp_path, monkeypatch, capsys):
    """Both user entry paths describe skipped work and finish with honest status."""
    from MakroLyzer.builder_modules.lignin.progress import BuildProgress
    messages = []
    original_update = BuildProgress.update

    def record_update(self, message, **kwargs):
        messages.append(message)
        original_update(self, message, **kwargs)

    monkeypatch.setattr(BuildProgress, 'update', record_update)
    monkeypatch.setattr(globalHelpers, 'optimize_structure', forbid_uff)
    source = LigninBuilder(automatic(2, 1, enabled=False), progress=True).run()
    assert any('proposals,' in message and 'best fit:' in message for message in messages)
    output = capsys.readouterr().err
    assert 'Topology-only: skipping 3D' in output
    assert 'Finished: topology_only' in output
    assert 'UFF' not in output
    LigninBuilder(source.data, topology_only=True, progress=True).run()
    output = capsys.readouterr().err
    assert 'Searching theoretical' not in output
    assert 'Finished: topology_only' in output


def test_progress_reports_retry_failure_and_cleans_up(monkeypatch, capsys):
    """Reachable optimizer nonconvergence keeps retries and failure semantics."""
    from MakroLyzer.builder_modules.lignin.progress import current_progress
    force_nonconvergence(monkeypatch, lambda context, graph: True)
    result = LigninBuilder(automatic(1, 1), progress=True).run()
    assert result.status == 'geometry_failed'
    output = capsys.readouterr().err
    assert 'Attempt failed:' in output
    assert 'attempt 2/2' in output
    assert 'Finished: geometry_failed' in output
    assert current_progress() is None
    assert globalHelpers._OPTIMIZATION_OBSERVER.get() is None


def test_progress_validation_failure_cleans_up(capsys):
    """Invalid user input should fail before search and stop the heartbeat."""
    from MakroLyzer.builder_modules.lignin.progress import current_progress
    request = automatic()
    request['search']['proposal_limit'] = -1
    with pytest.raises(ValueError):
        LigninBuilder(request, progress=True).run()
    output = capsys.readouterr().err
    assert 'Build failed:' in output
    assert 'Searching theoretical' not in output
    assert current_progress() is None
    assert globalHelpers._OPTIMIZATION_OBSERVER.get() is None


def test_progress_heartbeat_during_optimizer_call(monkeypatch, capsys):
    """A blocked optimizer boundary can still publish its current activity."""
    from threading import Event, current_thread
    from MakroLyzer.builder_modules.lignin import progress
    original_progress = progress.BuildProgress
    original_optimize = globalHelpers._optimize_structure
    heartbeat_seen = Event()

    class ObservedProgress(original_progress):
        """Use a short heartbeat interval to avoid a slow wall-clock test."""
        def __init__(self):
            super().__init__(interval=0.01)

        def _write(self):
            super()._write()
            if self.message.endswith('atoms') and current_thread().name == 'lignin-progress':
                heartbeat_seen.set()

    def optimize(graph, max_iterations=1500, **kwargs):
        # Waiting releases the GIL, as native calls must do for live heartbeats.
        assert heartbeat_seen.wait(2)
        return original_optimize(graph, max_iterations, **kwargs)

    monkeypatch.setattr(progress, 'BuildProgress', ObservedProgress)
    monkeypatch.setattr(globalHelpers, '_optimize_structure', optimize)
    result = LigninBuilder(automatic(1, 1), progress=True).run()
    assert result.status == 'complete'
    assert capsys.readouterr().err.count('UFF seed') >= 2


def test_live_diagnostics_preserve_plans_and_failed_final(tmp_path, monkeypatch):
    """An interrupted or rejected build retains replayable plans and UFF evidence."""
    force_nonconvergence(monkeypatch, lambda context, graph: context['stage'] in ('relaxation', 'final'))
    request = automatic(2, 1)
    request['geometry'].update(attempts_per_strand=1, max_candidates=1)
    builder = LigninBuilder(request, output_dir=tmp_path / 'sample')
    result = builder.run()
    assert result.status == 'geometry_failed'
    folder = tmp_path / 'sample-diagnostics'
    search = json.loads((folder / 'search.json').read_text())
    assert search['candidates']
    plan_path = next(folder.glob('candidate-*-strand-*.json'))
    LigninStrand.from_dict(json.loads(plan_path.read_text()))
    events = [json.loads(line) for line in (folder / 'events.jsonl').read_text().splitlines()]
    growth = next(event for event in events
                  if event['event'] == 'optimization_finished' and event['stage'] == 'relaxation')
    assert growth['result_validation']['valid']
    assert growth['result_validation']['worst_bond']
    assert not (folder / 'attempt-0-first-invalid-growth.json').exists()
    assert any(event['event'] == 'optimization_started' and event['stage'] == 'final' for event in events)
    assert any(event['event'] == 'optimization_finished' and event['stage'] == 'final'
               and event['converged'] is False and event['elapsed_seconds'] >= 0 for event in events)
    assert any(event['event'] == 'attempt_finished' and event['status'] == 'failed' for event in events)
    snapshot = json.loads((folder / 'attempt-0-final.json').read_text())
    assert snapshot['atoms'] and snapshot['validation']['worst_bond']
    assert snapshot['optimization']['converged'] is False


def test_live_diagnostics_survive_interruption(tmp_path, monkeypatch):
    """Plans and the start event reach disk before a long UFF call can stop."""
    original = globalHelpers._optimize_structure

    def interrupted(graph, max_iterations=1500, **kwargs):
        if globalHelpers._OPTIMIZATION_CONTEXT.get()['stage'] == 'final':
            raise KeyboardInterrupt()
        return original(graph, max_iterations, **kwargs)

    monkeypatch.setattr(globalHelpers, '_optimize_structure', interrupted)
    builder = LigninBuilder(automatic(2, 1), output_dir=tmp_path / 'sample')
    with pytest.raises(KeyboardInterrupt):
        builder.run()
    folder = tmp_path / 'sample-diagnostics'
    assert (folder / 'search.json').exists()
    events = [json.loads(line) for line in (folder / 'events.jsonl').read_text().splitlines()]
    assert events[-1]['event'] == 'optimization_started'
    assert events[-1]['stage'] == 'final'


@pytest.mark.parametrize('optimizer', ['native', 'guarded'])
@pytest.mark.parametrize('relaxation', ['global', 'local'])
def test_iteration_limit_can_export_with_explicit_warning(tmp_path, monkeypatch, capsys, optimizer, relaxation):
    """Real replay keeps valid UFF coordinates when only convergence fails."""
    force_nonconvergence(monkeypatch, lambda context, graph: True)
    request = automatic(2, 1)
    request['geometry'].update(require_convergence=False, optimizer=optimizer, relaxation=relaxation)
    result = LigninBuilder(request, output_dir=tmp_path/'warn', progress=True).run()
    assert result.status == 'complete'
    assert 'WARNING: UFF did not converge' in capsys.readouterr().err
    data = result.data
    graph = result.graphs[0]
    assert graph.graph['uff_optimization']['converged'] is False
    assert not validate_geometry(graph)['valid']
    assert validate_geometry(graph, require_convergence=False)['valid']
    record = data['geometry']['attempts'][0]
    assert record['status'] == 'succeeded'
    assert any('not fully minimized' in message for message in record['warnings'])
    final = next(call for call in record['optimizations'] if call['stage'] == 'final')
    assert not final.get('guarded_final_recovery', False)
    restored = LigninEnsembleResult.from_dict(data)
    assert restored.data == data
    assert 'not fully minimized' in (tmp_path/'warn'/'report.md').read_text()
    xyz = next((tmp_path/'warn'/'structures').glob('*.xyz'))
    assert 'WARNING: UFF not converged' in xyz.read_text().splitlines()[1]
    # The policy survives archive replay, without weakening its stored UFF flag.
    replay = LigninBuilder(tmp_path/'warn'/'construction-histories'/'ensemble.json').run()
    assert replay.status == 'complete'
    assert replay.graphs[0].graph['uff_optimization']['converged'] is False
    # Removing the explicit opt-in cannot turn a nonconverged archive strict.
    strict = deepcopy(data)
    strict['geometry']['settings'].pop('require_convergence')
    with pytest.raises(ValueError, match='Saved geometry failed validation'):
        LigninEnsembleResult.from_dict(strict)


def test_warning_policy_with_real_one_iteration_native_uff(tmp_path):
    """Exercise genuine iteration-limit behavior without an injected optimizer."""
    request = automatic(1, 1)
    request['geometry']['require_convergence'] = False
    result = LigninBuilder(request, max_iterations=1, output_dir=tmp_path/'short').run()
    assert result.status == 'complete'
    assert result.graphs[0].graph['uff_optimization']['status'] == 1
    assert validate_geometry(result.graphs[0], require_convergence=False)['valid']
    LigninEnsembleResult.from_dict(result.data)


@pytest.mark.parametrize('optimizer', ['native', 'guarded'])
def test_warning_policy_still_rejects_bad_geometry(monkeypatch, optimizer):
    """Iteration-limit permission does not permit a visibly distorted structure."""
    original = globalHelpers._optimize_structure

    def distorted(graph, max_iterations=1500, **kwargs):
        result = original(graph, max_iterations, **kwargs)
        result.nodes[next(iter(result))]['x'] += 100
        result.graph['uff_optimization'].update(converged=False, status=1)
        return result

    monkeypatch.setattr(globalHelpers, '_optimize_structure', distorted)
    request = automatic(1, 1)
    request['geometry'].update(require_convergence=False, optimizer=optimizer)
    result = LigninBuilder(request).run()
    assert result.status == 'geometry_failed'
    assert not result.graphs
    LigninEnsembleResult.from_dict(result.data)


@pytest.mark.parametrize('value', [0, 1, None, 'false'])
def test_convergence_policy_requires_boolean(value):
    """Reject ambiguous TOML/JSON policy values at the request boundary."""
    request = automatic()
    request['geometry']['require_convergence'] = value
    with pytest.raises(ValueError, match='require_convergence must be boolean'):
        LigninBuilder(request).run()
