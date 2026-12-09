"""Exercise bounded search through real target requests and chemical additions."""

import json
from random import getstate

import networkx as nx
import pytest

from MakroLyzer.builder_modules import globalHelpers
from MakroLyzer.builder_modules.lignin.growth import LigninStrand, search_ensembles
from MakroLyzer.builder_modules.lignin.search import _identity_graph, _same_ensemble
from MakroLyzer.builder_modules.lignin.targets import LigninTargets


ETHER = 'beta-O-4'
ARYL = 'biphenyl-ether-5-O-4'
SPIRO = 'spirodienone-beta-1'
DIBENZO = 'dibenzodioxocin-5-5/4-O-beta'


@pytest.fixture(autouse=True)
def no_uff(monkeypatch):
    """The complete search pipeline must remain coordinate-independent."""
    def forbidden(*args, **kwargs):
        pytest.fail('Search entered UFF geometry optimization.')
    monkeypatch.setattr(globalHelpers, 'optimize_structure', forbidden)


def targets(units=6, strands=2, **updates):
    return LigninTargets(units, strands, **updates)


def plans(result):
    """Compare returned, independently replayable plans rather than object IDs."""
    return [[strand.to_dict() for strand in candidate.strands] for candidate in result.candidates]


def assert_valid(result, request):
    """Check real products against the public validator and native-plan loader."""
    for candidate in result.candidates:
        strands = candidate.strands
        assert request.evaluate(strands) == candidate.report
        assert candidate.report['hard_constraints_met']
        assert sum(len(strand.monomers) for strand in strands) == request.total_units
        assert len(strands) == request.strand_count
        assert len({strand.strand_id for strand in strands}) == request.strand_count
        for strand in strands:
            assert nx.is_connected(strand.graph)
            assert LigninStrand.from_dict(strand.to_dict()).to_dict() == strand.to_dict()
            assert all(not {'x', 'y', 'z'}.intersection(data)
                       for _, data in strand.graph.nodes(data=True))
            assert 'uff_optimization' not in strand.graph.graph
    stats = result.diagnostics
    assert stats['proposals'] == (stats['accepted_additions'] + stats['chemistry_rejections']
                                  + stats['precursor_rejections'])
    assert stats['proposals'] <= result.settings['proposal_limit']
    assert stats['completed'] <= result.settings['candidate_limit']
    assert stats['restarts'] <= result.settings['restart_limit']
    assert len(result.candidates) <= result.settings['keep']
    json.dumps(result.diagnostics, allow_nan=False)
    json.dumps(result.request, allow_nan=False)


def test_seeded_search_reproducibility_and_variable_strand_sizes():
    request = targets(allowed_monomers=['G'], allowed_motifs=[ETHER])
    settings = dict(seed=7, candidate_limit=5, keep=4, proposal_limit=300)
    global_state = getstate()
    first = search_ensembles(request, **settings)
    second = search_ensembles(request.to_dict(), **settings)
    assert getstate() == global_state  # The search owns its RNG.
    assert first.status == 'targets_met'
    assert first.settings == second.settings
    assert first.request == second.request
    assert first.diagnostics == second.diagnostics
    assert plans(first) == plans(second)
    assert [candidate.report for candidate in first.candidates] == [
        candidate.report for candidate in second.candidates]
    assert any(len({len(s.monomers) for s in c.strands}) > 1 for c in first.candidates)
    assert plans(first) != plans(search_ensembles(request, **{**settings, 'seed': 8}))
    assert_valid(first, request)


@pytest.mark.parametrize('kind', 'HGS')
def test_allowed_origins_and_small_mixed_motif_growth(kind):
    request = targets(allowed_monomers=[kind])
    result = search_ensembles(request, seed=3, candidate_limit=2, proposal_limit=200)
    assert result.best is not None
    assert all(set(s.monomers.values()) == {kind}
               for c in result.candidates for s in c.strands)
    assert_valid(result, request)


def test_candidate_and_report_isolation_and_native_save_load(tmp_path):
    request = targets(allowed_monomers=['G'], allowed_motifs=[ETHER])
    result = search_ensembles(request, seed=7, candidate_limit=3, proposal_limit=100)
    before = plans(result)
    strands = result.best.strands
    addition = strands[0].eligible_additions(monomer_types=['G'], linkers=[ETHER, '4-O-beta'])[0]
    strands[0].add(addition.linker, addition.incoming_types,
                   target_id=addition.target_id, start_branch=True)
    report = result.best.report
    report['actual']['composition']['G'] = -1
    report['request']['targets']['invented'] = {}
    assert plans(result) == before
    assert result.best.report['actual']['composition']['G'] == 1
    strand = result.best.strands[0]
    strand.save(tmp_path / 'winner.json')
    assert LigninStrand.load(tmp_path / 'winner.json').to_dict() == strand.to_dict()


def test_actual_proposal_count_includes_failed_and_unselected_trials(monkeypatch):
    original = LigninStrand.add
    calls = []
    def observed(self, *args, **kwargs):
        calls.append((args, kwargs))
        return original(self, *args, **kwargs)
    monkeypatch.setattr(LigninStrand, 'add', observed)
    request = targets(10, 1, allowed_monomers=['S'])
    result = search_ensembles(request, seed=2, candidate_limit=10, proposal_limit=13)
    assert len(calls) == result.diagnostics['proposals'] == 13
    assert result.diagnostics['stop_reason'] == 'proposal_limit'
    assert result.diagnostics['completed'] == 0
    assert result.status == 'search_exhausted'
    assert result.best is None
    assert result.candidates == ()
    assert 1 <= result.diagnostics['largest_partial_units'] < request.total_units


def test_zero_addition_budget_reports_failure_without_claiming_partial_success():
    result = search_ensembles(targets(), proposal_limit=0)
    assert result.status == 'search_exhausted'
    assert result.best is None
    assert result.diagnostics['starts'] == 0
    assert result.diagnostics['largest_partial_units'] == 0
    assert result.diagnostics['stop_reason'] == 'proposal_limit'


def test_seed_only_ensembles_need_no_addition_budget_and_deduplicate_permutations():
    request = targets(2, 2, allowed_monomers=['H', 'S'], allowed_motifs=[])
    result = search_ensembles(request, seed=2, candidate_limit=30, keep=10, proposal_limit=0)
    # HH, HS (same ensemble as SH), SS; IDs/order do not create new samples.
    assert len(result.candidates) == 3
    assert result.diagnostics['distinct'] == 3
    assert result.diagnostics['duplicates'] == 27
    assert result.diagnostics['proposals'] == 0
    assert result.diagnostics['completed'] == 30
    assert_valid(result, request)


def test_blocked_chemistry_exhausts_restarts_honestly():
    request = targets(2, 1, allowed_monomers=['S'], allowed_motifs=['phenylcoumaran-beta-5'])
    result = search_ensembles(request, seed=3, restart_limit=2, proposal_limit=100)
    assert result.status == 'search_exhausted'
    assert result.diagnostics['starts'] == 3
    assert result.diagnostics['restarts'] == 2
    assert result.diagnostics['chemistry_rejections'] > 0
    assert result.diagnostics['accepted_additions'] == 0
    assert result.diagnostics['stop_reason'] == 'restart_limit'
    assert_valid(result, request)


def test_reachable_dead_end_uses_bounded_backtracking_and_fresh_restarts():
    # Resinol joins two beta groups. With only this motif, the resulting dimer
    # has no remaining beta group to add a third unit.
    request = targets(3, 1, allowed_monomers=['G'], allowed_motifs=['resinol-beta-beta'])
    result = search_ensembles(request, seed=5, restart_limit=2,
                              backtrack_limit=2, proposal_limit=100)
    assert result.status == 'search_exhausted'
    assert 0 < result.diagnostics['backtracks'] <= 2 * result.diagnostics['starts']
    assert result.diagnostics['largest_partial_units'] == 2
    assert result.diagnostics['completed'] == 0
    assert result.diagnostics['stop_reason'] == 'restart_limit'
    assert_valid(result, request)


def test_zero_backtracking_budget_can_still_restart():
    request = targets(3, 1, allowed_monomers=['G'], allowed_motifs=['resinol-beta-beta'])
    result = search_ensembles(request, seed=5, restart_limit=1,
                              backtrack_limit=0, proposal_limit=100)
    assert result.diagnostics['backtracks'] == 0
    assert result.diagnostics['restarts'] == 1
    assert result.status == 'search_exhausted'


@pytest.mark.parametrize('units,expected', [(2, False), (3, True), (4, False)])
def test_composite_additions_respect_remaining_unit_budget(units, expected):
    request = targets(units, 1, allowed_monomers=['G'], allowed_motifs=[DIBENZO])
    result = search_ensembles(request, seed=5, candidate_limit=2, restart_limit=1,
                              backtrack_limit=2, proposal_limit=100)
    assert bool(result.candidates) == expected
    if expected:
        assert len(result.best.strands[0].monomers) == 3
        assert sum(result.best.report['actual']['motif_counts'].values()) == 1
        assert result.best.report['actual']['branching_density'] == 0
    assert_valid(result, request)


def test_pending_ethers_are_consumed_when_only_final_spirodienone_is_allowed():
    request = targets(5, 1, allowed_monomers=['G'], allowed_motifs=[SPIRO])
    result = search_ensembles(request, seed=5, candidate_limit=5, keep=5,
                              proposal_limit=500, restart_limit=2)
    assert result.best is not None
    assert any(step.linker in (ETHER, '4-O-beta')
               for c in result.candidates for s in c.strands for step in s.history)
    for candidate in result.candidates:
        assert candidate.report['actual']['motif_counts'][ETHER] == 0
        assert all(m.name == SPIRO for strand in candidate.strands for m in strand.motifs)
    assert result.diagnostics['precursor_rejections'] > 0
    assert_valid(result, request)


def test_branch_guidance_finds_junctions_and_whole_branches():
    request = targets(8, 1, allowed_monomers=['G'], allowed_motifs=[ETHER, ARYL], targets={
        'branching_density': {'value': 25, 'tolerance': 1},
        'mean_branch_size': {'value': 2, 'tolerance': 1}})
    result = search_ensembles(request, seed=5, candidate_limit=5, proposal_limit=500)
    assert result.status == 'targets_met'
    assert result.best.report['actual']['extra_arms'] == 2
    assert result.best.report['actual']['whole_branch_sizes']
    assert any(path.depth > 1 for c in result.candidates for s in c.strands for path in s.paths)
    assert_valid(result, request)


def test_priorities_change_best_motif_under_unmet_targets():
    winners = []
    for weight in (1, 10):
        request = targets(2, 1, allowed_monomers=['G'], allowed_motifs=[ETHER, ARYL], targets={
            'motif_ratios': {
                ETHER: {'value': .8, 'tolerance': .31, 'priority': weight},
                ARYL: {'value': .8, 'tolerance': .31, 'priority': 11-weight}}})
        result = search_ensembles(request, seed=7, candidate_limit=10, proposal_limit=100)
        assert result.status == 'targets_not_met'
        assert result.best.report['hard_constraints_met']
        counts = result.best.report['actual']['motif_counts']
        winners.append(next(name for name, count in counts.items() if count))
        scores = [candidate.report['score'] for candidate in result.candidates]
        assert scores == sorted(scores)
        assert_valid(result, request)
    assert winners == [ARYL, ETHER]


def test_all_tolerances_met_outranks_a_lower_score_that_misses_one():
    # A low-priority composition miss can have smaller aggregate error than
    # a tolerated Mn difference. Every tolerance must still be respected.
    request = targets(2, 2, allowed_monomers=['H', 'S'], allowed_motifs=[], targets={
        'composition': {'H': {'value': .5, 'tolerance': .4, 'priority': .001}},
        'Mn': {'value': 200, 'tolerance': .15}})
    result = search_ensembles(request, seed=2, candidate_limit=30, keep=10, proposal_limit=0)
    assert result.status == 'targets_met'
    assert result.best.report['actual']['composition']['H'] == .5
    assert any(not c.report['targets_met'] and c.report['score'] < result.best.report['score']
               for c in result.candidates)
    assert_valid(result, request)


def test_undefined_target_is_not_dropped_from_score_or_report():
    request = targets(2, 1, allowed_monomers=['G'], allowed_motifs=[ETHER], targets={
        'motif_ratios': {ARYL: {'value': 0, 'tolerance': 1}},
        'mean_branch_size': {'value': 1, 'tolerance': .1}})
    result = search_ensembles(request, seed=3, candidate_limit=10, keep=10, proposal_limit=100,
                              trials_per_step=1, exploration=1)
    assert any(c.report['score'] is None for c in result.candidates)
    for candidate in result.candidates:
        if candidate.report['score'] is None:
            assert not candidate.report['targets_met']
            assert candidate.report['score_reason']
    assert_valid(result, request)


def test_chemical_deduplication_ignores_allocation_ids_and_history_order():
    def build(order, seed_id):
        strand = LigninStrand('G', monomer_id=seed_id)
        strand.add(ETHER, 'G')
        strand.add(ETHER, 'G')
        # Independent branches built in opposite order have the same chemical
        # graph and main/branch designation, despite different unit/path IDs.
        for offset, kind in order:
            strand.add('biphenyl-ether-4-O-5', kind,
                       target_id=seed_id + offset, start_branch=True)
        return strand
    first = build(((0, 'H'), (1, 'G')), 1)
    second = build(((1, 'G'), (0, 'H')), 10)
    assert first.to_dict() != second.to_dict()
    assert _same_ensemble((_identity_graph(first),), (_identity_graph(second),))
    # The same linear chemical product can have different designated paths.
    main = LigninStrand('G')
    main.add(ETHER, 'G')
    side = LigninStrand('G')
    side.add(ETHER, 'G', start_branch=True)
    assert not _same_ensemble((_identity_graph(main),), (_identity_graph(side),))


@pytest.mark.parametrize('name,value', [
    ('seed', -1), ('seed', True), ('seed', 1.5), ('candidate_limit', 0),
    ('candidate_limit', True), ('keep', 0), ('keep', 1.5),
    ('proposal_limit', -1), ('restart_limit', -1), ('backtrack_limit', -1),
    ('trials_per_step', 0), ('trials_per_step', 1.5),
    ('exploration', -1), ('exploration', 1.1), ('exploration', float('nan')),
    ('exploration', True), ('branch_depth_factor', -1),
    ('branch_depth_factor', float('inf')), ('branch_depth_factor', '0.5'),
])
def test_invalid_search_settings(name, value):
    with pytest.raises(ValueError):
        search_ensembles(targets(), **{name: value})


@pytest.mark.parametrize('data', [None, {}, {'mode': 'wrong'},
    {'mode': 'lignin-targets', 'schema_version': 1, 'total_units': 1, 'strand_count': 2}])
def test_invalid_request_boundary(data):
    with pytest.raises(ValueError):
        search_ensembles(data)


def test_extreme_priority_and_zero_exploration_still_terminate():
    request = targets(2, 2, allowed_monomers=['H', 'G'], allowed_motifs=[], targets={
        'composition': {'H': {'value': .5, 'tolerance': 1e-300, 'priority': 1e308}}})
    result = search_ensembles(request, seed=0, candidate_limit=3, exploration=0, proposal_limit=0)
    assert result.diagnostics['completed'] == 3
    assert_valid(result, request)


def test_depth_preference_can_disable_nested_starts_without_disabling_extension():
    request = targets(8, 1, allowed_monomers=['G'], allowed_motifs=[ETHER, ARYL])
    shallow = search_ensembles(request, seed=5, candidate_limit=3, proposal_limit=300,
                               branch_depth_factor=0)
    unrestricted = search_ensembles(request, seed=5, candidate_limit=3, proposal_limit=300,
                                    branch_depth_factor=1)
    assert shallow.best is not None
    assert max(path.depth for c in shallow.candidates for s in c.strands for path in s.paths) == 1
    assert max(path.depth for c in unrestricted.candidates for s in c.strands for path in s.paths) > 1
    assert any(len(path.monomer_ids) > 1 for c in shallow.candidates for s in c.strands
               for path in s.paths if path.depth == 1)
    assert_valid(shallow, request)
    assert_valid(unrestricted, request)


def test_composition_and_mass_targets_fit_actual_products():
    request = targets(10, 2, allowed_monomers=['G', 'S'], allowed_motifs=[ETHER], targets={
        'composition': {'G': {'value': .6, 'tolerance': .01}},
        'Mn': {'value': 1025.063, 'tolerance': .001}})
    result = search_ensembles(request, seed=7, candidate_limit=5, proposal_limit=500)
    assert result.status == 'targets_met'
    assert result.best.report['actual']['composition_counts'] == {'H': 0, 'G': 6, 'S': 4}
    # Six G, four S templates and eight beta-ether oxygen additions.
    mass = 104*12.011 + 128*1.008 + 42*15.999
    assert result.best.report['actual']['Mn'] == pytest.approx(mass / 2)
    assert_valid(result, request)


def test_last_budgeted_proposal_can_still_produce_a_retained_completion():
    request = targets(2, 1, allowed_monomers=['G'], allowed_motifs=[ETHER])
    result = search_ensembles(request, seed=2, candidate_limit=3, proposal_limit=1)
    assert result.status == 'targets_met'
    assert result.diagnostics['proposals'] == result.diagnostics['completed'] == 1
    assert result.diagnostics['stop_reason'] == 'proposal_limit'
    assert_valid(result, request)


def test_two_small_additions_can_fit_better_than_an_immediate_composite():
    request = targets(3, 1, allowed_monomers=['G'], allowed_motifs=[ETHER, DIBENZO], targets={
        'motif_ratios': {ETHER: {'value': 1, 'tolerance': .1}}})
    # The root batch includes all eligible two-unit dibenzodioxocin completions
    # and beta-ether dimers. Target guidance should explore a dimer continuation
    # instead of always finishing immediately with the wrong composite motif.
    result = search_ensembles(request, seed=2, candidate_limit=1, proposal_limit=50,
                              trials_per_step=20, exploration=0)
    assert result.status == 'targets_met'
    assert result.best.report['actual']['motif_counts'][ETHER] == 2
    assert result.best.report['actual']['motif_counts'][DIBENZO] == 0
    assert_valid(result, request)


def test_sampled_completion_survives_budget_exhaustion_on_a_guided_partial_path():
    request = targets(3, 1, allowed_monomers=['G'], allowed_motifs=[ETHER, DIBENZO], targets={
        'motif_ratios': {ETHER: {'value': 1, 'tolerance': .1}}})
    # Spend the entire budget at the root. A sampled composite is complete,
    # whereas the preferred ether continuation still needs one more trial.
    result = search_ensembles(request, seed=2, candidate_limit=1, proposal_limit=8,
                              trials_per_step=20, exploration=0)
    assert result.status == 'targets_not_met'
    assert result.best is not None
    assert result.diagnostics['proposals'] == 8
    assert result.best.report['actual']['motif_counts'][DIBENZO] == 1
    assert_valid(result, request)
