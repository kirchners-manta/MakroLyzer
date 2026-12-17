"""Validate external target requests and evaluate reachable growth ensembles."""

from copy import deepcopy
import json

import pytest

from MakroLyzer.builder_modules.lignin.growth import LigninStrand
from MakroLyzer.builder_modules.lignin.targets import LigninTargets


ETHER = 'beta-O-4'
SPIRO = 'spirodienone-beta-1'


def request(**updates):
    """The versioned target-input boundary, independent of CLI replay JSON."""
    data = {'mode': 'lignin-targets', 'schema_version': 1,
            'total_units': 12, 'strand_count': 2}
    data.update(updates)
    return data


def spec(value, tolerance, priority=1):
    return {'value': value, 'tolerance': tolerance, 'priority': priority}


def test_load_normalize_aliases_and_isolate_request(tmp_path):
    data = request(allowed_motifs=['4-O-beta'], targets={
        'motif_ratios': {'4-O-beta': spec(1, .1)}, 'Mn': spec(1000, .05)})
    path = tmp_path / 'targets.json'
    path.write_text(json.dumps(data))
    target = LigninTargets.load(path)
    normalized = target.to_dict()
    assert normalized['allowed_motifs'] == [ETHER]
    assert normalized['targets']['motif_ratios'] == {ETHER: spec(1, .1)}
    assert LigninTargets.from_dict(normalized).to_dict() == normalized
    normalized['targets']['Mn']['value'] = 9999
    assert target.to_dict()['targets']['Mn']['value'] == 1000


@pytest.mark.parametrize('updates', [
    {'mode': 'lignin-plan'}, {'schema_version': True}, {'schema_version': 2},
    {'total_units': True}, {'total_units': 0}, {'total_units': -1},
    {'total_units': 2.5}, {'total_units': '20'}, {'strand_count': 0},
    {'strand_count': 21}, {'unknown': 1}, {'targets': []}, {'targets': None},
    {'targets': {'bad': spec(1, .1)}}, {'allowed_monomers': []},
    {'allowed_monomers': ['X']}, {'allowed_monomers': ['G', 'G']},
    {'allowed_monomers': 'G'}, {'allowed_motifs': ['missing']},
    {'allowed_motifs': [ETHER, '4-O-beta']}, {'allowed_motifs': []},
    {'targets': {'composition': {'X': spec(.5, .1)}}},
    {'targets': {'motif_ratios': {'x': spec(.5, .1)}}},
    {'targets': {'motif_ratios': {ETHER: spec(.5, .1), '4-O-beta': spec(.5, .1)}}},
    {'targets': {'composition': []}}, {'targets': {'Mn': {'value': 1000}}},
    {'targets': {'Mn': {'value': 1000, 'tolerance': .1, 'weight': 2}}},
])
def test_malformed_request_fields(updates):
    with pytest.raises(ValueError):
        LigninTargets.from_dict(request(**updates))


@pytest.mark.parametrize('name,value', [
    ('Mn', spec(0, .1)), ('Mw', spec(-1, .1)), ('Mn', spec(1000, 1)),
    ('dispersity', spec(.9, .1)), ('mean_branch_size', spec(.5, .1)),
    ('branching_density', spec(-1, .1)), ('Mn', spec(True, .1)),
    ('Mn', spec(float('inf'), .1)), ('Mw', spec(float('nan'), .1)),
    ('Mn', spec(1000, 0)), ('Mn', spec(1000, -1)),
    ('Mn', spec(1000, float('nan'))), ('Mn', spec(1000, .1, 0)),
    ('Mn', spec(1000, .1, float('inf'))), ('Mn', spec(1000, .1, True)),
    ('Mn', spec('1000', .1)),
])
def test_invalid_target_values_and_priorities(name, value):
    with pytest.raises(ValueError):
        LigninTargets.from_dict(request(targets={name: value}))


@pytest.mark.parametrize('targets,extra', [
    ({'composition': {'G': spec(1.1, .1)}}, {}),
    ({'composition': {'G': spec(.5, 1.1)}}, {}),
    ({'composition': {'G': spec(.7, .01), 'S': spec(.7, .01)}}, {}),
    ({'composition': {kind: spec(.2, .01) for kind in 'HGS'}}, {}),
    ({'composition': {'G': spec(.5, .01)}}, {'total_units': 3}),
    ({'composition': {'H': spec(.3, .01)}}, {'allowed_monomers': ['G', 'S']}),
    ({'motif_ratios': {ETHER: spec(.7, .01), SPIRO: spec(.7, .01)}}, {}),
    ({'motif_ratios': {ETHER: spec(1, .01)}}, {'allowed_motifs': [SPIRO]}),
    ({'branching_density': spec(100, 1)}, {}),
    ({'mean_branch_size': spec(25, .1)}, {}),
    ({'Mn': spec(1000, .01), 'Mw': spec(800, .01)}, {}),
    ({'Mn': spec(1000, .01), 'Mw': spec(1500, .01), 'dispersity': spec(1.1, .01)}, {}),
    ({'dispersity': spec(2.5, .1)}, {}),
    ({'dispersity': spec(1.5, .01)}, {'strand_count': 1}),
    ({'Mn': spec(1000, .01), 'Mw': spec(1500, .01)}, {'strand_count': 1}),
    ({'Mn': spec(1e9, .01)}, {}), ({'Mw': spec(1, .01)}, {}),
    ({'Mn': spec(1000, .01)}, {'total_units': 2}),
    ({'Mn': spec(210, .01), 'composition': {'H': spec(1, .01)}}, {'total_units': 2}),
])
def test_provably_contradictory_targets(targets, extra):
    with pytest.raises(ValueError):
        LigninTargets.from_dict(request(targets=targets, **extra))


def test_missing_required_counts_and_duplicate_json_fields(tmp_path):
    with pytest.raises(ValueError):
        LigninTargets.from_dict({'mode': 'lignin-targets', 'schema_version': 1})
    path = tmp_path / 'duplicate.json'
    path.write_text('{"mode":"lignin-targets","total_units":2,"total_units":3}')
    with pytest.raises(ValueError, match='Duplicate JSON'):
        LigninTargets.load(path)


@pytest.mark.parametrize('names,derived,expected', [
    (('Mn', 'Mw'), 'dispersity', 1.5),
    (('Mn', 'dispersity'), 'Mw', 1500),
    (('Mw', 'dispersity'), 'Mn', 1000),
])
def test_missing_mass_moment_is_derived_but_not_scored(names, derived, expected):
    values = {'Mn': 1000, 'Mw': 1500, 'dispersity': 1.5}
    target = LigninTargets.from_dict(request(targets={
        name: spec(values[name], .1) for name in names}))
    strand = LigninStrand('G')
    report = target.evaluate([strand])
    assert report['derived_targets'] == {derived: expected}
    assert len(report['targets']) == 2
    assert derived not in {entry['name'] for entry in report['targets']}
    assert not report['hard_constraints_met']
    json.dumps(report, allow_nan=False)


def test_joint_tolerance_intervals_allow_noncentral_consistency():
    target = LigninTargets.from_dict(request(targets={
        'Mn': spec(1000, .1), 'Mw': spec(950, .1), 'dispersity': spec(1, .1)}))
    assert len(target.to_dict()['targets']) == 3


def test_partial_motif_ratios_use_full_denominator_and_priority_score():
    strand = LigninStrand('G')
    strand.add(ETHER, 'G')
    strand.add('biphenyl-ether-4-O-5', 'H')
    targets = {'composition': {'G': spec(1/3, .1, 2)},
               'motif_ratios': {ETHER: spec(.75, .1, 3)}}
    request_data = request(total_units=3, strand_count=1, targets=targets)
    target = LigninTargets.from_dict(request_data)
    before = deepcopy(strand.to_dict())
    report = target.evaluate([strand])
    assert report['hard_constraints_met']
    assert report['status'] == 'targets_not_met'
    assert [entry['actual'] for entry in report['targets']] == [pytest.approx(2/3), .5]
    assert report['score'] == pytest.approx(2 * ((2/3 - 1/3) / .1)**2 + 3 * ((.5 - .75) / .1)**2)
    assert strand.to_dict() == before
    request_data['targets']['motif_ratios'][ETHER]['priority'] = 6
    weighted = LigninTargets.from_dict(request_data).evaluate([strand])
    assert weighted['score'] - report['score'] == pytest.approx(3 * 2.5**2)


def test_score_does_not_hide_individual_missed_tolerance():
    strand = LigninStrand('G')
    strand.add(ETHER, 'G')
    target = LigninTargets.from_dict(request(total_units=2, strand_count=1, targets={
        'motif_ratios': {ETHER: spec(1, .1)},
        'composition': {'G': spec(.5, .1, .001)}}))
    report = target.evaluate([strand])
    assert report['score'] < 1
    assert not report['targets_met']
    assert report['targets'][0]['met']
    assert not report['targets'][1]['met']


def test_undefined_observables_have_explicit_unmet_checks():
    strand = LigninStrand('G')
    strand.add(ETHER, 'G')
    target = LigninTargets.from_dict(request(total_units=2, strand_count=1,
        targets={'mean_branch_size': spec(1, .1)}))
    report = target.evaluate([strand])
    assert report['status'] == 'targets_not_met'
    assert report['score'] is None
    assert report['targets'][0]['actual'] is None
    assert 'No whole side branches' in report['targets'][0]['reason']
    target = LigninTargets.from_dict(request(total_units=1, strand_count=1,
        targets={'motif_ratios': {ETHER: spec(1, .1)}}))
    report = target.evaluate([LigninStrand('G')])
    assert report['targets'][0]['actual'] is None
    assert report['score'] is None
    assert 'No complete motifs' in report['targets'][0]['reason']


def test_hard_restrictions_remain_independent_of_soft_tolerances():
    strand = LigninStrand('G')
    strand.add(ETHER, 'H')
    target = LigninTargets.from_dict(request(total_units=2, strand_count=1,
        allowed_monomers=['G'], allowed_motifs=[SPIRO],
        targets={'composition': {'H': spec(0, .8)}}))
    report = target.evaluate([strand])
    assert report['targets_met']
    assert report['status'] == 'hard_constraints_failed'
    assert len(report['hard_failures']) == 2


def test_ralph_rules_are_hard_constraints_on_existing_topology():
    """Evaluate the bonds, even when the strand was grown without the policy."""
    strand = LigninStrand('G')
    strand.add('biphenyl-ether-5-O-4', 'G')
    strand.add('beta-O-4', 'G')

    plain = LigninTargets(3, 1)
    strict = LigninTargets.from_dict({**plain.to_dict(), 'ralph-rules': True})
    assert plain.evaluate([strand])['hard_constraints_met']
    report = strict.evaluate(iter([strand]))
    assert report['status'] == 'hard_constraints_failed'
    assert 'free C4–OH on units (1,)' in report['hard_failures'][0]


def test_absorbed_precursor_is_not_forbidden_final_motif():
    strand = LigninStrand('G')
    strand.add(ETHER, 'S')
    strand.add(SPIRO, 'G')
    target = LigninTargets.from_dict(request(total_units=3, strand_count=1,
                                            allowed_motifs=[SPIRO]))
    report = target.evaluate([strand])
    assert report['hard_constraints_met']
    assert report['status'] == 'targets_met'
    assert report['score'] == 0


def test_relative_mass_tolerance_and_boundary_flags():
    strand = LigninStrand('G')
    strand.add(ETHER, 'G')
    mass = 20*12.011 + 24*1.008 + 7*15.999
    target = LigninTargets.from_dict(request(total_units=2, strand_count=1, targets={
        'Mn': spec(mass/1.05, .05), 'dispersity': spec(1, .01)}))
    report = target.evaluate([strand])
    assert report['status'] == 'targets_met'
    assert report['targets'][0]['normalized_deviation'] == pytest.approx(1)
    assert report['targets'][0]['units'] == 'g/mol'
    assert report['targets'][0]['tolerance_kind'] == 'relative'
    assert report['score'] == pytest.approx(1)
    json.dumps(report, allow_nan=False)


def test_empty_allowed_motifs_permits_seed_only_ensemble():
    target = LigninTargets.from_dict(request(total_units=2, allowed_motifs=[],
                                             allowed_monomers=['G']))
    report = target.evaluate([LigninStrand('G'), LigninStrand('G', strand_id=1)])
    assert report['status'] == 'targets_met'
    assert report['score'] == 0


def test_branch_and_all_mass_targets_match_a_real_ensemble():
    strand = LigninStrand('G', monomer_id=1)
    strand.add(ETHER, 'G')
    strand.add(ETHER, 'G')
    strand.add('biphenyl-ether-4-O-5', 'H', target_id=2, start_branch=True)
    other = LigninStrand('S', strand_id=1)
    # G3H with two beta ethers (+2O) and an aryl ether (-2H).
    m1 = 39*12.011 + 44*1.008 + 13*15.999
    m2 = 11*12.011 + 14*1.008 + 4*15.999
    mn = (m1 + m2) / 2
    mw = (m1*m1 + m2*m2) / (m1 + m2)
    target = LigninTargets.from_dict(request(total_units=5, targets={
        'composition': {'G': spec(.6, .01), 'H': spec(.2, .01), 'S': spec(.2, .01)},
        'motif_ratios': {ETHER: spec(2/3, .01)},
        'branching_density': spec(20, .1), 'mean_branch_size': spec(1, .1),
        'Mn': spec(mn, .01), 'Mw': spec(mw, .01), 'dispersity': spec(mw/mn, .01)}))
    report = target.evaluate([strand, other])
    assert report['status'] == 'targets_met'
    assert all(check['met'] for check in report['targets'])
    assert report['score'] == pytest.approx(0, abs=1e-20)
    assert report['derived_targets'] == {}
    json.dumps(report, allow_nan=False)


def test_extreme_positive_priority_does_not_break_json_reporting():
    strand = LigninStrand('G')
    strand.add(ETHER, 'G')
    target = LigninTargets.from_dict(request(total_units=2, strand_count=1, targets={
        'composition': {'G': spec(.5, .1, 1e308)}}))
    report = target.evaluate([strand])
    assert not report['targets_met']
    assert report['score'] is None
    assert report['score_reason']
    json.dumps(report, allow_nan=False)
