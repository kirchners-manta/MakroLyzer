"""Independent formula and branching checks through real growth/native plans."""

import json
from math import fsum

import pytest

from MakroLyzer.builder_modules import globalHelpers
from MakroLyzer.builder_modules.ligninConnectionLogic import LINKAGE_OPERATIONS
from MakroLyzer.builder_modules.ligninGrowth import LigninStrand
from MakroLyzer.builder_modules.ligninStatistics import describe_ensemble


ETHER = 'beta-O-4'
ARYL = 'biphenyl-ether-4-O-5'
FORMULAS = {'H': {'C': 9, 'H': 10, 'O': 2},
            'G': {'C': 10, 'H': 12, 'O': 3},
            'S': {'C': 11, 'H': 14, 'O': 4}}


@pytest.fixture(autouse=True)
def no_uff(monkeypatch):
    """The public measurements must never request geometry optimization."""
    def forbidden(*args, **kwargs):
        pytest.fail('Statistics entered geometry optimization.')
    monkeypatch.setattr(globalHelpers, 'optimize_structure', forbidden)


def chain(count, *, strand_id=0):
    """Build a reachable G beta-ether main path, with unit IDs starting at 1."""
    strand = LigninStrand('G', monomer_id=1, strand_id=strand_id)
    for _ in range(count - 1):
        strand.add(ETHER, 'G')
    return strand


def nested_branch():
    """The user's five-unit whole side branch, including its nested fork."""
    strand = chain(4)
    strand.add(ARYL, 'G', target_id=2, start_branch=True)
    strand.add('4-O-beta', 'G', target_id=5)
    strand.add('4-O-beta', 'G', target_id=6)
    strand.add(ARYL, 'G', target_id=6, start_branch=True)
    strand.add('4-O-beta', 'G', target_id=8)
    return strand


@pytest.mark.parametrize('kind', 'HGS')
def test_seed_formula_and_undefined_observables(kind):
    strand = LigninStrand(kind)
    record = strand.describe()
    assert record['formula'] == FORMULAS[kind]
    expected_mass = fsum(FORMULAS[kind][element] * mass
                         for element, mass in (('C', 12.011), ('H', 1.008), ('O', 15.999)))
    assert record['molar_mass'] == pytest.approx(expected_mass)
    assert record['composition'][kind] == 1
    assert set(record['motif_ratios'].values()) == {None}
    assert record['mean_branch_size'] is None
    assert record['extra_arms'] == record['branching_density'] == 0
    report = describe_ensemble([strand])
    assert report['Mn'] == report['Mw'] == pytest.approx(expected_mass)
    assert report['dispersity'] == 1
    json.dumps(report, allow_nan=False)


@pytest.mark.parametrize('linker', tuple(LINKAGE_OPERATIONS))
def test_product_formulas_and_canonical_composite_counts(linker):
    strand = LigninStrand('G')
    operation = LINKAGE_OPERATIONS[linker]
    if linker == 'spirodienone-beta-1':
        strand.add(ETHER, 'G')
    incoming = ('H', 'G') if len(operation.incoming_roles) == 2 else ('G',)
    strand.add(linker, incoming)
    record = strand.describe()
    kinds = tuple(strand.monomers.values())
    expected = {element: sum(FORMULAS[kind][element] for kind in kinds)
                for element in ('C', 'H', 'O')}
    if linker in (ETHER, '4-O-beta') or linker.startswith('spirodienone'):
        expected['O'] += 1
    if linker.startswith('1,2-diarylpropane'):
        expected['C'] -= 3
        expected['H'] -= 4
    elif linker.startswith('dibenzodioxocin'):
        expected['H'] -= 4
    elif linker not in (ETHER, '4-O-beta'):
        expected['H'] -= 2
    assert record['formula'] == expected
    assert record['total_units'] == len(kinds)
    assert sum(record['motif_counts'].values()) == 1
    assert record['motif_counts'][operation.motif] == 1
    assert record['motif_ratios'][operation.motif] == 1
    assert record['extra_arms'] == record['branching_density'] == 0


def test_nested_branches_and_ensemble_pooling_survive_native_roundtrip(tmp_path):
    strand = nested_branch()
    strand.save(tmp_path / 'branched.json')
    restored = LigninStrand.load(tmp_path / 'branched.json')
    before = restored.to_dict()
    single = restored.describe()
    assert single == strand.describe()
    assert single['whole_branch_sizes'] == [5]
    assert single['mean_branch_size'] == 5
    assert single['extra_arms'] == 2
    assert single['branching_density'] == pytest.approx(200 / 9)
    other = chain(2, strand_id=1)
    report = describe_ensemble([restored, other])
    assert report['total_units'] == 11
    assert report['extra_arms'] == 2
    assert report['branching_density'] == pytest.approx(200 / 11)
    assert report['mean_branch_size'] == 5
    assert restored.to_dict() == before
    # Nine G templates, six beta ethers (+O) and two aryl closures (-2H).
    m1 = 90 * 12.011 + 104 * 1.008 + 33 * 15.999
    m2 = 20 * 12.011 + 24 * 1.008 + 7 * 15.999
    assert single['molar_mass'] == pytest.approx(m1)
    assert report['Mn'] == pytest.approx((m1 + m2) / 2)
    assert report['Mw'] == pytest.approx((m1*m1 + m2*m2) / (m1 + m2))
    assert report['dispersity'] == pytest.approx(2 * (m1*m1 + m2*m2) / (m1 + m2)**2)


def test_whole_branch_mean_pools_observations_instead_of_strand_means():
    first = nested_branch()
    second = chain(7, strand_id=1)
    second.add(ARYL, 'H', target_id=2, start_branch=True)
    second.add(ARYL, 'G', target_id=5, start_branch=True)
    second.add('4-O-beta', 'G', target_id=9)
    report = describe_ensemble([first, second])
    assert report['whole_branch_sizes'] == [5, 1, 2]
    assert report['mean_branch_size'] == pytest.approx(8 / 3)
    assert report['branching_density'] == pytest.approx(400 / 19)


def test_cyclic_region_with_three_external_arms_counts_once():
    strand = LigninStrand('G', monomer_id=1)
    strand.add('dibenzodioxocin-5-5/4-O-beta', ('G', 'G'))
    strand.add('4-O-beta', 'G', target_id=1, start_branch=True)
    strand.add('4-O-beta', 'G', target_id=2, start_branch=True)
    strand.add(ETHER, 'G', target_id=3)
    record = strand.describe()
    assert record['total_units'] == 6
    assert record['extra_arms'] == 1
    assert record['branching_density'] == pytest.approx(100 / 6)


def test_equal_mass_and_unequal_mass_ensemble_moments():
    records = describe_ensemble([chain(3), chain(3, strand_id=1)])
    assert records['Mn'] == pytest.approx(records['Mw'])
    assert records['dispersity'] == pytest.approx(1)
    records = describe_ensemble([LigninStrand('H'), LigninStrand('S', strand_id=1)])
    h, s = 150.177, 210.229
    assert records['Mn'] == pytest.approx((h + s) / 2)
    assert records['Mw'] == pytest.approx((h*h + s*s) / (h + s))


@pytest.mark.parametrize('strands', [[], [LigninStrand('G'), LigninStrand('S')], [object()]])
def test_invalid_ensemble_inputs(strands):
    with pytest.raises(ValueError):
        describe_ensemble(strands)


def test_head_and_path_designation_does_not_change_structural_branch_density():
    main = chain(3)
    branch = chain(2)
    branch.add(ETHER, 'G', start_branch=True)
    a, b = main.describe(), branch.describe()
    assert main.main_head == 3
    assert branch.main_head == 2
    assert a['extra_arms'] == b['extra_arms'] == 0
    assert a['branching_density'] == b['branching_density'] == 0
    assert a['mean_branch_size'] is None
    assert b['whole_branch_sizes'] == [1]
