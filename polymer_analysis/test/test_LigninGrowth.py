"""Exercise strand state through real coordinate-free additions and queries."""

from dataclasses import FrozenInstanceError

import networkx as nx
import pytest

from MakroLyzer.builder_modules import globalHelpers
from MakroLyzer.builder_modules.lignin.growth import LigninStrand
from MakroLyzer.builder_modules.lignin.connections import LINKAGE_OPERATIONS


ETHER = 'beta-O-4'
REVERSE_ETHER = '4-O-beta'
ARYL = 'biphenyl-ether-4-O-5'
SPIRO = 'spirodienone-beta-1'
DIOL = '1,2-diarylpropane-1,3-diol-beta-1'


@pytest.fixture(autouse=True)
def forbid_optimization(monkeypatch):
    """The growth entry point must never enter coordinate optimization."""
    def forbidden(*args, **kwargs):
        pytest.fail('The theoretical growth model called UFF.')
    monkeypatch.setattr(globalHelpers, 'optimize_structure', forbidden)


def main_chain(count):
    """Return a real beta-ether strand using consecutive IDs starting at one."""
    strand = LigninStrand('G', monomer_id=1)
    for _ in range(count - 1):
        strand.add(ETHER, 'G')
    return strand


def snapshot(strand):
    """Capture the complete public state to check failed operations and queries."""
    return (strand.graph, strand.monomers, strand.paths, strand.history,
            strand.motifs, strand.whole_branches, strand.main_head, strand.branch_heads)


def assert_unchanged(strand, original):
    assert nx.utils.graphs_equal(strand.graph, original[0])
    assert snapshot(strand)[1:] == original[1:]


@pytest.mark.parametrize(('linker', 'incoming', 'protected'), [
    ('biphenyl-ether-5-O-4', 'G', 1),
    (ARYL, 'G', 0),
    ('dibenzodioxocin-5-5/4-O-beta', ('G', 'G'), 2),
    ('dibenzodioxocin-4-O-beta/5-5', ('G', 'G'), 0),
])
def test_ralph_rules_preserve_phenol_after_motif_formation(linker, incoming, protected):
    """Both construction directions protect the same chemical provider role."""
    plain = LigninStrand('G')
    plain.add(linker, incoming)
    options = dict(target_id=protected, start_branch=protected != plain.main_head)
    plain.add(ETHER, 'G', **options)
    assert plain.ralph_rule_violations() == (protected,)

    strict = LigninStrand('G', ralph_rules=True)
    strict.add(linker, incoming)
    strict = LigninStrand.from_dict(strict.to_dict())
    assert strict.ralph_rules
    before = strict.to_dict()
    assert not strict.eligible_additions(protected, linkers=[ETHER], monomer_types=['G'])
    with pytest.raises(ValueError, match='ralph-rules'):
        strict.add(ETHER, 'G', **options)
    assert strict.to_dict() == before


@pytest.mark.parametrize(('linker', 'incoming'), [
    (ARYL, 'G'),
    ('dibenzodioxocin-4-O-beta/5-5', ('G', 'G')),
])
def test_ralph_rules_reject_motifs_on_previously_etherified_providers(linker, incoming):
    """Introducing the protected role later must enforce the same rule."""
    strict = LigninStrand('G', ralph_rules=True)
    strict.add(ETHER, 'G')
    options = dict(target_id=0, start_branch=True)
    before = strict.to_dict()
    with pytest.raises(ValueError, match='ralph-rules'):
        strict.add(linker, incoming, **options)
    assert strict.to_dict() == before

    plain = LigninStrand('G')
    plain.add(ETHER, 'G')
    plain.add(linker, incoming, **options)
    assert plain.ralph_rule_violations() == (0,)


def test_ralph_rules_keep_other_sites_available():
    """The protected C5-side unit may still link through its beta carbon."""
    strand = LigninStrand('G', ralph_rules=True)
    strand.add('biphenyl-ether-5-O-4', 'G')
    strand.add(REVERSE_ETHER, 'G')
    assert not strand.ralph_rule_violations()


def assert_product(strand):
    """Check chemical and path identity consistency without relying on coordinates."""
    graph = strand.graph
    assert nx.is_connected(graph)
    assert all(not {'x', 'y', 'z'}.intersection(data) for _, data in graph.nodes(data=True))
    assert sorted(unit for path in strand.paths for unit in path.monomer_ids) == sorted(strand.monomers)
    for node, data in graph.nodes(data=True):
        assert data['index'] == node
        assert data['degree'] == graph.degree(node)
        assert sum(graph.edges[node, neighbor]['bond_order'] for neighbor in graph[node]) == {
            'C': 4, 'H': 1, 'O': 2,
        }[data['element']]
    for motif in strand.motifs:
        assert motif.interunit_bonds
        for left, right in motif.interunit_bonds:
            assert graph.edges[left, right]['bond_order'] == 1
            assert graph.nodes[left]['monomer_id'] != graph.nodes[right]['monomer_id']


@pytest.mark.parametrize('kind', 'HGS')
def test_seed_state_and_eligible_choices_are_coordinate_free(kind):
    strand = LigninStrand(kind, strand_id=3, monomer_id=1)
    assert strand.seed == (1, kind)
    assert strand.strand_id == 3
    assert strand.monomers == {1: kind}
    assert strand.main_head == 1
    assert strand.branch_heads == strand.history == strand.motifs == ()
    assert strand.whole_branches == {}
    original = snapshot(strand)
    choices = strand.eligible_additions()
    assert choices == strand.eligible_additions()
    assert choices
    assert SPIRO not in {choice.linker for choice in choices}
    for choice in choices:
        trial = strand.copy()
        step = trial.add(choice.linker, choice.incoming_types, target_id=choice.target_id)
        assert step.new_head == trial.main_head
        assert_product(trial)
    assert_unchanged(strand, original)
    assert_product(strand)


def test_two_independent_branches_preserve_main_and_other_heads():
    strand = main_chain(7)
    strand.add(ARYL, 'H', target_id=2, start_branch=True)
    strand.add(ARYL, 'G', target_id=5, start_branch=True)
    assert strand.main_head == 7
    assert strand.branch_heads == (8, 9)
    step = strand.add(REVERSE_ETHER, 'G', target_id=9)
    assert step.previous_head == 9 and step.new_head == 10
    assert strand.main_head == 7
    assert strand.branch_heads == (8, 10)
    strand.add(REVERSE_ETHER, 'S', target_id=10)
    assert strand.branch_heads == (8, 11)
    assert strand.paths[0].monomer_ids == tuple(range(1, 8))
    assert strand.whole_branches == {1: (8,), 2: (9, 10, 11)}
    assert_product(strand)


def test_nested_branch_counts_as_one_whole_five_monomer_branch():
    strand = main_chain(4)
    strand.add(ARYL, 'G', target_id=2, start_branch=True)  # 5
    strand.add(REVERSE_ETHER, 'G', target_id=5)  # 6
    strand.add(REVERSE_ETHER, 'G', target_id=6)  # 7
    strand.add(ARYL, 'G', target_id=6, start_branch=True)  # 8
    strand.add(REVERSE_ETHER, 'G', target_id=8)  # 9
    assert strand.main_head == 4
    assert strand.branch_heads == (7, 9)
    assert strand.paths[1].depth == 1
    assert strand.paths[2].depth == 2
    assert strand.paths[2].parent_id == 1
    assert strand.paths[2].attachment_id == 6
    assert strand.whole_branches == {1: (5, 6, 7, 8, 9)}
    assert_product(strand)


def test_blocked_main_head_is_retained_and_branch_can_continue():
    strand = LigninStrand('S', monomer_id=1)
    strand.add(REVERSE_ETHER, 'S')  # 2 has etherified phenol, but free beta.
    strand.add(REVERSE_ETHER, 'S', target_id=2, start_branch=True)
    original = snapshot(strand)
    assert strand.main_head == 2
    assert strand.branch_heads == (3,)
    assert strand.blocked_heads == (2,)
    assert strand.head_availability()[2].additions == ()
    assert strand.head_availability()[3].additions
    assert_unchanged(strand, original)
    strand.add(REVERSE_ETHER, 'S', target_id=3)
    assert strand.main_head == 2
    assert strand.branch_heads == (4,)
    assert strand.blocked_heads == (2,)
    assert_product(strand)


@pytest.mark.parametrize('linker', tuple(LINKAGE_OPERATIONS))
def test_all_directional_operations_record_ordered_units_and_roles(linker):
    strand = LigninStrand('G')
    if linker == SPIRO:
        strand.add(ETHER, 'S')
    operation = LINKAGE_OPERATIONS[linker]
    kinds = ('H', 'G') if len(operation.incoming_roles) == 2 else ('G',)
    previous_head = strand.main_head
    first_id = max(strand.monomers) + 1
    step = strand.add(linker, kinds)
    incoming_ids = tuple(range(first_id, first_id + len(kinds)))
    assert step.incoming == tuple(zip(incoming_ids, kinds))
    assert step.target_id == previous_head == step.previous_head
    assert step.new_head == strand.main_head == incoming_ids[-1]
    assert strand.paths[0].monomer_ids == tuple(strand.monomers)
    assert strand.branch_heads == ()  # Intrinsic motif rings do not create paths.
    assert strand.motifs[-1].name == operation.motif
    roles = dict(step.participants)
    assert roles[f'chain_{operation.chain_role}'] == previous_head
    for role, identity in zip(operation.incoming_roles, incoming_ids):
        assert roles[f'incoming_{role}'] == identity
    assert_product(strand)


def test_spirodienone_absorbs_only_its_precursor_and_retains_partner_identity():
    strand = main_chain(3)
    assert tuple(motif.id for motif in strand.motifs) == (0, 1)
    step = strand.add(SPIRO, 'H')
    assert step.consumed_motif_ids == (1,)
    assert dict(step.participants)['existing_phenol_partner'] == 2
    assert tuple(motif.name for motif in strand.motifs) == (ETHER, SPIRO)
    assert len(strand.motifs[-1].interunit_bonds) == 3
    assert len(strand.history) == 3
    strand.add(ETHER, 'S')
    assert tuple(motif.name for motif in strand.motifs) == (ETHER, SPIRO, ETHER)
    assert_product(strand)


def test_eligibility_uses_current_chemistry_and_filters_without_consuming_ids():
    strand = LigninStrand('G')
    original = snapshot(strand)
    view = strand.availability(0, monomer_types=('H',), linkers=(ARYL,))
    assert view.free_sites == ('C_5',)
    assert view.possible_linkers == (ARYL,)
    assert len(view.additions) == 1
    assert strand.eligible_additions(max_new_units=0) == ()
    assert all(len(choice.incoming_types) == 1 for choice in strand.eligible_additions(max_new_units=1))
    assert strand.eligible_additions(linkers=()) == ()
    assert strand.eligible_additions(monomer_types=()) == ()
    assert strand.head_availability(linkers=())[0].additions == ()
    assert_unchanged(strand, original)
    strand.add(ARYL, 'H')
    assert strand.main_head == 1  # Queries did not reserve monomer IDs.
    assert strand.availability(0, linkers=(ARYL,)).free_sites == ()
    assert_product(strand)


def test_eligible_spirodienone_requires_a_real_precursor():
    strand = LigninStrand('G')
    assert strand.eligible_additions(linkers=(SPIRO,)) == ()
    strand.add(ETHER, 'S')
    views = {identity: strand.availability(identity, linkers=(SPIRO,)) for identity in strand.monomers}
    assert not views[0].additions
    assert views[1].free_sites == ('C_1', 'O_a')
    assert {choice.incoming_types for choice in views[1].additions} == {('H',), ('G',), ('S',)}
    strand.add(SPIRO, 'G')
    assert strand.eligible_additions(linkers=(SPIRO,)) == ()


@pytest.mark.parametrize('linker,incoming', [(REVERSE_ETHER, 'G'), (DIOL, 'H')])
def test_chemical_failure_rolls_back_graph_heads_history_and_allocations(linker, incoming):
    strand = main_chain(2)
    original = snapshot(strand)
    with pytest.raises(ValueError):
        strand.add(linker, incoming)
    assert_unchanged(strand, original)
    strand.add(ETHER, 'S')
    assert strand.main_head == 3
    assert_product(strand)


def test_stale_eligible_choice_is_revalidated():
    strand = LigninStrand('G')
    choice, = strand.eligible_additions(0, monomer_types=('H',), linkers=(ARYL,))
    strand.add(choice.linker, choice.incoming_types, target_id=choice.target_id)
    original = snapshot(strand)
    with pytest.raises(ValueError):
        strand.add(choice.linker, choice.incoming_types, target_id=choice.target_id, start_branch=True)
    assert_unchanged(strand, original)


def test_copies_and_exported_graphs_cannot_modify_another_candidate():
    strand = main_chain(2)
    original = snapshot(strand)
    candidate = strand.copy()
    candidate.add(ARYL, 'H', target_id=1, start_branch=True)
    exported = strand.graph
    exported.remove_node(next(iter(exported)))
    view = strand.whole_branches
    view[99] = (100,)
    with pytest.raises(FrozenInstanceError):
        strand.paths[0].monomer_ids = ()
    assert_unchanged(strand, original)
    assert candidate.main_head == 2
    assert candidate.branch_heads == (3,)


@pytest.mark.parametrize('kwargs', [
    {'linker': 'unknown', 'incoming_types': 'G'},
    {'linker': ETHER, 'incoming_types': 'X'},
    {'linker': ETHER, 'incoming_types': ('G', 'S')},
    {'linker': 'dibenzodioxocin-5-5/4-O-beta', 'incoming_types': 'G'},
    {'linker': ETHER, 'incoming_types': 'G', 'target_id': 99},
    {'linker': ETHER, 'incoming_types': 'G', 'target_id': True},
    {'linker': ETHER, 'incoming_types': 'G', 'start_branch': 1},
])
def test_invalid_addition_selection_leaves_state_unchanged(kwargs):
    strand = LigninStrand('G')
    original = snapshot(strand)
    with pytest.raises(ValueError):
        strand.add(**kwargs)
    assert_unchanged(strand, original)


def test_internal_target_requires_explicit_branch_action():
    strand = main_chain(3)
    original = snapshot(strand)
    with pytest.raises(ValueError, match='start_branch=True'):
        strand.add(ARYL, 'G', target_id=2)
    assert_unchanged(strand, original)
    strand.add(ARYL, 'G', target_id=2, start_branch=True)
    assert strand.main_head == 3
    assert strand.branch_heads == (4,)


@pytest.mark.parametrize('filters', [
    {'linkers': ['unknown']}, {'monomer_types': ['X']},
    {'max_new_units': -1}, {'max_new_units': True}, {'max_new_units': 1.5},
])
def test_invalid_query_filters_are_errors_not_empty_eligibility(filters):
    strand = LigninStrand('G')
    original = snapshot(strand)
    with pytest.raises(ValueError):
        strand.eligible_additions(**filters)
    assert_unchanged(strand, original)


@pytest.mark.parametrize('kind,kwargs', [
    ('X', {}), ('G', {'monomer_id': -1}), ('G', {'monomer_id': True}),
    ('G', {'strand_id': 1.5}), ('G', {'strand_id': -1}),
])
def test_invalid_seed_inputs_rejected(kind, kwargs):
    with pytest.raises(ValueError):
        LigninStrand(kind, **kwargs)
