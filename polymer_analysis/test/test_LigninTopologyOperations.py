"""Check complete coordinate-free chemistry using production lignin templates."""

from collections import Counter
from copy import deepcopy
from itertools import product
import json

import networkx as nx
import pytest

from MakroLyzer.builder_modules import globalHelpers
from MakroLyzer.builder_modules.lignin import connections as logic
from MakroLyzer.builder_modules.lignin.builder import LigninBuilder
from MakroLyzer.builder_modules.lignin.helpers import _find_attachment_atom


FORMULAS = {
    'H': Counter(C=9, H=10, O=2), 'G': Counter(C=10, H=12, O=3),
    'S': Counter(C=11, H=14, O=4),
}
# Reference connections are (existing/incoming unit ID, site label) pairs.
# They include retained precursor bonds, independently of dispatch metadata.
BONDS = {
    'beta-O-4': [(0, 'O_4', 1, 'C_b')],
    '4-O-beta': [(0, 'C_b', 1, 'O_4')],
    'phenylcoumaran-beta-5': [(0, 'C_5', 1, 'C_b'), (0, 'O_4', 1, 'C_a')],
    'phenylcoumaran-5-beta': [(0, 'C_b', 1, 'C_5'), (0, 'C_a', 1, 'O_4')],
    'resinol-beta-beta': [(0, 'C_b', 1, 'C_b'), (0, 'O_g', 1, 'C_a'), (0, 'C_a', 1, 'O_g')],
    'biphenyl-ether-5-O-4': [(0, 'O_4', 1, 'C_5')],
    'biphenyl-ether-4-O-5': [(0, 'C_5', 1, 'O_4')],
    '1,2-diarylpropane-1,3-diol-beta-1': [(0, 'C_1', 1, 'C_b')],
    '1,2-diarylpropane-1,3-diol-1-beta': [(0, 'C_b', 1, 'C_1')],
    'spirodienone-beta-1': [(0, 'O_4', 1, 'C_b'), (1, 'C_1', 2, 'C_b'), (1, 'O_a', 2, 'C_a')],
    'spirodienone-1-beta': [(0, 'C_b', 1, 'C_1'), (0, 'C_a', 1, 'O_a'), (1, 'C_b', 2, 'O_4')],
    'dibenzodioxocin-5-5/4-O-beta': [(0, 'C_5', 1, 'C_5'), (0, 'O_4', 2, 'C_a'), (1, 'O_4', 2, 'C_b')],
    'dibenzodioxocin-4-O-beta/5-5': [(0, 'C_b', 1, 'O_4'), (1, 'C_5', 2, 'C_5'), (0, 'C_a', 2, 'O_4')],
}
# S has no C5-H: restrictions depend on the directional chemical providers.
C5_PROVIDERS = {
    'phenylcoumaran-beta-5': (0,), 'phenylcoumaran-5-beta': (1,),
    'biphenyl-ether-5-O-4': (1,), 'biphenyl-ether-4-O-5': (0,),
    'dibenzodioxocin-5-5/4-O-beta': (0, 1),
    'dibenzodioxocin-4-O-beta/5-5': (1, 2),
}
CASES = [
    (linker, kinds) for linker in BONDS
    for kinds in product('HGS', repeat=3 if linker.startswith(('spirodienone', 'dibenzodioxocin')) else 2)
]


@pytest.fixture
def templates(tmp_path):
    """Use the production loader with fresh, disjoint IDs for each unit."""
    recipe = tmp_path / 'seed.json'
    recipe.write_text(json.dumps({'monomer': ['G'], 'linker': []}))
    builder = LigninBuilder(recipe)
    builder.validate_recipe()

    def load(kinds, coordinates=False, monomer_id=0, start_index=0):
        graphs, start = [], start_index
        for identity, kind in enumerate(kinds, start=monomer_id):
            graph = builder.load_monomer(kind, monomer_id=identity, start_index=start)
            start = max(graph) + 1
            if not coordinates:
                for _, data in graph.nodes(data=True):
                    for key in ('x', 'y', 'z'):
                        data.pop(key)
            graphs.append(graph)
        return graphs

    return load


@pytest.fixture
def no_geometry(monkeypatch):
    """Fail if theoretical construction reaches geometry or optimization."""
    from MakroLyzer.builder_modules.lignin.connections import (
        beta_O_4, biphenyl_ether_5_O_4, diarylpropane_diol_beta_1,
        dibenzodioxocin_5_5_4_O_beta, phenylcoumaran_beta_5,
        resinol_beta_beta, spirodienone_beta_1,
    )

    def forbidden(*args, **kwargs):
        pytest.fail('A coordinate-free operation called geometry.')

    monkeypatch.setattr(globalHelpers, 'optimize_structure', forbidden)
    for module in (beta_O_4, biphenyl_ether_5_O_4, diarylpropane_diol_beta_1,
                   dibenzodioxocin_5_5_4_O_beta, phenylcoumaran_beta_5,
                   resinol_beta_beta, spirodienone_beta_1):
        monkeypatch.setattr(module, '_coordinates', forbidden)
        for name in vars(module):
            if name.startswith('place_'):
                monkeypatch.setattr(module, name, forbidden)


def apply(chain, linker, incoming, target=0):
    """Apply the complete public operation in theoretical mode."""
    return logic.apply_linkage(
        chain, linker, incoming, chain_monomer_id=target, place=False,
    )


@pytest.mark.parametrize('linker,kinds', CASES)
def test_all_small_monomer_assignments_without_coordinates(templates, no_geometry, linker, kinds):
    graphs = templates(kinds)
    chain, incoming, target = graphs[0], graphs[1:], 0
    if linker == 'spirodienone-beta-1':
        chain = apply(chain, 'beta-O-4', incoming[0])
        # Load after precursor chemistry, just as the real builder does:
        # beta-ether formation has allocated two additional OH atom IDs.
        incoming = templates(kinds[2:], monomer_id=2, start_index=max(chain) + 1)
        target = 1
    originals = deepcopy([chain, *incoming])
    if any(kinds[index] == 'S' for index in C5_PROVIDERS.get(linker, ())):
        with pytest.raises(ValueError):
            apply(chain, linker, incoming, target)
    else:
        graph = apply(chain, linker, incoming, target)
        # Independent reaction stoichiometry: beta ether adds net O; diol
        # replaces a C3H5O tail by OH; oxidative closures consume H atoms.
        expected = sum((FORMULAS[kind] for kind in kinds), Counter())
        if linker in {'beta-O-4', '4-O-beta'} or linker.startswith('spirodienone'):
            expected['O'] += 1
        if linker.startswith('1,2-diarylpropane'):
            expected.subtract(Counter(C=3, H=4))
        elif linker.startswith('dibenzodioxocin'):
            expected['H'] -= 4
        elif linker not in {'beta-O-4', '4-O-beta'}:
            expected['H'] -= 2
        assert Counter(data['element'] for _, data in graph.nodes(data=True)) == expected
        assert nx.is_connected(graph)
        assert {data['monomer_id'] for _, data in graph.nodes(data=True)} == set(range(len(kinds)))
        for node, data in graph.nodes(data=True):
            assert data['index'] == node
            assert data['degree'] == graph.degree(node)
            assert not {'x', 'y', 'z'}.intersection(data)
            assert sum(graph.edges[node, other]['bond_order'] for other in graph[node]) == {
                'C': 4, 'H': 1, 'O': 2,
            }[data['element']]
        expected_bonds = {
            frozenset((_find_attachment_atom(graph, left_label, left_id),
                       _find_attachment_atom(graph, right_label, right_id)))
            for left_id, left_label, right_id, right_label in BONDS[linker]
        }
        actual_bonds = {
            frozenset((left, right)) for left, right in graph.edges
            if graph.nodes[left]['monomer_id'] != graph.nodes[right]['monomer_id']
        }
        assert actual_bonds == expected_bonds
        assert all(graph.edges[tuple(edge)]['bond_order'] == 1 for edge in expected_bonds)
    for graph, original in zip([chain, *incoming], originals):
        assert nx.utils.graphs_equal(graph, original)


def test_branch_at_older_unit_and_reject_site_reuse(templates, no_geometry):
    units = templates('GG')
    chain = apply(units[0], 'beta-O-4', units[1])
    incoming = templates('G', monomer_id=2, start_index=max(chain) + 1)[0]
    chain = apply(chain, 'beta-O-4', incoming, target=1)
    incoming = templates('H', monomer_id=3, start_index=max(chain) + 1)[0]
    branched = apply(chain, 'biphenyl-ether-4-O-5', incoming, target=1)
    incoming = templates('S', monomer_id=4, start_index=max(branched) + 1)[0]
    unit_graph = nx.Graph()
    unit_graph.add_edges_from(
        (branched.nodes[left]['monomer_id'], branched.nodes[right]['monomer_id'])
        for left, right in branched.edges
        if branched.nodes[left]['monomer_id'] != branched.nodes[right]['monomer_id']
    )
    assert set(unit_graph[1]) == {0, 2, 3}
    original = deepcopy(branched)
    with pytest.raises(ValueError):
        apply(branched, 'biphenyl-ether-4-O-5', incoming, target=1)
    assert nx.utils.graphs_equal(branched, original)
    # Actual chemical prerequisites reject a consumed beta site even without
    # the linear recipe validator's adjacency-based exclusions.
    with pytest.raises(ValueError, match='double bond'):
        apply(branched, '4-O-beta', incoming, target=1)


def test_tail_removal_cannot_delete_a_previous_unit(templates, no_geometry):
    units = templates('GH')
    chain = apply(units[0], 'beta-O-4', units[1])
    incoming = templates('S', monomer_id=2, start_index=max(chain) + 1)[0]
    original = deepcopy(chain)
    with pytest.raises(ValueError, match='other lignin units'):
        apply(chain, '1,2-diarylpropane-1,3-diol-beta-1', incoming, target=1)
    assert nx.utils.graphs_equal(chain, original)


def test_topology_isolates_metadata_and_discards_old_geometry(templates, no_geometry):
    chain, incoming = templates('GH', coordinates=True)
    chain.graph['history'] = {'operations': []}
    chain.graph['uff_optimization'] = {'converged': True}
    chain.nodes[next(iter(chain))]['annotations'] = {'values': []}
    originals = deepcopy(chain), deepcopy(incoming)
    result = apply(chain, 'beta-O-4', incoming)
    result.graph['history']['operations'].append('private')
    result.nodes[next(iter(chain))]['annotations']['values'].append('private')
    assert 'uff_optimization' not in result.graph
    assert all(not {'x', 'y', 'z'}.intersection(data) for _, data in result.nodes(data=True))
    assert nx.utils.graphs_equal(chain, originals[0])
    assert nx.utils.graphs_equal(incoming, originals[1])


def test_registry_matches_supported_chemistry():
    assert set(logic.LINKAGE_OPERATIONS) == set(BONDS) == LigninBuilder.SUPPORTED_LINKERS
    assert len(logic.LINKAGE_OPERATIONS['spirodienone-1-beta'].incoming_roles) == 2
    assert logic.LINKAGE_OPERATIONS['4-O-beta'].motif == 'beta-O-4'


@pytest.mark.parametrize('linker,count', [
    ('unknown', 1), ('dibenzodioxocin-5-5/4-O-beta', 1), ('beta-O-4', 2),
])
def test_reject_invalid_operation_selection(templates, no_geometry, linker, count):
    units = templates('GGG')
    with pytest.raises(ValueError, match='Unsupported linker|incoming monomer graph'):
        apply(units[0], linker, units[1:count + 1])


def test_reject_repeated_monomer_identity(templates, no_geometry):
    chain = templates('G')[0]
    # Independent template loads default to unit zero; allocating fresh atom
    # IDs alone does not make the second template a distinct lignin unit.
    incoming = templates('H')[0]
    incoming = nx.relabel_nodes(incoming, {node: node + max(chain) + 1 for node in incoming})
    with pytest.raises(ValueError, match='distinct, new monomer IDs'):
        apply(chain, 'beta-O-4', incoming)
