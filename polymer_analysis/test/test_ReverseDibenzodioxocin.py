"""Check reverse dibenzodioxocin placement, chemistry and continued growth."""

import json
from collections import Counter
from itertools import product

import networkx as nx
import numpy as np
import pytest

from MakroLyzer.builder_modules.ligninBuilder import LigninBuilder
from MakroLyzer.builder_modules.ligninConnectionLogic import dibenzodioxocin_5_5_4_O_beta as logic


FORWARD = 'dibenzodioxocin-5-5/4-O-beta'
REVERSE = 'dibenzodioxocin-4-O-beta/5-5'
DIOL = '1,2-diarylpropane-1,3-diol-beta-1'


def builder_for(tmp_path, monomers, linkers):
    """Use ordinary JSON recipes with an [A, B] incoming pair."""
    recipe = tmp_path / 'reverse-dibenzodioxocin.json'
    recipe.write_text(json.dumps({'monomer': monomers, 'linker': linkers}))
    return LigninBuilder(recipe)


def templates(builder, kinds):
    """Load disjoint templates in chain, A, B order, as the builder does."""
    graphs = []
    for identity, kind in enumerate(kinds):
        start = max(graphs[-1]) + 1 if graphs else 0
        graphs.append(builder.load_monomer(kind, monomer_id=identity, start_index=start))
    find = logic._find_attachment_atom
    arguments = (find(graphs[0], 'C_a', 0), find(graphs[0], 'C_b', 0),
                 find(graphs[1], 'C_5', 1), find(graphs[1], 'O_4', 1),
                 find(graphs[2], 'C_5', 2), find(graphs[2], 'O_4', 2))
    return graphs, arguments


@pytest.mark.parametrize('kinds', list(product('HGS', 'HG', 'HG')))
def test_reverse_topology_changes_only_the_consumed_sites(tmp_path, kinds):
    """All twelve provider assignments lose four H and retain both oxygens."""
    builder = builder_for(tmp_path, [kinds[0], list(kinds[1:])], [REVERSE])
    builder.validate_recipe()
    graphs, arguments = templates(builder, kinds)
    expected = [graph.copy() for graph in graphs]
    find = logic._find_attachment_atom
    for identity in (1, 2):
        expected[identity].remove_nodes_from([find(expected[identity], label, identity)
                                              for label in ('H_5', 'H_O4')])
    expected[0].edges[arguments[0], arguments[1]]['bond_order'] = 1
    for graph in expected:
        for node, degree in graph.degree():
            graph.nodes[node]['degree'] = degree
    logic.edit_dibenzodioxocin_4_O_beta_5_5_topology(*graphs, *arguments)
    for graph, original in zip(graphs, expected):
        assert nx.utils.graphs_equal(graph, original)
    # Each provider has two open valences until the three new bonds close.
    for graph, open_sites in zip(graphs, (set(arguments[:2]), set(arguments[2:4]), set(arguments[4:]))):
        for node, data in graph.nodes(data=True):
            assert data['index'] == node
            assert sum(graph.edges[node, n]['bond_order'] for n in graph[node]) == {
                'C': 4, 'H': 1, 'O': 2,
            }[data['element']] - (node in open_sites)
    formulas = {'H': Counter(C=9, H=10, O=2), 'G': Counter(C=10, H=12, O=3),
                'S': Counter(C=11, H=14, O=4)}
    expected_formula = sum((formulas[kind] for kind in kinds), Counter()) - Counter(H=4)
    assert sum((Counter(d['element'] for _, d in g.nodes(data=True)) for g in graphs), Counter()) == expected_formula


def test_reverse_topology_is_coordinate_independent(tmp_path):
    builder = builder_for(tmp_path, ['S', ['H', 'G']], [REVERSE])
    graphs, arguments = templates(builder, ('S', 'H', 'G'))
    for graph in graphs:
        for _, data in graph.nodes(data=True):
            for key in ('x', 'y', 'z'):
                del data[key]
    logic.edit_dibenzodioxocin_4_O_beta_5_5_topology(*graphs, *arguments)
    assert graphs[0].edges[arguments[0], arguments[1]]['bond_order'] == 1


@pytest.mark.parametrize('kinds', list(product('HGS', 'HG', 'HG')))
def test_reverse_dispatch_preserves_inputs(tmp_path, kinds):
    builder = builder_for(tmp_path, [kinds[0], list(kinds[1:])], [REVERSE])
    graphs, _ = templates(builder, kinds)
    originals = [graph.copy() for graph in graphs]
    product = builder._connect_monomers(graphs[0], REVERSE, tuple(graphs[1:]), chain_monomer_id=0)
    assert nx.is_connected(product)
    for graph, original in zip(graphs, originals):
        assert nx.utils.graphs_equal(graph, original)


def assert_relaxed_product(graph):
    """Check every retained atom and bond, with bond lengths in angstroms."""
    for node, data in graph.nodes(data=True):
        assert data['index'] == node
        assert data['degree'] == graph.degree(node)
        assert sum(graph.edges[node, n]['bond_order'] for n in graph[node]) == {
            'C': 4, 'H': 1, 'O': 2,
        }[data['element']]
    for left, right, data in graph.edges(data=True):
        length = np.linalg.norm(logic._coordinates(graph, left) - logic._coordinates(graph, right))
        if 'H' in {graph.nodes[left]['element'], graph.nodes[right]['element']}:
            assert 0.85 < length < 1.2
        elif data['bond_order'] == 2:
            assert 1.1 < length < 1.5
        else:
            assert 1.25 < length < 1.75
    assert graph.graph['uff_optimization']['converged']


@pytest.mark.parametrize('kinds', list(product('HGS', 'HG', 'HG')))
def test_reverse_trimer_formula_ring_and_relaxed_geometry(tmp_path, kinds):
    graph = builder_for(tmp_path, [kinds[0], list(kinds[1:])], [REVERSE]).run()
    find = logic._find_attachment_atom
    ring = [find(graph, 'C_a', 0), find(graph, 'C_b', 0), find(graph, 'O_4', 1),
            find(graph, 'C_4', 1), find(graph, 'C_5', 1), find(graph, 'C_5', 2),
            find(graph, 'C_4', 2), find(graph, 'O_4', 2)]
    assert nx.is_isomorphic(graph.subgraph(ring), nx.cycle_graph(8))
    formulas = {'H': Counter(C=9, H=10, O=2), 'G': Counter(C=10, H=12, O=3),
                'S': Counter(C=11, H=14, O=4)}
    expected = sum((formulas[kind] for kind in kinds), Counter()) - Counter(H=4)
    assert Counter(d['element'] for _, d in graph.nodes(data=True)) == expected
    assert sum(d.get('linkage') == FORWARD for _, _, d in graph.edges(data=True)) == 3
    assert_relaxed_product(graph)


@pytest.mark.parametrize('preceding,rotation_vector', [
    (None, [0.7, -1.2, 2]), ('4-O-beta', [np.pi, 0, 0]),
    ('biphenyl-ether-5-O-4', [-0.5, 1.1, 0.3]),
])
def test_reverse_seed_protocol_and_lowest_energy_candidate(tmp_path, monkeypatch, preceding, rotation_vector):
    """Check the requested coordinates before the builder relaxes the seed."""
    builder = builder_for(tmp_path, ['G', 'G'] if preceding else ['G'],
                          [preceding] if preceding else [])
    chain = builder.run() if preceding else builder.load_monomer('G')
    chain_id = 1 if preceding else 0
    first_id, second_id = chain_id + 1, chain_id + 2
    first = builder.load_monomer('H', monomer_id=first_id, start_index=max(chain) + 1)
    second = builder.load_monomer('G', monomer_id=second_id, start_index=max(first) + 1)
    # Rotate all inputs independently, as reachable from earlier placements.
    for graph, vector in ((chain, rotation_vector), (first, [0.3, -0.8, 1.5]), (second, [-1.1, 0.2, 0.4])):
        logic.rotate_nodes(graph, list(graph), logic.Rotation.from_rotvec(vector), np.zeros(3))
    originals = [graph.copy() for graph in (chain, first, second)]
    find = logic._find_attachment_atom
    c1, ca, cb = [find(chain, label, chain_id) for label in ('C_1', 'C_a', 'C_b')]
    a5, ao4, a4, a3, ah5 = [find(first, label, first_id) for label in ('C_5', 'O_4', 'C_4', 'C_3', 'H_5')]
    b5, bo4, bh5 = [find(second, label, second_id) for label in ('C_5', 'O_4', 'H_5')]
    tail = logic.branch_nodes(chain, c1, ca)
    trials = []
    optimize = logic.globalHelpers.optimize_structure

    def observe_product(graph, *, max_iterations):
        assert nx.is_connected(graph)
        for node, data in graph.nodes(data=True):
            assert data['degree'] == graph.degree(node)
            assert sum(graph.edges[node, n]['bond_order'] for n in graph[node]) == {
                'C': 4, 'H': 1, 'O': 2,
            }[data['element']]
        relaxed = optimize(graph, max_iterations=max_iterations)
        trials.append((graph.copy(), relaxed.graph['uff_optimization']['final_energy']))
        return relaxed

    monkeypatch.setattr(logic.globalHelpers, 'optimize_structure', observe_product)
    logic.place_dibenzodioxocin_4_O_beta_5_5(chain, first, second, ca, cb, a5, ao4, b5, bo4)
    assert len(trials) == 10
    winner = min(trials, key=lambda trial: trial[1])[0]
    for graph in (chain, first, second):
        for node in set(graph).intersection(winner):
            np.testing.assert_allclose(logic._coordinates(graph, node), logic._coordinates(winner, node), atol=1e-10)
    # Existing ring and upstream atoms remain exactly unchanged.
    for node in set(chain) - tail:
        np.testing.assert_array_equal(logic._coordinates(chain, node), logic._coordinates(originals[0], node))
    normal = logic.ring_normal(chain, chain_id)
    origin = logic._coordinates(chain, c1)
    plane_normal = logic.unit_vector(np.cross(logic._coordinates(chain, find(chain, 'C_6', chain_id)) - origin, normal))
    for ring_label, tail_label in zip(('C_2', 'C_3', 'C_4'), ('C_a', 'C_b', 'C_g')):
        position = logic._coordinates(chain, find(chain, ring_label, chain_id))
        target = position - 2 * np.dot(position - origin, plane_normal) * plane_normal
        np.testing.assert_allclose(logic._coordinates(chain, find(chain, tail_label, chain_id)), target, atol=1e-10)
    along = logic.unit_vector(origin - logic._coordinates(chain, ca))
    a_direction = logic.unit_vector(logic._coordinates(first, ao4) - logic._coordinates(first, a4))
    np.testing.assert_allclose(a_direction, along, atol=1e-10)
    assert np.dot(logic.unit_vector(logic._coordinates(first, a3) - logic._coordinates(first, a4)),
                  logic.unit_vector(logic._coordinates(chain, cb) - logic._coordinates(chain, ca))) > 0.99
    bond_length = logic.dictionaries.dictBondDistances()[('C-O', 'ether')]
    np.testing.assert_allclose(logic._coordinates(first, ao4),
                               logic._coordinates(chain, cb) - bond_length * along, atol=1e-10)
    np.testing.assert_allclose(logic._coordinates(second, b5), logic._coordinates(first, ah5), atol=1e-10)
    for graph, identity in ((first, first_id), (second, second_id)):
        assert abs(np.dot(normal, logic.ring_normal(graph, identity))) > 0.999
    # B's selected in-plane turn must be one of the tested 20-degree steps.
    toward_a = logic.unit_vector(logic._coordinates(first, a5) - logic._coordinates(first, ah5))
    b_outward = logic.unit_vector(logic._coordinates(second, bh5) - logic._coordinates(second, b5))
    along_a = toward_a - np.dot(toward_a, normal) * normal
    along_b = b_outward - np.dot(b_outward, normal) * normal
    angle = np.degrees(np.arctan2(np.dot(normal, np.cross(along_a, along_b)), np.dot(along_a, along_b)))
    assert min(abs(angle - step) for step in range(-40, 41, 20)) < 0.1
    # Both incoming units move rigidly; no topology is committed by placement.
    for graph, original in zip((first, second), originals[1:]):
        before = np.array([logic._coordinates(original, n) for n in graph])
        after = np.array([logic._coordinates(graph, n) for n in graph])
        np.testing.assert_allclose(np.linalg.norm(before[:, None] - before, axis=2),
                                   np.linalg.norm(after[:, None] - after, axis=2), atol=1e-10)
    for graph, original in zip((chain, first, second), originals):
        assert set(graph) == set(original)
        assert dict(graph.edges) == dict(original.edges)


@pytest.mark.parametrize('choice,reason', [
    ('G', 'two incoming'), (['G'], 'two incoming'), (['G', 'G', 'G'], 'two incoming'),
    (['S', 'G'], 'H/G.*C5'), (['G', 'S'], 'H/G.*C5'), (['G', 'X'], 'Unsupported monomer'),
])
def test_reverse_recipe_rejects_invalid_incoming_pairs(tmp_path, choice, reason):
    with pytest.raises(ValueError, match=reason):
        builder_for(tmp_path, ['S', choice], [REVERSE]).validate_recipe()


@pytest.mark.parametrize('preceding', ['beta-O-4', 'phenylcoumaran-beta-5', 'resinol-beta-beta', DIOL])
def test_reverse_rejects_consumed_beta_at_validation_and_connector(tmp_path, preceding):
    with pytest.raises(ValueError, match='beta position.*occupied'):
        builder_for(tmp_path, ['G', 'G', ['H', 'G']], [preceding, REVERSE]).validate_recipe()
    builder = builder_for(tmp_path, ['G', 'G'], [preceding])
    chain = builder.run()
    first = builder.load_monomer('H', monomer_id=2, start_index=max(chain) + 1)
    second = builder.load_monomer('G', monomer_id=3, start_index=max(first) + 1)
    originals = [graph.copy() for graph in (chain, first, second)]
    with pytest.raises(ValueError, match='unconsumed.*double bond'):
        logic.connect_dibenzodioxocin_4_O_beta_5_5(chain, first, second, 1)
    for graph, original in zip((chain, first, second), originals):
        assert nx.utils.graphs_equal(graph, original)


@pytest.mark.parametrize('monomers,linkers,reason', [
    (['G', ['H', 'S'], ['H', 'G']], [FORWARD, REVERSE], 'beta position.*occupied'),
    (['G', 'G', 'G', ['H', 'G']], ['beta-O-4', 'spirodienone-beta-1', REVERSE], 'beta position.*occupied'),
    (['G', 'G', ['H', 'G']], ['1,2-diarylpropane-1,3-diol-1-beta', REVERSE], 'side chain.*removed'),
])
def test_reverse_rejects_other_unavailable_bridge_roles(tmp_path, monomers, linkers, reason):
    with pytest.raises(ValueError, match=reason):
        builder_for(tmp_path, monomers, linkers).validate_recipe()


@pytest.mark.parametrize('preceding', ['4-O-beta', 'biphenyl-ether-5-O-4',
                                     'biphenyl-ether-4-O-5', 'phenylcoumaran-5-beta'])
def test_reverse_accepts_free_beta_after_reachable_growth(tmp_path, preceding):
    builder = builder_for(tmp_path, ['G', 'G', ['H', 'G']], [preceding, REVERSE])
    graph = builder.run()
    assert nx.is_connected(graph)
    assert {d['monomer_id'] for _, d in graph.nodes(data=True)} == {0, 1, 2, 3}
    assert_relaxed_product(graph)


@pytest.mark.parametrize('following', ['beta-O-4', 'phenylcoumaran-beta-5',
                                     'biphenyl-ether-5-O-4', 'biphenyl-ether-4-O-5', FORWARD])
def test_reverse_new_head_rejects_consumed_c5_o4(tmp_path, following):
    last = ['G', 'S'] if following == FORWARD else 'G'
    with pytest.raises(ValueError, match='already occupied'):
        builder_for(tmp_path, ['S', ['H', 'G'], last], [REVERSE, following]).validate_recipe()


@pytest.mark.parametrize('following', ['4-O-beta', 'resinol-beta-beta', 'phenylcoumaran-5-beta',
                                     DIOL, '1,2-diarylpropane-1,3-diol-1-beta', REVERSE])
def test_reverse_new_head_accepts_available_tail_sites(tmp_path, following):
    last = ['H', 'G'] if following == REVERSE else 'G'
    builder_for(tmp_path, ['S', ['H', 'G'], last], [REVERSE, following]).validate_recipe()


def test_reverse_new_head_accepts_paired_reverse_spirodienone(tmp_path):
    builder_for(tmp_path, ['S', ['H', 'G'], 'H', 'G'],
                [REVERSE, 'spirodienone-1-beta', '4-O-beta']).validate_recipe()


@pytest.mark.parametrize('following', ['4-O-beta', DIOL])
def test_reverse_grows_from_new_head_b(tmp_path, following):
    """The actual reverse placement must retain the motif when extending B."""
    graph = builder_for(tmp_path, ['S', ['H', 'G'], 'G'], [REVERSE, following]).run()
    find = logic._find_attachment_atom
    assert nx.is_connected(graph)
    assert {d['monomer_id'] for _, d in graph.nodes(data=True)} == {0, 1, 2, 3}
    for left, right in ((find(graph, 'C_b', 0), find(graph, 'O_4', 1)),
                        (find(graph, 'C_5', 1), find(graph, 'C_5', 2)),
                        (find(graph, 'C_a', 0), find(graph, 'O_4', 2))):
        assert graph.edges[left, right] == {'bond_order': 1, 'linkage': FORWARD}
    ring = [find(graph, 'C_a', 0), find(graph, 'C_b', 0), find(graph, 'O_4', 1),
            find(graph, 'C_4', 1), find(graph, 'C_5', 1), find(graph, 'C_5', 2),
            find(graph, 'C_4', 2), find(graph, 'O_4', 2)]
    assert nx.is_isomorphic(graph.subgraph(ring), nx.cycle_graph(8))
    if following == '4-O-beta':
        assert graph.has_edge(find(graph, 'C_b', 2), find(graph, 'O_4', 3))
    else:
        assert graph.has_edge(find(graph, 'C_1', 2), find(graph, 'C_b', 3))
    for node, data in graph.nodes(data=True):
        assert data['index'] == node
        assert data['degree'] == graph.degree(node)
        assert sum(graph.edges[node, n]['bond_order'] for n in graph[node]) == {
            'C': 4, 'H': 1, 'O': 2,
        }[data['element']]
    assert_relaxed_product(graph)


def test_reverse_cli_writes_trimer(tmp_path, monkeypatch):
    from MakroLyzer import MakroLyzer

    builder_for(tmp_path, ['S', ['H', 'G']], [REVERSE])
    output = tmp_path / 'reverse-dibenzodioxocin.xyz'
    monkeypatch.setattr('sys.argv', ['MakroLyzer', '-buildLignin', str(tmp_path / 'reverse-dibenzodioxocin.json'),
                                   '--lignin-file', str(output)])
    MakroLyzer.main()
    rows = output.read_text().splitlines()
    # S/H/G minus four phenolic/C5 hydrogens: C30H32O9.
    assert int(rows[0]) == 71
    assert len(rows[2:]) == 71
