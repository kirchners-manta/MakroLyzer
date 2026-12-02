"""Exercise direct acyclic beta-1 construction through reachable recipes."""

import json
from collections import Counter
from itertools import product

import networkx as nx
import numpy as np
import pytest

from MakroLyzer.builder_modules.ligninConnectionLogic import diarylpropane_diol_beta_1 as logic
from MakroLyzer.builder_modules.ligninBuilder import LigninBuilder
from MakroLyzer.builder_modules.ligninHelpers import clash_score


DIOL = '1,2-diarylpropane-1,3-diol-beta-1'
REVERSE = '1,2-diarylpropane-1,3-diol-1-beta'


def builder_for(tmp_path, monomers, linkers):
    """Return a builder using the same JSON contract as the CLI."""
    recipe = tmp_path / 'diol.json'
    recipe.write_text(json.dumps({'monomer': monomers, 'linker': linkers}))
    return LigninBuilder(recipe)


@pytest.mark.parametrize('linker', [DIOL, REVERSE])
@pytest.mark.parametrize('kinds', list(product('HGS', repeat=2)))
def test_diol_formula_connectivity_and_relaxed_geometry(tmp_path, kinds, linker):
    graph = builder_for(tmp_path, list(kinds), [linker]).run()
    ring_id, beta_id = (0, 1) if linker == DIOL else (1, 0)
    atom = lambda label, identity: logic._find_attachment_atom(graph, label, identity)
    # The ring provider loses its C3H5O tail; the beta provider gains OH
    # on alpha. Ring substitution preserves aromaticity in both directions.
    formulas = {'H': Counter(C=9, H=10, O=2), 'G': Counter(C=10, H=12, O=3),
                'S': Counter(C=11, H=14, O=4)}
    expected = formulas[kinds[0]] + formulas[kinds[1]] - Counter(C=3, H=4)
    assert Counter(data['element'] for _, data in graph.nodes(data=True)) == expected
    assert nx.is_connected(graph)
    assert set(graph[atom('C_1', ring_id)]) == {atom('C_2', ring_id), atom('C_6', ring_id), atom('C_b', beta_id)}
    assert set(graph[atom('O_a', beta_id)]) == {atom('C_a', beta_id), atom('H_Oa', beta_id)}
    assert graph.edges[atom('C_a', beta_id), atom('C_b', beta_id)]['bond_order'] == 1
    for node, data in graph.nodes(data=True):
        assert data['index'] == node
        assert data['degree'] == graph.degree(node)
        assert sum(graph.edges[node, other]['bond_order'] for other in graph[node]) == {
            'C': 4, 'O': 2, 'H': 1,
        }[data['element']]
    for left, right, data in graph.edges(data=True):
        length = np.linalg.norm(logic._coordinates(graph, left) - logic._coordinates(graph, right))
        if 'H' in {graph.nodes[left]['element'], graph.nodes[right]['element']}:
            assert 0.85 < length < 1.2
        elif data['bond_order'] == 2:
            assert 1.1 < length < 1.5
        else:
            assert 1.25 < length < 1.75


def test_placement_follows_requested_vectors_without_changing_chain(tmp_path):
    builder = builder_for(tmp_path, ['G', 'S'], [DIOL])
    chain = builder.load_monomer('G')
    incoming = builder.load_monomer('S', monomer_id=1, start_index=max(chain) + 1)
    original = chain.copy()
    find = logic._find_attachment_atom
    c1 = find(chain, 'C_1', 0)
    beta = find(incoming, 'C_b', 1)
    gamma = find(incoming, 'C_g', 1)
    # Give the incoming template an arbitrary orientation, as after a
    # previous placement; the normal alignment must not assume XYZ axes.
    logic.rotate_nodes(incoming, list(incoming), logic.Rotation.from_euler('xyz', [40, 70, 15], degrees=True),
                       logic.ring_center(incoming, 1))
    gamma_branch = logic.branch_nodes(incoming, beta, gamma)
    lengths = {node: np.linalg.norm(logic._coordinates(incoming, node)
                                   - logic._coordinates(incoming, gamma)) for node in gamma_branch}
    logic.place_diarylpropane_diol_beta_1(chain, incoming, c1, beta)
    assert nx.utils.graphs_equal(chain, original)
    np.testing.assert_allclose(logic.ring_normal(chain, 0), logic.ring_normal(incoming, 1), atol=1e-10)
    np.testing.assert_allclose(logic._coordinates(incoming, beta),
                               logic._coordinates(chain, find(chain, 'C_a', 0)), atol=1e-10)
    np.testing.assert_allclose(
        logic.unit_vector(logic._coordinates(incoming, gamma) - logic._coordinates(incoming, beta)),
        logic.unit_vector(logic._coordinates(incoming, find(incoming, 'C_a', 1))
                          - logic._coordinates(incoming, find(incoming, 'C_1', 1))), atol=1e-10,
    )
    for node, length in lengths.items():
        assert np.linalg.norm(logic._coordinates(incoming, node)
                              - logic._coordinates(incoming, gamma)) == pytest.approx(length)


def test_diol_beta_ether_relaxes_close_initial_contacts(tmp_path):
    """Check that UFF resolves the warned contacts when growing a G/G/G diol."""
    builder = builder_for(tmp_path, ['G'] * 3, [DIOL, 'beta-O-4'])
    # This recipe starts with a close H--H contact before UFF relaxation.
    # Expect the specific placement warning, while keeping other warnings visible.
    with pytest.warns(RuntimeWarning, match='^All beta-O-4 placements have close nonbonded contacts;'):
        graph = builder.run()
    assert nx.is_connected(graph)
    assert {data['monomer_id'] for _, data in graph.nodes(data=True)} == {0, 1, 2}
    assert graph.graph['uff_optimization']['converged']

    # Check the final incoming-unit/chain contacts with the placement criterion.
    # Exempt only atoms within three bonds (1-2, 1-3 and 1-4 pairs).
    incoming = {node for node, data in graph.nodes(data=True) if data['monomer_id'] == 2}
    chain = set(graph) - incoming
    excluded = {
        (left, right)
        for left in chain
        for right in nx.single_source_shortest_path_length(graph, left, cutoff=3)
        if right in incoming
    }
    assert clash_score(graph.subgraph(chain), graph.subgraph(incoming), excluded) == 0


@pytest.mark.parametrize('linkers', [[DIOL, 'phenylcoumaran-beta-5'],
                                   ['4-O-beta', DIOL], ['4-O-beta', DIOL, 'beta-O-4']])
def test_diol_preserves_previous_units_and_allows_ring_growth(tmp_path, linkers):
    graph = builder_for(tmp_path, ['G'] * (len(linkers) + 1), linkers).run()
    assert nx.is_connected(graph)
    assert {data['monomer_id'] for _, data in graph.nodes(data=True)} == set(range(len(linkers) + 1))


@pytest.mark.parametrize('preceding', ['beta-O-4', 'phenylcoumaran-beta-5', 'resinol-beta-beta', DIOL])
def test_recipe_rejects_removing_attached_units(tmp_path, preceding):
    builder = builder_for(tmp_path, ['G'] * 3, [preceding, DIOL])
    with pytest.raises(ValueError, match='tail removal'):
        builder.validate_recipe()


@pytest.mark.parametrize('following', ['4-O-beta', 'resinol-beta-beta'])
def test_recipe_rejects_reusing_diol_beta(tmp_path, following):
    with pytest.raises(ValueError, match='beta position'):
        builder_for(tmp_path, ['G'] * 3, [DIOL, following]).validate_recipe()


def test_connector_rejects_tail_loss_without_modifying_inputs(tmp_path):
    builder = builder_for(tmp_path, ['G', 'H'], ['beta-O-4'])
    chain = builder.run()
    incoming = builder.load_monomer('S', monomer_id=2, start_index=max(chain) + 1)
    originals = chain.copy(), incoming.copy()
    with pytest.raises(ValueError, match='other lignin units'):
        logic.connect_diarylpropane_diol_beta_1(chain, incoming, 1)
    assert nx.utils.graphs_equal(chain, originals[0])
    assert nx.utils.graphs_equal(incoming, originals[1])


def test_connector_preserves_inputs_and_retained_ring_attributes(tmp_path):
    builder = builder_for(tmp_path, ['G', 'H'], ['4-O-beta'])
    chain = builder.run()
    incoming = builder.load_monomer('S', monomer_id=2, start_index=max(chain) + 1)
    originals = chain.copy(), incoming.copy()
    c1 = logic._find_attachment_atom(chain, 'C_1', 1)
    alpha = logic._find_attachment_atom(chain, 'C_a', 1)
    tail = logic.branch_nodes(chain, c1, alpha)
    graph = logic.connect_diarylpropane_diol_beta_1(chain, incoming, 1)
    assert nx.utils.graphs_equal(chain, originals[0])
    assert nx.utils.graphs_equal(incoming, originals[1])
    assert not set(graph).intersection(tail)
    for node in set(chain) - tail:
        # Connectivity-derived degree is refreshed; identities and coordinates
        # stay intact until the caller performs its normal UFF optimization.
        assert {key: value for key, value in graph.nodes[node].items() if key != 'degree'} == {
            key: value for key, value in chain.nodes[node].items() if key != 'degree'
        }


def test_diol_cli_writes_retained_product(tmp_path, monkeypatch):
    from MakroLyzer import MakroLyzer

    builder_for(tmp_path, ['G', 'G'], [DIOL])
    output = tmp_path / 'diol.xyz'
    monkeypatch.setattr('sys.argv', ['MakroLyzer', '-buildLignin', str(tmp_path / 'diol.json'),
                                   '--lignin-file', str(output)])
    MakroLyzer.main()
    rows = output.read_text().splitlines()
    # G/G retained diol is C17H20O6, rather than two complete C9 units.
    assert int(rows[0]) == 43
    assert len(rows[2:]) == 43


@pytest.mark.parametrize('kinds', list(product('HGS', repeat=2)))
def test_reverse_topology_removes_incoming_tail_and_adds_chain_alpha_oh(tmp_path, kinds):
    """Check chemistry on real templates without substituting placement logic."""
    builder = builder_for(tmp_path, list(kinds), [REVERSE])
    builder.validate_recipe()
    chain = builder.load_monomer(kinds[0])
    incoming = builder.load_monomer(kinds[1], monomer_id=1, start_index=max(chain) + 1)
    originals = chain.copy(), incoming.copy()
    find = logic._find_attachment_atom
    beta, alpha = find(chain, 'C_b', 0), find(chain, 'C_a', 0)
    c1 = find(incoming, 'C_1', 1)
    tail = logic.branch_nodes(incoming, c1, find(incoming, 'C_a', 1))
    assert Counter(incoming.nodes[node]['element'] for node in tail) == Counter(C=3, H=5, O=1)
    logic.edit_diarylpropane_diol_1_beta_topology(chain, incoming, beta, c1)

    expected_ring = originals[1].copy()
    expected_ring.remove_nodes_from(tail)
    for node, degree in expected_ring.degree():
        expected_ring.nodes[node]['degree'] = degree
    assert nx.utils.graphs_equal(incoming, expected_ring)
    oxygen, hydrogen = find(chain, 'O_a', 0), find(chain, 'H_Oa', 0)
    assert set(chain) - set(originals[0]) == {oxygen, hydrogen}
    assert {oxygen, hydrogen}.isdisjoint(originals[1])
    assert min(oxygen, hydrogen) > max(max(originals[0]), max(originals[1]))
    assert set(chain[oxygen]) == {alpha, hydrogen}
    assert chain.edges[alpha, beta]['bond_order'] == 1
    for left, right, data in originals[0].edges(data=True):
        assert chain.edges[left, right] == (dict(data, bond_order=1)
                                          if {left, right} == {alpha, beta} else data)
    for node in originals[0]:
        assert {k: v for k, v in chain.nodes[node].items() if k != 'degree'} == {
            k: v for k, v in originals[0].nodes[node].items() if k != 'degree'
        }
    normal = logic.ring_normal(chain, 0)
    lengths = logic.dictionaries.dictBondDistances()
    np.testing.assert_allclose(logic._coordinates(chain, oxygen),
                               logic._coordinates(chain, alpha) + lengths[('C-O', 'alcohol')] * normal)
    np.testing.assert_allclose(logic._coordinates(chain, hydrogen),
                               logic._coordinates(chain, oxygen) + lengths[('O-H', 'alcohol')] * normal)
    # Each attachment atom is one valence short until the connector adds
    # Cb--C1; all other atoms already have their complete product valence.
    for graph, attachment in ((chain, beta), (incoming, c1)):
        for node, data in graph.nodes(data=True):
            assert data['degree'] == graph.degree(node)
            assert data['index'] == node
            assert sum(graph.edges[node, other]['bond_order'] for other in graph[node]) == {
                'C': 4, 'O': 2, 'H': 1,
            }[data['element']] - (node == attachment)


@pytest.mark.parametrize('kinds', list(product('HGS', repeat=2)))
def test_reverse_dispatch_preserves_inputs(tmp_path, kinds):
    builder = builder_for(tmp_path, list(kinds), [REVERSE])
    chain = builder.load_monomer(kinds[0])
    incoming = builder.load_monomer(kinds[1], monomer_id=1, start_index=max(chain) + 1)
    originals = chain.copy(), incoming.copy()
    graph = builder._connect_monomers(chain, REVERSE, incoming, chain_monomer_id=0)
    beta = logic._find_attachment_atom(graph, 'C_b', 0)
    c1 = logic._find_attachment_atom(graph, 'C_1', 1)
    assert graph.edges[beta, c1]['linkage'] == DIOL
    assert nx.utils.graphs_equal(chain, originals[0])
    assert nx.utils.graphs_equal(incoming, originals[1])


@pytest.mark.parametrize('preceding,rotation_vector', [
    (None, [0, 0, 0]), ('4-O-beta', [np.pi, 0, 0]),
    ('biphenyl-ether-5-O-4', [0.7, -1.2, 2]),
    ('biphenyl-ether-4-O-5', [-0.5, 1.1, 0.3]),
    ('phenylcoumaran-5-beta', [0.2, -0.8, 1.5]),
])
def test_reverse_placement_follows_docstring_and_fixes_upstream_atoms(tmp_path, preceding, rotation_vector):
    """Check placement before UFF on templates and reachable grown chains."""
    builder = builder_for(tmp_path, ['G', 'G'] if preceding else ['G'],
                          [preceding] if preceding else [])
    chain = builder.run() if preceding else builder.load_monomer('G')
    chain_id = 1 if preceding else 0
    incoming_id = chain_id + 1
    incoming = builder.load_monomer('S', monomer_id=incoming_id, start_index=max(chain) + 1)
    logic.rotate_nodes(incoming, list(incoming), logic.Rotation.from_rotvec(rotation_vector),
                       logic.ring_center(incoming, incoming_id))
    find = logic._find_attachment_atom
    beta, alpha = find(chain, 'C_b', chain_id), find(chain, 'C_a', chain_id)
    gamma, c1 = find(chain, 'C_g', chain_id), find(chain, 'C_1', chain_id)
    incoming_c1, incoming_alpha = find(incoming, 'C_1', incoming_id), find(incoming, 'C_a', incoming_id)
    gamma_group = logic.branch_nodes(chain, beta, gamma)
    originals = chain.copy(), incoming.copy()
    logic.place_diarylpropane_diol_1_beta(chain, incoming, beta, incoming_c1)

    np.testing.assert_allclose(logic.ring_normal(chain, chain_id),
                               logic.ring_normal(incoming, incoming_id), atol=1e-10)
    np.testing.assert_allclose(logic.unit_vector(logic._coordinates(chain, gamma) - logic._coordinates(chain, beta)),
                               logic.unit_vector(logic._coordinates(chain, alpha) - logic._coordinates(chain, c1)),
                               atol=1e-10)
    np.testing.assert_allclose(logic._coordinates(incoming, incoming_alpha),
                               logic._coordinates(chain, beta), atol=1e-10)
    normal = logic.ring_normal(chain, chain_id)
    # Ring-normal alignment leaves an in-plane angle free; the two
    # projected C1->Ca directions must point away from one another.
    directions = []
    for graph, left, right in ((chain, c1, alpha), (incoming, incoming_c1, incoming_alpha)):
        vector = logic._coordinates(graph, right) - logic._coordinates(graph, left)
        directions.append(logic.unit_vector(vector - np.dot(vector, normal) * normal))
    np.testing.assert_allclose(directions[0], -directions[1], atol=1e-10)
    for node in set(chain) - gamma_group:
        np.testing.assert_array_equal(logic._coordinates(chain, node), logic._coordinates(originals[0], node))
    # Gamma and its substituents rotate rigidly about beta; the incoming
    # monomer moves rigidly as a whole. Neither operation changes bonds.
    for graph, original, nodes in ((chain, originals[0], [beta, *gamma_group]),
                                    (incoming, originals[1], list(incoming))):
        before = np.array([logic._coordinates(original, node) for node in nodes])
        after = np.array([logic._coordinates(graph, node) for node in nodes])
        np.testing.assert_allclose(np.linalg.norm(before[:, None] - before, axis=2),
                                   np.linalg.norm(after[:, None] - after, axis=2), atol=1e-10)
        assert dict(graph.edges) == dict(original.edges)
        assert set(graph) == set(original)
        for node in graph:
            assert {k: v for k, v in graph.nodes[node].items() if k not in ('x', 'y', 'z')} == {
                k: v for k, v in original.nodes[node].items() if k not in ('x', 'y', 'z')
            }


@pytest.mark.parametrize('preceding', ['4-O-beta', 'biphenyl-ether-5-O-4',
                                     'biphenyl-ether-4-O-5', 'phenylcoumaran-5-beta'])
def test_reverse_can_follow_a_free_beta_site(tmp_path, preceding):
    """Grow a real precursor and retain every unit during reverse coupling."""
    builder = builder_for(tmp_path, ['G'] * 3, [preceding, REVERSE])
    builder.validate_recipe()
    graph = builder.run()
    assert nx.is_connected(graph)
    assert {data['monomer_id'] for _, data in graph.nodes(data=True)} == {0, 1, 2}


@pytest.mark.parametrize('preceding', ['beta-O-4', 'phenylcoumaran-beta-5',
                                     'resinol-beta-beta', DIOL,
                                     'dibenzodioxocin-5-5/4-O-beta'])
def test_reverse_recipe_rejects_consumed_chain_beta(tmp_path, preceding):
    middle = ['G', 'G'] if preceding.startswith('dibenzodioxocin') else 'G'
    with pytest.raises(ValueError, match='beta position.*occupied'):
        builder_for(tmp_path, ['G', middle, 'G'], [preceding, REVERSE]).validate_recipe()


def test_reverse_recipe_rejects_spirodienone_beta(tmp_path):
    with pytest.raises(ValueError, match='beta position.*occupied'):
        builder_for(tmp_path, ['G'] * 4, ['beta-O-4', 'spirodienone-beta-1', REVERSE]).validate_recipe()


@pytest.mark.parametrize('following', ['4-O-beta', 'resinol-beta-beta', 'phenylcoumaran-5-beta', REVERSE])
def test_reverse_recipe_rejects_using_removed_incoming_tail(tmp_path, following):
    with pytest.raises(ValueError, match='side chain.*removed'):
        builder_for(tmp_path, ['G'] * 3, [REVERSE, following]).validate_recipe()


def test_reverse_recipe_rejects_forward_diol_without_tail(tmp_path):
    with pytest.raises(ValueError, match='tail removal'):
        builder_for(tmp_path, ['G'] * 3, [REVERSE, DIOL]).validate_recipe()


@pytest.mark.parametrize('following', ['beta-O-4', 'phenylcoumaran-beta-5',
                                     'biphenyl-ether-5-O-4', 'biphenyl-ether-4-O-5',
                                     'dibenzodioxocin-5-5/4-O-beta'])
def test_reverse_allows_growth_at_remaining_ring_sites(tmp_path, following):
    last = ['G', 'G'] if following.startswith('dibenzodioxocin') else 'G'
    graph = builder_for(tmp_path, ['G', 'G', last], [REVERSE, following]).run()
    assert nx.is_connected(graph)
    count = 4 if isinstance(last, list) else 3
    assert {data['monomer_id'] for _, data in graph.nodes(data=True)} == set(range(count))
    for node, data in graph.nodes(data=True):
        assert data['degree'] == graph.degree(node)
        assert sum(graph.edges[node, other]['bond_order'] for other in graph[node]) == {
            'C': 4, 'O': 2, 'H': 1,
        }[data['element']]


@pytest.mark.parametrize('preceding', ['beta-O-4', 'phenylcoumaran-beta-5', 'resinol-beta-beta', DIOL])
def test_reverse_connector_rejects_occupied_beta_without_edits(tmp_path, preceding):
    builder = builder_for(tmp_path, ['G', 'G'], [preceding])
    chain = builder.run()
    incoming = builder.load_monomer('S', monomer_id=2, start_index=max(chain) + 1)
    originals = chain.copy(), incoming.copy()
    with pytest.raises(ValueError, match='unconsumed.*double bond'):
        logic.connect_diarylpropane_diol_1_beta(chain, incoming, 1)
    assert nx.utils.graphs_equal(chain, originals[0])
    assert nx.utils.graphs_equal(incoming, originals[1])


def test_reverse_cli_writes_retained_product(tmp_path, monkeypatch):
    """Build the retained G/S diol through the normal CLI workflow."""
    from MakroLyzer import MakroLyzer

    builder_for(tmp_path, ['G', 'S'], [REVERSE])
    output = tmp_path / 'reverse-diol.xyz'
    monkeypatch.setattr('sys.argv', ['MakroLyzer', '-buildLignin', str(tmp_path / 'diol.json'),
                                   '--lignin-file', str(output)])
    MakroLyzer.main()
    rows = output.read_text().splitlines()
    # G/S loses incoming C3H5O and gains OH: C18H22O7.
    assert int(rows[0]) == 47
    assert len(rows[2:]) == 47
