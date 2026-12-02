"""Check directional diaryl ether products, placement and recipe workflows."""

import json
from collections import Counter
from itertools import product

import networkx as nx
import numpy as np
import pytest

from MakroLyzer.builder_modules.ligninConnectionLogic import biphenyl_ether_5_O_4 as logic
from MakroLyzer.builder_modules.ligninBuilder import LigninBuilder


def builder_for(tmp_path, monomers, linkers):
    """Write an ordinary JSON recipe and return its builder."""
    recipe = tmp_path / 'ether.json'
    recipe.write_text(json.dumps({'monomer': monomers, 'linker': linkers}))
    return LigninBuilder(recipe)


@pytest.mark.parametrize('linker,chain_kind,incoming_kind',
                         [('biphenyl-ether-5-O-4', a, b) for a, b in product('HGS', 'HG')]
                         + [('biphenyl-ether-4-O-5', a, b) for a, b in product('HG', 'HGS')])
def test_dimer_chemistry_and_relaxed_geometry(tmp_path, linker, chain_kind, incoming_kind):
    graph = builder_for(tmp_path, [chain_kind, incoming_kind], [linker]).run()
    phenol_id, aryl_id = (0, 1) if linker == 'biphenyl-ether-5-O-4' else (1, 0)
    atom = lambda label, identity: logic._find_attachment_atom(graph, label, identity)
    # Direct substitution retains the existing phenolic oxygen and both
    # monolignol side chains; coupling removes only phenolic H and C5-H.
    formulas = {'H': Counter(C=9, H=10, O=2), 'G': Counter(C=10, H=12, O=3),
                'S': Counter(C=11, H=14, O=4)}
    expected = formulas[chain_kind] + formulas[incoming_kind] - Counter(H=2)
    assert Counter(data['element'] for _, data in graph.nodes(data=True)) == expected
    assert nx.is_connected(graph)
    assert set(graph[atom('O_4', phenol_id)]) == {atom('C_4', phenol_id), atom('C_5', aryl_id)}
    assert graph.edges[atom('O_4', phenol_id), atom('C_5', aryl_id)]['linkage'] == 'biphenyl-ether-5-O-4'
    # UFF must bend the near-linear ether seed, rather than leaving its
    # oxygen trapped between two collinear ring attachment atoms.
    oxygen = logic._coordinates(graph, atom('O_4', phenol_id))
    left = logic.unit_vector(logic._coordinates(graph, atom('C_4', phenol_id)) - oxygen)
    right = logic.unit_vector(logic._coordinates(graph, atom('C_5', aryl_id)) - oxygen)
    ether_angle = np.rad2deg(np.arccos(np.clip(np.dot(left, right), -1, 1)))
    assert 100 < ether_angle < 150
    assert atom('H_O4', aryl_id) in graph
    assert not any(data['monomer_id'] == phenol_id and data['template_label'] == 'H_O4'
                   or data['monomer_id'] == aryl_id and data['template_label'] == 'H_5'
                   for _, data in graph.nodes(data=True))
    for identity in (0, 1):
        assert graph.edges[atom('C_a', identity), atom('C_b', identity)]['bond_order'] == 2
    for node, data in graph.nodes(data=True):
        assert data['index'] == node
        assert data['degree'] == graph.degree(node)
        assert sum(graph.edges[node, other]['bond_order'] for other in graph[node]) == {
            'C': 4, 'O': 2, 'H': 1,
        }[data['element']]
    # Check the whole product, not only the new bond or UFF convergence.
    for left, right, data in graph.edges(data=True):
        length = np.linalg.norm(logic._coordinates(graph, left) - logic._coordinates(graph, right))
        if 'H' in {graph.nodes[left]['element'], graph.nodes[right]['element']}:
            assert 0.85 < length < 1.2
        elif data['bond_order'] == 2:
            assert 1.1 < length < 1.5
        else:
            assert 1.25 < length < 1.75


@pytest.mark.parametrize('rotation_vector', [[0, 0, 0], [np.pi, 0, 0], [0.7, -1.2, 2]])
def test_placement_follows_attachment_axis_and_preserves_inputs(tmp_path, rotation_vector):
    builder = builder_for(tmp_path, ['S', 'G'], ['biphenyl-ether-5-O-4'])
    chain = builder.load_monomer('S')
    incoming = builder.load_monomer('G', monomer_id=1, start_index=max(chain) + 1)
    logic.rotate_nodes(incoming, list(incoming), logic.Rotation.from_rotvec(rotation_vector),
                       logic.ring_center(incoming, 1))
    originals = chain.copy(), incoming.copy()
    find = logic._find_attachment_atom
    c4, oxygen, c5 = find(chain, 'C_4', 0), find(chain, 'O_4', 0), find(incoming, 'C_5', 1)
    placed = incoming.copy()
    lengths = {(a, b): np.linalg.norm(logic._coordinates(incoming, a) - logic._coordinates(incoming, b))
               for a, b in incoming.edges}
    logic.place_biphenyl_ether_5_O_4(chain, placed, c5, c4, oxygen)
    direction = logic.unit_vector(logic._coordinates(chain, oxygen) - logic._coordinates(chain, c4))
    target = (logic._coordinates(chain, oxygen)
              + logic.dictionaries.dictBondDistances()[('C-O', 'ether')] * direction)
    np.testing.assert_allclose(logic._coordinates(placed, c5), target, atol=1e-10)
    for (a, b), length in lengths.items():
        assert np.linalg.norm(logic._coordinates(placed, a) - logic._coordinates(placed, b)) == pytest.approx(length)
    result = logic.connect_biphenyl_ether_5_O_4(chain, incoming, 0)
    assert nx.utils.graphs_equal(chain, originals[0])
    assert nx.utils.graphs_equal(incoming, originals[1])
    assert set(result) == (set(chain) | set(incoming)) - {
        find(chain, 'H_O4', 0), find(incoming, 'H_5', 1),
    }


@pytest.mark.parametrize('chain_kind', 'HGS')
def test_recipe_rejects_incoming_s_at_validation(tmp_path, chain_kind):
    with pytest.raises(ValueError, match='incoming.*S|S.*5 position'):
        builder_for(tmp_path, [chain_kind, 'S'], ['biphenyl-ether-5-O-4']).validate_recipe()


@pytest.mark.parametrize('linkers', [
    ['4-O-beta', 'biphenyl-ether-5-O-4'], ['biphenyl-ether-5-O-4', 'phenylcoumaran-beta-5'],
])
def test_recipe_rejects_occupied_middle_sites(tmp_path, linkers):
    with pytest.raises(ValueError, match='already occupied'):
        builder_for(tmp_path, ['G'] * 3, linkers).validate_recipe()


@pytest.mark.parametrize('linkers', [
    ['biphenyl-ether-5-O-4', 'biphenyl-ether-5-O-4'], ['beta-O-4', 'biphenyl-ether-5-O-4'], ['biphenyl-ether-5-O-4', 'beta-O-4'],
    ['biphenyl-ether-5-O-4', '4-O-beta'], ['biphenyl-ether-5-O-4', 'resinol-beta-beta'],
    ['phenylcoumaran-beta-5', 'biphenyl-ether-5-O-4'],
    ['biphenyl-ether-5-O-4', '1,2-diarylpropane-1,3-diol-beta-1'],
])
def test_5_o_4_preserves_existing_units_during_valid_growth(tmp_path, linkers):
    graph = builder_for(tmp_path, ['G'] * (len(linkers) + 1), linkers).run()
    assert nx.is_connected(graph)
    assert {data['monomer_id'] for _, data in graph.nodes(data=True)} == set(range(len(linkers) + 1))
    for node, data in graph.nodes(data=True):
        assert sum(graph.edges[node, other]['bond_order'] for other in graph[node]) == {
            'C': 4, 'O': 2, 'H': 1,
        }[data['element']]


def test_connector_rejects_occupied_oxygen_without_editing(tmp_path):
    builder = builder_for(tmp_path, ['G', 'G'], ['4-O-beta'])
    chain = builder.run()
    incoming = builder.load_monomer('G', monomer_id=2, start_index=max(chain) + 1)
    originals = chain.copy(), incoming.copy()
    with pytest.raises(ValueError, match='free phenolic'):
        logic.connect_biphenyl_ether_5_O_4(chain, incoming, 1)
    assert nx.utils.graphs_equal(chain, originals[0])
    assert nx.utils.graphs_equal(incoming, originals[1])


def test_5_o_4_cli_writes_xyz(tmp_path, monkeypatch):
    from MakroLyzer import MakroLyzer

    builder_for(tmp_path, ['G', 'G'], ['biphenyl-ether-5-O-4'])
    output = tmp_path / 'ether.xyz'
    monkeypatch.setattr('sys.argv', ['MakroLyzer', '-buildLignin', str(tmp_path / 'ether.json'),
                                   '--lignin-file', str(output)])
    MakroLyzer.main()
    rows = output.read_text().splitlines()
    # G/G diaryl ether: C20H22O6, from loss of two hydrogens only.
    assert int(rows[0]) == 48
    assert len(rows[2:]) == 48


REVERSE = 'biphenyl-ether-4-O-5'


@pytest.mark.parametrize('chain_rotation,incoming_rotation', [
    ([0, 0, 0], [0, 0, 0]), ([0.7, -1.2, 2], [np.pi, 0, 0]),
    ([np.pi, 0, 0], [-0.5, 1.1, 0.3]),
])
def test_reverse_placement_follows_docstring_and_preserves_distances(tmp_path, chain_rotation, incoming_rotation):
    """Check the seed before UFF, including arbitrarily oriented input rings."""
    builder = builder_for(tmp_path, ['G', 'S'], [REVERSE])
    chain = builder.load_monomer('G')
    incoming = builder.load_monomer('S', monomer_id=1, start_index=max(chain) + 1)
    for graph, identity, vector in ((chain, 0, chain_rotation), (incoming, 1, incoming_rotation)):
        logic.rotate_nodes(graph, list(graph), logic.Rotation.from_rotvec(vector),
                           logic.ring_center(graph, identity))
    find = logic._find_attachment_atom
    c5, c2 = find(chain, 'C_5', 0), find(chain, 'C_2', 0)
    c4, oxygen = find(incoming, 'C_4', 1), find(incoming, 'O_4', 1)
    # Follow the real connector order: topology first, then placement.
    logic.edit_biphenyl_ether_4_O_5_topology(chain, incoming, c5, c4, oxygen)
    fixed = chain.copy()
    original = np.array([logic._coordinates(incoming, node) for node in incoming])
    logic.place_biphenyl_ether_4_O_5(chain, incoming, c5, c4, oxygen)
    direction = logic.unit_vector(logic._coordinates(chain, c5) - logic._coordinates(chain, c2))
    bond_length = logic.dictionaries.dictBondDistances()[('C-O', 'ether')]
    np.testing.assert_allclose(logic._coordinates(incoming, oxygen),
                               logic._coordinates(chain, c5) + bond_length * direction, atol=1e-10)
    # Twists preserve the axial component of the aligned C4->O4 direction;
    # this remains negative because incoming O4 points back toward the chain.
    outward = logic.unit_vector(logic._coordinates(incoming, oxygen) - logic._coordinates(incoming, c4))
    assert np.dot(outward, direction) < -0.99
    positions = np.array([logic._coordinates(incoming, node) for node in incoming])
    np.testing.assert_allclose(np.linalg.norm(positions[:, None] - positions, axis=2),
                               np.linalg.norm(original[:, None] - original, axis=2), atol=1e-10)
    assert nx.utils.graphs_equal(chain, fixed)


@pytest.mark.parametrize('chain_kind,incoming_kind', list(product('HG', 'HGS')))
def test_reverse_topology_removes_only_consumed_hydrogens(tmp_path, chain_kind, incoming_kind):
    """Use loaded templates to check topology edits independently of placement."""
    builder = builder_for(tmp_path, [chain_kind, incoming_kind], [REVERSE])
    builder.validate_recipe()
    chain = builder.load_monomer(chain_kind)
    incoming = builder.load_monomer(incoming_kind, monomer_id=1, start_index=max(chain) + 1)
    originals = chain.copy(), incoming.copy()
    find = logic._find_attachment_atom
    c5 = find(chain, 'C_5', 0)
    c4, oxygen = find(incoming, 'C_4', 1), find(incoming, 'O_4', 1)
    removed = find(chain, 'H_5', 0), find(incoming, 'H_O4', 1)
    logic.edit_biphenyl_ether_4_O_5_topology(chain, incoming, c5, c4, oxygen)
    # No aromatic bonds, side chains, or retained coordinates change.
    for edited, original, hydrogen in zip((chain, incoming), originals, removed):
        expected = original.copy()
        expected.remove_node(hydrogen)
        for node, degree in expected.degree():
            expected.nodes[node]['degree'] = degree
        assert nx.utils.graphs_equal(edited, expected)
    assert find(chain, 'H_O4', 0) in chain
    assert set(incoming[oxygen]) == {c4}


@pytest.mark.parametrize('chain_kind,incoming_kind', list(product('HG', 'HGS')))
def test_reverse_connector_preserves_inputs_and_chain_coordinates(tmp_path, chain_kind, incoming_kind):
    builder = builder_for(tmp_path, [chain_kind, incoming_kind], [REVERSE])
    chain = builder.load_monomer(chain_kind)
    incoming = builder.load_monomer(incoming_kind, monomer_id=1, start_index=max(chain) + 1)
    originals = chain.copy(), incoming.copy()
    result = builder._connect_monomers(chain, REVERSE, incoming, chain_monomer_id=0)
    for node in set(chain).intersection(result):
        np.testing.assert_array_equal(logic._coordinates(result, node), logic._coordinates(chain, node))
    assert nx.utils.graphs_equal(chain, originals[0])
    assert nx.utils.graphs_equal(incoming, originals[1])


@pytest.mark.parametrize('incoming_kind', 'HGS')
def test_reverse_recipe_rejects_chain_s(tmp_path, incoming_kind):
    with pytest.raises(ValueError, match='S.*free 5 position'):
        builder_for(tmp_path, ['S', incoming_kind], [REVERSE]).validate_recipe()


@pytest.mark.parametrize('linkers', [
    ['biphenyl-ether-5-O-4', REVERSE], ['phenylcoumaran-5-beta', REVERSE],
    [REVERSE, 'beta-O-4'], [REVERSE, 'phenylcoumaran-beta-5'],
    [REVERSE, 'biphenyl-ether-5-O-4'], [REVERSE, 'dibenzodioxocin-5-5/4-O-beta'],
])
def test_reverse_recipe_rejects_consumed_middle_sites(tmp_path, linkers):
    monomers = ['G', 'G', ['G', 'G'] if linkers[-1].startswith('dibenzodioxocin') else 'G']
    with pytest.raises(ValueError, match='already occupied'):
        builder_for(tmp_path, monomers, linkers).validate_recipe()


@pytest.mark.parametrize('linkers', [
    [REVERSE, REVERSE], ['beta-O-4', REVERSE], ['4-O-beta', REVERSE],
    ['phenylcoumaran-beta-5', REVERSE], ['resinol-beta-beta', REVERSE],
    [REVERSE, '4-O-beta'], [REVERSE, 'resinol-beta-beta'],
    [REVERSE, 'phenylcoumaran-5-beta'],
    [REVERSE, '1,2-diarylpropane-1,3-diol-beta-1'],
])
def test_reverse_preserves_existing_units_during_valid_growth(tmp_path, linkers):
    """Build real trimers to check continued growth through available sites."""
    graph = builder_for(tmp_path, ['G'] * 3, linkers).run()
    assert nx.is_connected(graph)
    assert {data['monomer_id'] for _, data in graph.nodes(data=True)} == {0, 1, 2}
    for node, data in graph.nodes(data=True):
        assert data['degree'] == graph.degree(node)
        assert sum(graph.edges[node, other]['bond_order'] for other in graph[node]) == {
            'C': 4, 'O': 2, 'H': 1,
        }[data['element']]


@pytest.mark.parametrize('predecessor', ['biphenyl-ether-5-O-4', 'phenylcoumaran-5-beta'])
def test_reverse_connector_rejects_reachable_occupied_c5_without_editing(tmp_path, predecessor):
    builder = builder_for(tmp_path, ['G', 'G'], [predecessor])
    chain = builder.run()
    incoming = builder.load_monomer('G', monomer_id=2, start_index=max(chain) + 1)
    originals = chain.copy(), incoming.copy()
    with pytest.raises(ValueError, match='H_5'):
        logic.connect_biphenyl_ether_4_O_5(chain, incoming, 1)
    assert nx.utils.graphs_equal(chain, originals[0])
    assert nx.utils.graphs_equal(incoming, originals[1])


def test_reverse_cli_writes_xyz(tmp_path, monkeypatch):
    """Build the reverse G/S product through the CLI and check its formula size."""
    from MakroLyzer import MakroLyzer

    builder_for(tmp_path, ['G', 'S'], [REVERSE])
    output = tmp_path / 'reverse.xyz'
    monkeypatch.setattr('sys.argv', ['MakroLyzer', '-buildLignin', str(tmp_path / 'ether.json'),
                                   '--lignin-file', str(output)])
    MakroLyzer.main()
    rows = output.read_text().splitlines()
    # G/S product: C21H24O7 after loss of two hydrogens.
    assert int(rows[0]) == 52
    assert len(rows[2:]) == 52
